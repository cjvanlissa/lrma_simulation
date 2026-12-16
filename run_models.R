# Shared output contract: keep synchronized with simulation result_names.
accuracy_metrics <- c("r2", "mse", "r_actual_pred", "mse_theta",
                      "mse_fx", "relative_error", "r2_fx")
n_fit_metrics <- function() 2L * length(accuracy_metrics) + 2L

simulation_accuracy <- function(data, split = c("train", "test"), ...) {
  split <- match.arg(split)
  theta <- data[[paste0("theta_", split)]]
  fx <- data[[paste0("fx_", split)]]
  if (is.null(theta) || is.null(fx))
    stop("Missing latent prediction targets for ", split)
  out <- model_accuracy(..., theta = theta, fx = fx)
  stopifnot(identical(names(out), accuracy_metrics))
  out
}

simulation_folds <- function(folds, n) {
  stopifnot(is.numeric(folds), all(is.finite(folds)),
            all(folds == floor(folds)))
  if (length(folds) == 1L) {
    stopifnot(folds >= 3L, folds <= n)
    return(sample(rep(seq_len(folds), length.out = n)))
  }
  stopifnot(length(folds) == n, length(unique(folds)) >= 3L)
  match(folds, sort(unique(folds)))
}

# Catch fitting AND evaluation errors, without dropping other algorithms.
guard_model <- function(name, max_mods, type, expr) {
  start <- proc.time()[["elapsed"]]
  len <- switch(type,
                standard = n_fit_metrics() + max_mods + 1L,
                bayes = n_fit_metrics() + max_mods + 4L,
                cv = 2L * (n_fit_metrics() + max_mods) + 1L)
  tryCatch({
    out <- force(expr)
    stopifnot(is.numeric(out), length(out) == len)
    out
  }, error = function(e) {
    warning(name, ": ", conditionMessage(e), call. = FALSE)
    c(rep(NA_real_, len - 1L), proc.time()[["elapsed"]] - start)
  })
}

hdi <- function(x, p = 0.95) {
  stopifnot(is.numeric(x), length(x) >= 2,
            all(is.finite(x)), p > 0, p < 1)

  x <- sort(x)
  n <- length(x)
  k <- min(n - 1L, ceiling(p * n) - 1L)

  widths <- x[(k + 1):n] - x[1:(n - k)]
  i <- which.min(widths)

  c(lower = x[i], upper = x[i + k])
}

selection_indicators <- function(data, selected, max_mods) {
  mods <- setdiff(names(data$training), c("yi", "vi"))
  stopifnot(length(mods) <= max_mods, !anyDuplicated(mods),
            all(selected %in% mods))
  out <- rep(NA_real_, max_mods)
  out[seq_along(mods)] <- as.numeric(mods %in% selected)
  out
}

# Map coefficient-based decisions to the original moderator names.
selection_from_values <- function(data, values, max_mods) {
  mods <- setdiff(names(data$training), c("yi", "vi"))
  stopifnot(length(values) == length(mods))
  if (!is.null(names(values))) {
    stopifnot(setequal(names(values), mods))
    values <- values[mods]
  }
  out <- selection_indicators(data, character(0), max_mods)
  out[seq_along(mods)] <- as.numeric(values)
  out
}

run_rma <- function(data, max_mods = 12) {
  guard_model("run_rma", max_mods, "standard", {
    out <- rep(NA, max_mods)
    tstart <- Sys.time()
    models <- tryCatch(
      metafor::rma(
        yi = data$training$yi,
        vi = data$training$vi,
        mods = as.matrix(data$training[, -c(1:2)])
      ),
      error = function(e) { warning(conditionMessage(e), call. = FALSE); NULL }
    )
    runtime <- as.numeric(difftime(Sys.time(), tstart, units = "secs"))
    if (!is.null(models)) {
      fits <- c(
        simulation_accuracy(data,
                            fit = models,
                            newdata = as.matrix(data$training[, -c(1:2)]),
                            split = "train", observed = data$training$yi
        ),
        simulation_accuracy(data,
                            fit = models,
                            newdata = as.matrix(data$testing[, -c(1:2)]),
                            split = "test", observed = data$testing$yi,
                            ymean = mean(data$training$yi)
        ),
        tau2 = models$tau2,
        beta1 = models$b[2, 1]
      )
      out <- selection_from_values(data,
                                   setNames(models$pval[-1] < 0.05, rownames(models$b)[-1]), max_mods)

    } else {
      fits <- rep(NA_real_, n_fit_metrics())
    }
    c(fits, out, runtime)
  })
}

run_2step <- function(data, max_mods = 12, folds = 5) {
  guard_model("run_2step", max_mods, "cv", {
    out <- rep(NA, max_mods)
    tstart <- Sys.time()
    models <- tryCatch({
      fit_las <- glmnet::cv.glmnet(
        x = as.matrix(data$training[, -c(1:2)]),
        y = data$training$yi,
        alpha = 1,
        foldid = simulation_folds(folds, nrow(data$training))
      )
      mods_min <- as.matrix(
        data$training[
          , -c(
            1, 2,
            which(coef(fit_las, s = "lambda.min")[-1, 1] == 0) + 2
          ),
          drop = FALSE
        ]
      )
      res_min <- suppressWarnings(metafor::rma(
        yi = data$training$yi,
        vi = data$training$vi,
        mods = if (ncol(mods_min)) mods_min else NULL
      ))
      mods_1se <- as.matrix(
        data$training[
          , -c(
            1, 2,
            which(coef(fit_las, s = "lambda.1se")[-1, 1] == 0) + 2
          ),
          drop = FALSE
        ]
      )
      res_1se <- suppressWarnings(metafor::rma(
        yi = data$training$yi,
        vi = data$training$vi,
        mods = if (ncol(mods_1se)) mods_1se else NULL
      ))
    }, error = function(e) { warning(conditionMessage(e), call. = FALSE); NULL })
    runtime <- as.numeric(difftime(Sys.time(), tstart, units = "secs"))
    if(!is.null(models)){
      fits_min <- c(
        simulation_accuracy(data,
                            fit = res_min,
                            newdata = res_min$X[, -1, drop = FALSE],
                            split = "train", observed = data$training$yi
        ),
        simulation_accuracy(data,
                            fit = res_min,
                            newdata = as.matrix(
                              data$testing[, rownames(res_min$b)[-1], drop = FALSE]
                            ),
                            split = "test", observed = data$testing$yi,
                            ymean = mean(data$training$yi)
        ),
        tau2 = res_min$tau2,
        beta1 = tryCatch(
          res_min$b["X1", 1],
          error = function(e) 0
        )
      )
      fits_1se <- c(
        simulation_accuracy(data,
                            fit = res_1se,
                            newdata = res_1se$X[, -1, drop = FALSE],
                            split = "train", observed = data$training$yi
        ),
        simulation_accuracy(data,
                            fit = res_1se,
                            newdata = as.matrix(
                              data$testing[, rownames(res_1se$b)[-1], drop = FALSE]
                            ),
                            split = "test", observed = data$testing$yi,
                            ymean = mean(data$training$yi)
        ),
        tau2 = res_1se$tau2,
        beta1 = tryCatch(
          res_1se$b["X1", 1],
          error = function(e) 0
        )
      )

      out_1se <- out_min <- rep(NA, max_mods)
      out_min <- selection_indicators(data, rownames(res_min$b)[-1L], max_mods)
      out_1se <- selection_indicators(data, rownames(res_1se$b)[-1L], max_mods)
      out <- c(fits_min, out_min, fits_1se, out_1se, runtime)
    } else {
      out <- c(rep(NA_real_, 2L * (n_fit_metrics() + max_mods)), as.numeric(runtime))
    }
    out
  })
}

run_brma_las <- function(data, max_mods = 12) {
  guard_model("run_brma_las", max_mods, "bayes", {

    out <- rep(NA, max_mods)
    tstart <- Sys.time()
    models <- tryCatch(
      brma(
        formula = yi ~ .,
        data = data$training,
        method = "lasso",
        chains = 1,
        iter = 6000,
        refresh = -1,
        mute_stan = TRUE
      ),
      error = function(e) { warning(conditionMessage(e), call. = FALSE); NULL }
    )
    runtime <- as.numeric(difftime(Sys.time(), tstart, units = "secs"))
    if (!is.null(models)) {
      summ <- summary(models$fit)$summary

      fits <- c(
        simulation_accuracy(data,
                            fit = models,
                            newdata = data$training[, -1],
                            split = "train", observed = data$training$yi
        ),
        simulation_accuracy(data,
                            fit = models,
                            newdata = data$testing,
                            split = "test", observed = data$testing$yi,
                            ymean = mean(data$training$yi)
        ),
        tau2 = median(pema:::.extract_samples(models$fit@sim, "sd_1[1]")^2),
        beta1 = median(pema:::.extract_samples(models$fit@sim, "betas[1]")),
        divergent = sum(
          rstan::get_sampler_params(models$fit, inc_warmup = FALSE)[[1]][, "divergent__"]
        ),
        maxRhat = max(summ[, "Rhat"], na.rm = TRUE),
        minNeff = min(summ[, "n_eff"], na.rm = TRUE)
      )

      mods <- setdiff(names(data$training), c("yi", "vi"))
      stopifnot(setequal(colnames(models$X), mods))
      hpdi <- vapply(seq_along(colnames(models$X)), function(i) {
        interval <- hdi(pema:::.extract_samples(
          models$fit@sim, paste0("betas[", i, "]")))
        stopifnot(length(interval) == 2L)
        if (any(!is.finite(interval))) return(NA)
        min(interval) > 0 || max(interval) < 0
      }, logical(1))
      out <- selection_from_values(data,
                                   setNames(hpdi, colnames(models$X)), max_mods)


    } else {
      return(c(rep(NA_real_, n_fit_metrics() + 3L + max_mods), as.numeric(runtime)))
    }
    c(fits, out, runtime)
  })
}


run_brma_hs <- function(data, max_mods = 12) {
  guard_model("run_brma_hs", max_mods, "bayes", {

    out <- rep(NA, max_mods)
    tstart <- Sys.time()
    models <- tryCatch(
      brma(
        formula = yi ~ .,
        data = data$training,
        method = "hs",
        chains = 1,
        iter = 6000,
        refresh = -1,
        verbose = FALSE,
        mute_stan = TRUE
      ),
      error = function(e) { warning(conditionMessage(e), call. = FALSE); NULL }
    )
    runtime <- as.numeric(difftime(Sys.time(), tstart, units = "secs"))
    if (!is.null(models)) {
      summ <- summary(models$fit)$summary

      fits <- c(
        simulation_accuracy(data,
                            fit = models,
                            newdata = data$training[, -1],
                            split = "train", observed = data$training$yi
        ),
        simulation_accuracy(data,
                            fit = models,
                            newdata = data$testing,
                            split = "test", observed = data$testing$yi,
                            ymean = mean(data$training$yi)
        ),
        tau2 = median(pema:::.extract_samples(models$fit@sim, "sd_1[1]")^2),
        beta1 = median(pema:::.extract_samples(models$fit@sim, "betas[1]")),
        divergent = sum(
          rstan::get_sampler_params(models$fit, inc_warmup = FALSE)[[1]][, "divergent__"]
        ),
        maxRhat = max(summ[, "Rhat"], na.rm = TRUE),
        minNeff = min(summ[, "n_eff"], na.rm = TRUE)
      )

      mods <- setdiff(names(data$training), c("yi", "vi"))
      stopifnot(setequal(colnames(models$X), mods))
      hpdi <- vapply(seq_along(colnames(models$X)), function(i) {
        interval <- hdi(pema:::.extract_samples(
          models$fit@sim, paste0("betas[", i, "]")))
        stopifnot(length(interval) == 2L)
        if (any(!is.finite(interval))) return(NA)
        min(interval) > 0 || max(interval) < 0
      }, logical(1))
      out <- selection_from_values(data,
                                   setNames(hpdi, colnames(models$X)), max_mods)


    } else {
      return(c(rep(NA_real_, n_fit_metrics() + 3L + max_mods), as.numeric(runtime)))
    }
    c(fits, out, runtime)
  })
}


run_lrma <- function(data, folds, max_mods = 12) {

  guard_model("run_lrma", max_mods, "cv", {

    n_fit <- n_fit_metrics() + max_mods

    tstart <- Sys.time()

    models <- tryCatch(
      lrma::cv.lrma(
        formula = yi ~ .,
        data = data$training,
        folds = folds
      ),
      error = function(e) {
        warning(conditionMessage(e), call. = FALSE)
        NULL
      }
    )

    runtime <- as.numeric(
      difftime(Sys.time(), tstart, units = "secs")
    )

    if (is.null(models)) {
      return(c(rep(NA_real_, 2L * n_fit), runtime))
    }

    mods <- setdiff(names(data$training), c("yi", "vi"))

    # Evaluate each cross-validated solution separately
    evaluate <- function(rule) {

      tryCatch({

        fit <- switch(
          rule,
          min = models$fit,
          `1se` = models$fit_1se
        )

        if (is.null(fit) || fit$convergence != 0L) {
          warning("LRMA (", rule, ") did not converge.",
                  call. = FALSE)
          return(rep(NA_real_, n_fit))
        }

        accuracy_train <- simulation_accuracy(
          data,
          fit = models,
          newdata = data$training[, mods, drop = FALSE],
          split = "train",
          observed = data$training$yi,
          lambda = rule
        )

        accuracy_test <- simulation_accuracy(
          data,
          fit = models,
          newdata = data$testing[, mods, drop = FALSE],
          split = "test",
          observed = data$testing$yi,
          ymean = mean(data$training$yi),
          lambda = rule
        )

        # Extract moderator coefficients by name
        b <- fit$coef[mods]

        stopifnot(all(is.finite(b)))

        selected <- selection_from_values(
          data,
          abs(b) >= 1e-4,
          max_mods
        )

        out <- c(
          accuracy_train,
          accuracy_test,
          tau2 = fit$tau2,
          beta1 = unname(b[1L]),
          selected
        )

        stopifnot(length(out) == n_fit)

        out

      }, error = function(e) {
        warning(
          "LRMA (", rule, "): ", conditionMessage(e),
          call. = FALSE
        )
        rep(NA_real_, n_fit)
      })
    }

    out <- c(
      evaluate("min"),
      evaluate("1se"),
      runtime
    )

    attr(out, "lambda") <- models$cv_results$lambda

    out
  })
}

run_stepwise <- function(data,
                         max_mods,
                         alpha = .05,
                         method = "REML") {
  guard_model("run_stepwise", max_mods, "standard", {

    start <- proc.time()[["elapsed"]]

    train <- data$training
    test <- data$testing

    mods <- setdiff(names(train), c("yi", "vi"))
    selected <- mods

    # Backward stepwise selection
    repeat {

      if (length(selected) == 0L) {

        fit <- metafor::rma(
          yi, vi,
          data = train,
          method = method
        )

        break
      }

      fit <- metafor::rma(
        yi, vi,
        mods = reformulate(selected),
        data = train,
        method = method
      )

      # Exclude intercept from selection
      pvals <- fit$pval[-1L]

      # Stop when all remaining moderators are significant
      if (all(pvals < alpha)) {
        break
      }

      # Remove the least significant moderator
      selected <- selected[-which.max(pvals)]
    }

    runtime <- proc.time()[["elapsed"]] - start

    # Training accuracy
    accuracy_train <- simulation_accuracy(data,
                                          fit = fit,
                                          split = "train", observed = train$yi
    )

    # Test accuracy
    accuracy_test <- simulation_accuracy(data,
                                         fit = fit,
                                         newdata = test[, selected, drop = FALSE],
                                         split = "test", observed = test$yi,
                                         ymean = mean(train$yi)
    )

    # Coefficient of the relevant moderator
    beta1 <- if (mods[1L] %in% selected) {
      unname(coef(fit)[mods[1L]])
    } else {
      0
    }

    # Selection indicators
    selection <- selection_indicators(data, selected, max_mods)

    c(
      accuracy_train,
      accuracy_test,
      tau2 = fit$tau2,
      beta1 = beta1,
      selection,
      runtime = runtime
    )
  })
}

run_bivariate_selection <- function(data,
                                    max_mods,
                                    alpha = .05,
                                    method = "REML") {
  guard_model("run_bivariate_selection", max_mods, "standard", {

    start <- proc.time()[["elapsed"]]

    train <- data$training
    test <- data$testing

    mods <- setdiff(names(train), c("yi", "vi"))

    # Bivariate moderator screening
    pvals <- vapply(mods, function(mod) {

      fit <- metafor::rma(
        yi = yi,
        vi = vi,
        mods = reformulate(mod),
        data = train,
        method = method
      )

      fit$pval[2L]

    }, numeric(1))

    selected <- mods[pvals < alpha]

    # Fit final multivariable model
    if (length(selected)) {

      fit <- metafor::rma(
        yi = yi,
        vi = vi,
        mods = reformulate(selected),
        data = train,
        method = method
      )

    } else {

      fit <- metafor::rma(
        yi = yi,
        vi = vi,
        data = train,
        method = method
      )
    }

    runtime <- proc.time()[["elapsed"]] - start

    # Training accuracy
    accuracy_train <- simulation_accuracy(data,
                                          fit = fit,
                                          split = "train", observed = train$yi
    )

    # Test accuracy
    accuracy_test <- simulation_accuracy(data,
                                         fit = fit,
                                         newdata = test[, selected, drop = FALSE],
                                         split = "test", observed = test$yi,
                                         ymean = mean(train$yi)
    )

    # Extract coefficient of the relevant moderator
    beta1 <- if (mods[1L] %in% selected) {
      unname(coef(fit)[mods[1L]])
    } else {
      0
    }

    # Selection indicators, padded with NA for absent moderators
    selection <- selection_indicators(data, selected, max_mods)

    c(
      accuracy_train,
      accuracy_test,
      tau2 = fit$tau2,
      beta1 = beta1,
      selection,
      runtime = runtime
    )
  })
}

run_bsma <- function(data, folds = 5, max_mods = 12) {

  tstart <- Sys.time()

  models <- tryCatch(
    cv.bsma(
      formula = yi ~ .,
      data = data$training,
      folds = folds
    ),
    error = function(e) {
      message("BSMA failed: ", conditionMessage(e))
      NULL
    }
  )

  runtime <- as.numeric(
    difftime(Sys.time(), tstart, units = "secs")
  )

  # Number of output values per solution
  n_fit <- 2L * 7L + 2L + max_mods

  if (is.null(models)) {
    return(c(rep(NA_real_, 2L * n_fit), runtime))
  }

  # Evaluate each cross-validated solution
  evaluate <- function(rule) {

    tryCatch({

      fit <- switch(
        rule,
        min = models$fit,
        `1se` = models$fit_1se
      )

      if (is.null(fit) || fit$convergence != 0L)
        return(rep(NA_real_, n_fit))

      mods <- setdiff(names(data$training), c("yi", "vi"))

      accuracy_train <- model_accuracy(
        fit = models,
        newdata = data$training,
        observed = data$training$yi,
        theta = data$theta_train,
        fx = data$fx_train,
        subset_size = rule
      )

      accuracy_test <- model_accuracy(
        fit = models,
        newdata = data$testing,
        observed = data$testing$yi,
        ymean = mean(data$training$yi),
        theta = data$theta_test,
        fx = data$fx_test,
        subset_size = rule
      )

      # Extract selection indicators
      selected <- selection_from_values(
        data,
        fit$selected,
        max_mods
      )

      out <- c(
        accuracy_train,
        accuracy_test,
        tau2 = fit$tau2,
        beta1 = unname(fit$coef[mods[1L]]),
        selected
      )

      stopifnot(length(out) == n_fit)

      out

    }, error = function(e) {
      message("BSMA (", rule, ") failed: ", conditionMessage(e))
      rep(NA_real_, n_fit)
    })
  }

  c(
    evaluate("min"),
    evaluate("1se"),
    runtime
  )
}
