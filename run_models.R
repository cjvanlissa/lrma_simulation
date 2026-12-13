hdi <- function(x, p = 0.95) {
  stopifnot(is.numeric(x), length(x) >= 2,
            all(is.finite(x)), p > 0, p < 1)

  x <- sort(x)
  n <- length(x)
  k <- ceiling(p * n)

  widths <- x[(k + 1):n] - x[1:(n - k)]
  i <- which.min(widths)

  c(lower = x[i], upper = x[i + k])
}

run_rma <- function(data, max_mods = 6) {
  out <- rep(NA, max_mods)
  tstart <- Sys.time()
  models <- tryCatch(
    metafor::rma(
      yi = data$training$yi,
      vi = data$training$vi,
      mods = as.matrix(data$training[, -c(1:2)])
    ),
    error = function(e) NULL
  )
  runtime <- difftime(Sys.time(), tstart, units = "secs")
  if (!is.null(models)) {
    fits <- c(
      model_accuracy(
        fit = models,
        newdata = as.matrix(data$training[, -c(1:2)]),
        observed = data$training$yi
      ),
      model_accuracy(
        fit = models,
        newdata = as.matrix(data$testing[, -c(1:2)]),
        observed = data$testing$yi,
        ymean = mean(data$training$yi)
      ),
      tau2 = models$tau2,
      beta1 = models$b[2, 1]
    )
    out[seq_along(models$pval[-1])] <- models$pval[-1] < 0.05

  } else {
    fits <- rep(NA, 8)
  }
  c(fits, out, runtime)
}

run_2step <- function(data, max_mods = 6) {
  out <- rep(NA, max_mods)
  tstart <- Sys.time()
  models <- tryCatch({
    fit_las <- glmnet::cv.glmnet(
      x = as.matrix(data$training[, -c(1:2)]),
      y = data$training$yi,
      alpha = 1,
      nfolds = 5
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
      mods = mods_min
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
      mods = mods_1se
    ))
  }, error = function(e){NULL})
  runtime <- difftime(Sys.time(), tstart, units = "secs")
  if(!is.null(models)){
    fits_min <- c(
      model_accuracy(
        fit = res_min,
        newdata = res_min$X[, -1, drop = FALSE],
        observed = data$training$yi
      ),
      model_accuracy(
        fit = res_min,
        newdata = as.matrix(
          data$testing[, rownames(res_min$b)[-1], drop = FALSE]
        ),
        observed = data$testing$yi,
        ymean = mean(data$training$yi)
      ),
      tau2 = res_min$tau2,
      beta1 = tryCatch(
        res_min$b["X1", 1],
        error = function(e) 0
      )
    )
    fits_1se <- c(
      model_accuracy(
        fit = res_1se,
        newdata = res_1se$X[, -1, drop = FALSE],
        observed = data$training$yi
      ),
      model_accuracy(
        fit = res_1se,
        newdata = as.matrix(
          data$testing[, rownames(res_1se$b)[-1], drop = FALSE]
        ),
        observed = data$testing$yi,
        ymean = mean(data$training$yi)
      ),
      tau2 = res_1se$tau2,
      beta1 = tryCatch(
        res_1se$b["X1", 1],
        error = function(e) 0
      )
    )

    out_1se <- out_min <- rep(NA, max_mods)
    out_min[1:(ncol(data$training)-2L)] <- names(data$training)[-c(1:2)] %in% rownames(res_min$b)
    out_1se[1:(ncol(data$training)-2L)] <- names(data$training)[-c(1:2)] %in% rownames(res_1se$b)
    out <- c(fits_min, out_min, fits_1se, out_1se, runtime)
  } else {
    out <- rep(NA, 17 + 2 * max_mods)
  }
  return(out)
}

run_brma_las <- function(data, max_mods = 6) {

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
    error = function(e) NULL
  )
  runtime <- difftime(Sys.time(), tstart, units = "secs")
  if (!is.null(models)) {
    summ <- summary(models$fit)$summary

    fits <- c(
      model_accuracy(
        fit = models,
        newdata = data$training[, -1],
        observed = data$training$yi
      ),
      model_accuracy(
        fit = models,
        newdata = data$testing,
        observed = data$testing$yi,
        ymean = mean(data$training$yi)
      ),
      tau2 = median(models$fit@sim$samples[[1]]$`sd_1[1]`^2),
      beta1 = median(models$fit@sim$samples[[1]]$`betas[1]`),
      divergent = sum(
        rstan:::get_sampler_params(models$fit)[[1]][
          3001:6000, "divergent__", drop = TRUE
        ]
      ),
      maxRhat = max(summ[, "Rhat"], na.rm = TRUE),
      minNeff = min(summ[, "n_eff"], na.rm = TRUE)
    )

    hpdi <- apply(sapply(1:(ncol(data$training)-2L), function(i) hdi(pema:::.extract_samples(models$fit@sim, paste0("betas[", i, "]")))), 2, function(x) !(sum(sign(x)) == 0))

    out[1:length(hpdi)] <- hpdi


  } else {
    return(rep(NA, 18))
  }
  return(c(fits, out, runtime))
}


run_brma_hs <- function(data, max_mods = 6) {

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
    error = function(e) NULL
  )
  runtime <- difftime(Sys.time(), tstart, units = "secs")
  if (!is.null(models)) {
    summ <- summary(models$fit)$summary

    fits <- c(
      model_accuracy(
        fit = models,
        newdata = data$training[, -1],
        observed = data$training$yi
      ),
      model_accuracy(
        fit = models,
        newdata = data$testing,
        observed = data$testing$yi,
        ymean = mean(data$training$yi)
      ),
      tau2 = median(models$fit@sim$samples[[1]]$`sd_1[1]`^2),
      beta1 = median(models$fit@sim$samples[[1]]$`betas[1]`),
      divergent = sum(
        rstan:::get_sampler_params(models$fit)[[1]][
          3001:6000, "divergent__", drop = TRUE
        ]
      ),
      maxRhat = max(summ[, "Rhat"], na.rm = TRUE),
      minNeff = min(summ[, "n_eff"], na.rm = TRUE)
    )

    hpdi <- apply(sapply(1:(ncol(data$training)-2L), function(i) hdi(pema:::.extract_samples(models$fit@sim, paste0("betas[", i, "]")))), 2, function(x) !(sum(sign(x)) == 0))

    out[1:length(hpdi)] <- hpdi


  } else {
    return(rep(NA, 18))
  }
  return(c(fits, out, runtime))
}



run_lrma <- function(data, lambdas = NULL, folds = 5, max_mods = 6) {
  out <- rep(NA, max_mods)
  tstart <- Sys.time()
  models <- tryCatch(
    cv.lrma(
      formula = yi ~ .,
      data = data$training,
      lambda_sequence = lambdas,
      folds = folds
    ),
    error = function(e) NULL
  )
  runtime <- difftime(Sys.time(), tstart, units = "secs")

  if (!is.null(models)) {

    fits_min <- c(
      model_accuracy(
        fit = models,
        newdata = data$training[, -1],
        observed = data$training$yi,
        lambda = "min"
      ),
      model_accuracy(
        fit = models,
        newdata = data$testing,
        observed = data$testing$yi,
        ymean = mean(data$training$yi),
        lambda = "min"
      ),
      tau2 = models$fit$tau2,
      beta1 = models$fit$coef[2]
    )
    fits_1se <- c(
      model_accuracy(
        fit = models,
        newdata = data$training[, -1],
        observed = data$training$yi,
        lambda = "1se"
      ),
      model_accuracy(
        fit = models,
        newdata = data$testing,
        observed = data$testing$yi,
        ymean = mean(data$training$yi),
        lambda = "1se"
      ),
      tau2 = models$fit_1se$tau2,
      beta1 = models$fit_1se$coef[2]
    )

    out_1se <- out_min <- rep(NA, max_mods)
    out_min[1:(ncol(data$training)-2L)] <- abs(models$fit$coef[-1]) >= 1e-4
    out_1se[1:(ncol(data$training)-2L)] <- abs(models$fit_1se$coef[-1]) >= 1e-4
    out <- c(fits_min, out_min, fits_1se, out_1se, runtime)
  } else {
    out <- rep(NA, 17 + 2 * max_mods)
  }
  return(out)
}


run_lrma_new <- function(data, folds, max_mods = 6) {
  out <- rep(NA, max_mods)
  tstart <- Sys.time()
  models <- tryCatch(
    lrma:::cv.lrma_new(
      formula = yi ~ .,
      data = data$training,
      folds = folds
    ),
    error = function(e) NULL
  )
  runtime <- difftime(Sys.time(), tstart, units = "secs")

  if (!is.null(models)) {

    fits_min <- c(
      model_accuracy(
        fit = models,
        newdata = data$training[, -1],
        observed = data$training$yi,
        lambda = "min"
      ),
      model_accuracy(
        fit = models,
        newdata = data$testing,
        observed = data$testing$yi,
        ymean = mean(data$training$yi),
        lambda = "min"
      ),
      tau2 = models$fit$tau2,
      beta1 = models$fit$coef[2]
    )
    fits_1se <- c(
      model_accuracy(
        fit = models,
        newdata = data$training[, -1],
        observed = data$training$yi,
        lambda = "1se"
      ),
      model_accuracy(
        fit = models,
        newdata = data$testing,
        observed = data$testing$yi,
        ymean = mean(data$training$yi),
        lambda = "1se"
      ),
      tau2 = models$fit_1se$tau2,
      beta1 = models$fit_1se$coef[2]
    )

    out_1se <- out_min <- rep(NA, max_mods)
    out_min[1:(ncol(data$training)-2L)] <- abs(models$fit$coef[-1]) >= 1e-4
    out_1se[1:(ncol(data$training)-2L)] <- abs(models$fit_1se$coef[-1]) >= 1e-4
    out <- c(fits_min, out_min, fits_1se, out_1se, runtime)
  } else {
    out <- rep(NA, 17 + 2 * max_mods)
  }
  attr(out, "lambda") <- models$cv_results$lambda
  return(out)
}

run_stepwise <- function(data,
                         max_mods,
                         alpha = .05,
                         method = "REML") {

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
  accuracy_train <- model_accuracy(
    fit = fit,
    observed = train$yi
  )

  # Test accuracy
  accuracy_test <- model_accuracy(
    fit = fit,
    newdata = test[, selected, drop = FALSE],
    observed = test$yi,
    ymean = mean(train$yi)
  )

  # Coefficient of the relevant moderator
  beta1 <- if (mods[1L] %in% selected) {
    unname(coef(fit)[mods[1L]])
  } else {
    0
  }

  # Selection indicators
  selection <- rep(NA_real_, max_mods)
  selection[seq_along(mods)] <- as.numeric(mods %in% selected)

  c(
    accuracy_train,
    accuracy_test,
    tau2 = fit$tau2,
    beta1 = beta1,
    selection,
    runtime = runtime
  )
}

run_bivariate_selection <- function(data,
                                    max_mods,
                                    alpha = .05,
                                    method = "REML") {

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
  accuracy_train <- model_accuracy(
    fit = fit,
    observed = train$yi
  )

  # Test accuracy
  accuracy_test <- model_accuracy(
    fit = fit,
    newdata = test[, selected, drop = FALSE],
    observed = test$yi,
    ymean = mean(train$yi)
  )

  # Extract coefficient of the relevant moderator
  beta1 <- if (mods[1L] %in% selected) {
    unname(coef(fit)[mods[1L]])
  } else {
    0
  }

  # Selection indicators, padded with NA for absent moderators
  selection <- rep(NA_real_, max_mods)
  selection[seq_along(mods)] <- as.numeric(mods %in% selected)

  c(
    accuracy_train,
    accuracy_test,
    tau2 = fit$tau2,
    beta1 = beta1,
    selection,
    runtime = runtime
  )
}


