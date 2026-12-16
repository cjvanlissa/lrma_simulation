model_accuracy <- function(fit,
                           newdata = NULL,
                           observed = NULL,
                           ymean = NULL,
                           olddata = NULL,
                           theta = NULL,
                           fx = NULL,
                           ...) {

  # Obtain predictions ----------------------------------------------------

  predicted <- switch(
    class(fit)[1],

    cv.lrma = {
      if (is.null(newdata)) {
        predict(fit, ...)
      } else {
        predict(fit, newdata = newdata, ...)
      }
    },

    cv.bsma = {
      if (is.null(newdata)) {
        predict(fit, ...)
      } else {
        predict(fit, newdata = newdata, ...)
      }
    },

    brma = {
      if (is.null(newdata)) {
        pred_brma(fit)
      } else {
        pred_brma(fit, data = newdata)
      }
    },

    rma.uni = {
      if (nrow(fit$b) == 1L && isTRUE(fit$int.only)) {
        rep(as.numeric(fit$b[1, 1]), length(observed))
      } else if (is.null(newdata)) {
        predict(fit)$pred
      } else {
        predict(fit, newmods = as.matrix(newdata))$pred
      }
    },

    MetaForest = {
      if (is.null(newdata)) {
        fit$predictions
      } else {
        predict(fit, data = newdata)$predictions
      }
    },

    FEmrt = {
      suppressWarnings(
        predict(
          fit,
          newdata = if (is.null(newdata)) fit$data else newdata
        )$g
      )
    },

    lma_it = {
      newx <- as.matrix(
        if (is.null(newdata)) olddata else newdata
      )

      if (!hasArg("s")) {
        predict(fit, newx = newx, s = fit[[fit$use_lambda]], ...)
      } else {
        predict(fit, newx = newx, ...)
      }
    },

    cv.glmnet = {
      newx <- as.matrix(
        if (is.null(newdata)) olddata else newdata
      )

      if (!hasArg("s")) {
        predict(fit, newx = newx, s = "lambda.1se", ...)
      } else {
        predict(fit, newx = newx, ...)
      }
    },

    {
      if (is.null(newdata)) {
        predict(fit, olddata, ...)
      } else {
        predict(fit, newdata, ...)
      }
    }
  )

  # Initialize output -----------------------------------------------------

  out <- c(
    r2 = NA_real_,
    mse = NA_real_,
    r_actual_pred = NA_real_,
    mse_theta = NA_real_,
    mse_fx = NA_real_,
    relative_error = NA_real_,
    r2_fx = NA_real_
  )

  # Validate predictions and evaluation targets ---------------------------

  predicted <- as.numeric(predicted)
  observed <- as.numeric(observed)

  n <- length(observed)

  if (n < 1L || any(!is.finite(observed)))
    stop("'observed' must contain finite effect sizes.")

  if (length(predicted) != n)
    stop("Number of predictions does not match observed effect sizes.")

  if (!is.null(theta)) {
    if (length(theta) != n || any(!is.finite(theta)))
      stop("Invalid values supplied for 'theta'.")
  }

  if (!is.null(fx)) {
    if (length(fx) != n || any(!is.finite(fx)))
      stop("Invalid values supplied for 'fx'.")
  }

  if (any(!is.finite(predicted))) {
    warning(
      "Nonfinite predictions for model of class ",
      class(fit)[1],
      ". Performance metrics set to NA.",
      call. = FALSE
    )
    return(out)
  }

  # Prediction of observed effect sizes -----------------------------------

  if (is.null(ymean))
    ymean <- mean(observed)

  if (length(ymean) != 1L || !is.finite(ymean))
    stop("'ymean' must be a finite scalar.")

  SS.total <- sum((observed - ymean)^2)
  SS.residual <- sum((observed - predicted)^2)

  out["r2"] <- if (SS.total > 0) {
    1 - SS.residual / SS.total
  } else {
    NA_real_
  }

  out["mse"] <- SS.residual / n

  out["r_actual_pred"] <- if (n < 2L || sd(observed) == 0) {
    NA_real_
  } else if (sd(predicted) == 0) {
    0
  } else {
    cor(observed, predicted)
  }

  # Prediction of true study-specific effect sizes ------------------------

  if (!is.null(theta)) {
    out["mse_theta"] <- mean((theta - predicted)^2)
  }

  # Recovery of the population regression function ------------------------

  if (!is.null(fx)) {

    SS.fx <- sum(fx^2)
    SS.residual.fx <- sum((fx - predicted)^2)

    out["mse_fx"] <- SS.residual.fx / n

    if (SS.fx > 0) {
      out["relative_error"] <- SS.residual.fx / SS.fx
      out["r2_fx"] <- 1 - out["relative_error"]
    }
  }

  return(out)
}

pred_brma <- function(x, data = NULL, ...) {

  # Extract regression coefficients
  coefs <- x$coefficients[, "mean"]
  int <- if ("Intercept" %in% names(coefs)) {
    unname(coefs["Intercept"])
  } else {
    0
  }

  # Retain only moderator coefficients
  mods <- colnames(x$X)
  beta <- coefs[mods]

  # Prepare design matrix
  if (is.null(data)) {

    X <- as.matrix(x$X)

  } else {

    df <- as.data.frame(data)

    # Remove sampling variance and study identifier
    df[x$vi_column] <- NULL
    df[x$study_column] <- NULL

    # Expand formula and remove response
    tt <- delete.response(terms(x$formula, data = df))

    # Construct design matrix, including dummy coding
    X <- model.matrix(tt, data = df)

    # Check that all required moderators are present
    if (!all(mods %in% colnames(X))) {
      stop("Prediction data do not reproduce the original design matrix.")
    }

    # Retain moderators in their original order
    X <- X[, mods, drop = FALSE]
  }

  # Produce predictions
  int + drop(X %*% beta)
}

