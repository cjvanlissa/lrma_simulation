#' @title Compute model accuracy
#' @description Compute model accurary
#' @param fit A fit model object.
#' @param newdata New predictor data to evaluate the model fit, default: NULL.
#' @param observed Numeric vector of the dependent variable, default: NULL.
#' @param ymean Numeric. Mean to compare predicted values to, default: NULL.
#' @param olddata Original predictor data used to fit the model, default: NULL.
#' @param ... Additional arguments passed to 'predict' functions.
#' @details DETAILS
#' @examples
#' \dontrun{
#' if(interactive()){
#'  #EXAMPLE1
#'  }
#' }
#' @rdname ModelAccuracy
#' @keywords internal
#' @export
#' @importFrom methods hasArg
model_accuracy <-
  function(fit,
           newdata = NULL,
           observed = NULL,
           ymean = NULL,
           olddata = NULL,
           ...) {
    switch(
      class(fit)[1],
      cv.lrma = {
        if (is.null(newdata)) {
          predicted	<- predict(fit, ...)
        } else {
          predicted	<- predict(fit, newdata = newdata, ...)
        }
      },
      brma = {
        if (is.null(newdata)) {
          predicted	<- pred_brma(fit)
        } else {
          predicted <- pred_brma(fit, data = newdata)
        }
      },
      rma.uni = {
        if (is.null(newdata) | nrow(fit$b) == 1) {
          predicted	  <- predict(fit)$pred
          if (length(predicted) == 1) {
            predicted <- rep(predicted, length(observed))
          }
        } else {
          colnames(newdata) <- NULL
          predicted <- predict(fit, newmods = as.matrix(newdata))$pred
        }
      },

      MetaForest = {
        if (is.null(newdata)) {
          predicted <- fit$predictions
        } else {
          #colnames(newdata) <- NULL
          predicted <- predict(fit, data = newdata)$predictions
        }
      },
      FEmrt = {
        if (is.null(newdata)) {
          predicted	  <- suppressWarnings(predict(fit, newdata = fit$data)$g)
        } else {
          predicted <- suppressWarnings(predict(fit,
                                                newdata = newdata)$g)
        }
      },

      lma_it = {
        if (is.null(newdata)) {
          if(!hasArg("s")){
            predicted	<- predict(fit, newx = as.matrix(olddata), s= fit[[fit$use_lambda]], ...)
          } else {
            predicted	<- predict(fit, newx = as.matrix(olddata), ...)
          }
        } else {
          if(!hasArg("s")){
            predicted	<- predict(fit, newx = as.matrix(newdata), s= fit[[fit$use_lambda]], ...)
          } else {
            predicted	<- predict(fit, newx = as.matrix(newdata), ...)
          }
        }
      }
      ,
      cv.glmnet = {
        if (is.null(newdata)) {
          if(!hasArg("s")){
            predicted	<- predict(fit, newx = as.matrix(olddata), s= fit[["lambda.1se"]], ...)
          } else {
            predicted	<- predict(fit, newx = as.matrix(olddata), ...)
          }
        } else {
          if(!hasArg("s")){
            predicted	<- predict(fit, newx = as.matrix(newdata), s= fit[["lambda.1se"]], ...)
          } else {
            predicted	<- predict(fit, newx = as.matrix(newdata), ...)
          }
        }
      },

      {
        if (is.null(newdata)) {
          predicted	<- predict(fit, olddata, ...)
        } else {
          predicted	<- predict(fit, newdata, ...)
        }
      }
    )

    if (is.null(ymean)) ymean <- mean(observed)

    if (anyNA(predicted))
      message("Predictions for model of class ", class(fit)[1], " contained NAs. These were replaced with the value of 'ymean'.")
    predicted[is.na(predicted)] <- 0

    SS.total    <- sum((observed - ymean) ^ 2)
    SS.residual <- sum((observed - predicted) ^ 2)
    SS.regression <- sum((predicted - ymean) ^ 2)

    r.2	<- 1 - SS.residual / SS.total
    mse	<- SS.residual / length(observed)
    sd(predicted)
    if (sd(predicted) == 0) {
      r.actual.pred <- 0
    } else{
      r.actual.pred <- cor(observed, predicted)
    }

    c(r2 = r.2, mse = mse, r_actual_pred = r.actual.pred)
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

