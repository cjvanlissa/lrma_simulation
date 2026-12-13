sim_data <- function(k_train, vi, r2, moderators, model) {

  k_total <- k_train + 100L

  x <- matrix(
    rnorm(k_total * moderators),
    nrow = k_total
  )

  # True moderator function
  f_x <- switch(
    model,
    "x[, 1]"   = x[, 1],
    "x[, 1]^3" = x[, 1]^3
  )

  # Fix residual heterogeneity
  tau2 <- 1

  # Population variance of the moderator function
  var_fx <- if (model == "x[, 1]") 1 else 15

  # Scale moderator effect to obtain target R2
  beta <- sqrt(
    (r2 / (1 - r2)) * tau2 / var_fx
  )

  f_x <- beta * f_x

  # Sampling variances
  vi_indiv <- runif(
    k_total,
    min = .0005,
    max = vi
  )

  # Observed effects
  y <- f_x + rnorm(
    k_total,
    sd = sqrt(tau2 + vi_indiv)
  )

  data <- data.frame(
    yi = y,
    vi = vi_indiv,
    x
  )

  list(
    training = data[seq_len(k_train), ],
    testing = data[k_train + seq_len(100L), ],
    true_tau2 = tau2,
    true_beta = beta
  )
}
