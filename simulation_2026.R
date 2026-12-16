# Load packages
packagenames <- c('pema', 'lrma', 'parallel', 'rstan', 'foreach', 'glmnet', 'metafor', 'doSNOW')
library(pema)
library(lrma)
library(rstan)
library(foreach)
library(glmnet)
library(metafor)
library(doSNOW)
lapply(packagenames, library, character.only = TRUE)
sim_data <- function(k_train, i2, vi_sd, r2,
                     moderators, model, rho) {

  k_total <- k_train + 100L
  n_relevant <- 6L

  stopifnot(moderators == 12L)

  # Generate correlated standard normal moderators
  Sigma <- matrix(rho, moderators, moderators)
  diag(Sigma) <- 1

  x <- matrix(
    rnorm(k_total * moderators),
    nrow = k_total
  ) %*% chol(Sigma)
  colnames(x) <- paste0("X", seq_len(moderators))
  x_rel <- x[, seq_len(n_relevant), drop = FALSE]

  # True moderator function
  f_x <- switch(
    model,
    linear = rowSums(x_rel),
    cubic = rowSums(x_rel^3),
    stop("Unknown population model.")
  )

  # Residual heterogeneity
  tau2 <- 1

  # Population variance of the systematic component
  var_fx <- switch(
    model,
    linear = {
      n_relevant +
        n_relevant * (n_relevant - 1) * rho
    },
    cubic = {
      15 * n_relevant +
        n_relevant * (n_relevant - 1) *
        (9 * rho + 6 * rho^3)
    }
  )

  # Scale coefficients to obtain target population R2
  beta <- sqrt(
    (r2 / (1 - r2)) * tau2 / var_fx
  )

  f_x <- beta * f_x

  # Median sampling variance based on typical I2
  vi_median <- tau2 * (1 - i2) / i2

  # Positively skewed sampling variances
  vi_indiv <- rlnorm(
    k_total,
    meanlog = log(vi_median),
    sdlog = vi_sd
  )

  # Generate true study-specific effect sizes
  theta <- f_x + rnorm(k_total, sd = sqrt(tau2))

  # Generate observed effect sizes
  y <- theta + rnorm(k_total, sd = sqrt(vi_indiv))

  data <- data.frame(
    yi = y,
    vi = vi_indiv,
    x
  )

  train <- seq_len(k_train)
  test <- k_train + seq_len(100L)

  list(
    training = data[train, ],
    testing = data[test, ],
    theta_train = theta[train],
    theta_test = theta[test],
    fx_train = f_x[train],
    fx_test = f_x[test],
    true_tau2 = tau2,
    true_beta = beta
  )
}
outdir <- "output"
dir.create(outdir)
f <- list.files(
  outdir,
  pattern = "^out_[0-9]+\\.rds$",
  full.names = TRUE
)

unlink(f)
# Load simulation functions from source -----------------------------------
source("model_accuracy.R")
source("run_models.R")

hyper_parameters <- list(
  reps = seq_len(100),
  k_train = c(20L, 50L, 100L, 200L),
  i2 = c(.25, .50, .90),
  vi_sd = c(.5, 1.5),
  r2 = c(.05, .20, .50),
  moderators = 12L,
  rho = c(0, .3, .7),
  model = c("linear", "cubic")
)

summarydata <- expand.grid(hyper_parameters, stringsAsFactors = FALSE)
summarydata$rownum <- seq_len(nrow(summarydata))

# Prepare independent RNG streams
RNGkind("L'Ecuyer-CMRG")
set.seed(59747)

seeds <- vector("list", nrow(summarydata))
seeds[[1]] <- .Random.seed

for (i in 2:length(seeds)) {
  seeds[[i]] <- parallel::nextRNGStream(seeds[[i - 1]])
}

summarydata$seed <- seeds

saveRDS(summarydata, file = file.path(outdir, "summarydata.RData"))

cl<-makeCluster(30) #change the 2 to your number of CPU cores
parallel::clusterCall(cl, function(paths) {
  .libPaths(paths)
  .libPaths()
}, .libPaths())
parallel::clusterEvalQ(cl, {
  options(mc.cores = 1L)
  NULL
})
registerDoSNOW(cl)

# Run a random sample of test iterations
#summarydata <- summarydata[sample.int(nrow(summarydata), 4, replace = FALSE), ]

writeLines(as.character(unclass(sessionInfo())), file.path(outdir, "sessioninfo.txt"))
max_mods <- max(summarydata$moderators)
# Define simulation output structure ---------------------------------------

accuracy_metrics <- c(
  "r2",
  "mse",
  "r_actual_pred",
  "mse_theta",
  "mse_fx",
  "relative_error",
  "r2_fx"
)

fit_names <- function(model) {
  c(
    paste0(accuracy_metrics, ".train_", model),
    paste0(accuracy_metrics, ".test_", model),
    paste0(c("tau2", "beta1"), "_", model)
  )
}

selection_names <- function(model, max_mods) {
  paste0("selected", seq_len(max_mods), "_", model)
}

standard_names <- function(model, max_mods) {
  c(
    fit_names(model),
    selection_names(model, max_mods),
    paste0("runtime_", model)
  )
}

cv_names <- function(model, max_mods) {
  c(
    fit_names(paste0(model, "_min")),
    selection_names(paste0(model, "_min"), max_mods),
    fit_names(paste0(model, "_1se")),
    selection_names(paste0(model, "_1se"), max_mods),
    paste0("runtime_", model)
  )
}

bayes_names <- function(model, max_mods) {
  c(
    fit_names(model),
    paste0(c("divergent", "maxRhat", "minNeff"), "_", model),
    selection_names(model, max_mods),
    paste0("runtime_", model)
  )
}

result_names <- c(
  "rownum",
  "true_tau2",
  "true_beta",
  standard_names("rma", max_mods),
  cv_names("2step", max_mods),
  bayes_names("las", max_mods),
  bayes_names("hs", max_mods),
  cv_names("lrma", max_mods),
  standard_names("bivariate_selection", max_mods),
  standard_names("stepwise", max_mods),
  cv_names("bsma", max_mods)
)

stopifnot(!anyDuplicated(result_names))
write(as.character(Sys.time()), file.path(outdir, "time.log"))
foreach(
  rownum = seq_len(nrow(summarydata)),
  .packages = c("pema", "rstan", "glmnet", "lrma", "metafor"),
  .errorhandling = "remove",
  .final = function(x) NULL
) %dopar% {

  assign(".Random.seed", seeds[[rownum]], envir = .GlobalEnv)

  data <- do.call(
    sim_data,
    as.list(summarydata[rownum, c(
      "k_train", "i2", "vi_sd", "r2",
      "moderators", "model", "rho"
    )])
  )
  folds <- sample(
    rep(seq_len(5), length.out = nrow(data$training))
  )

  result_rma <- run_rma(data, max_mods = max_mods)
  result_2step <- run_2step(data, max_mods = max_mods, folds = folds)
  result_las <- run_brma_las(data, max_mods = max_mods)
  result_hs <- run_brma_hs(data, max_mods = max_mods)
  result_lrma <- run_lrma(data, max_mods = max_mods, folds = folds)
  result_bivariate <- run_bivariate_selection(data, max_mods = max_mods)
  result_stepwise <- run_stepwise(data, max_mods = max_mods)
  result_bsma <- run_bsma(data, max_mods = max_mods, folds = folds)

  out <- c(
    rownum,
    data$true_tau2,
    data$true_beta,
    result_rma,
    result_2step,
    result_las,
    result_hs,
    result_lrma,
    result_bivariate,
    result_stepwise,
    result_bsma
  )

  stopifnot(length(out) == length(result_names))

  names(out) <- result_names

  saveRDS(
    out,
    file.path(outdir, paste0("out_", rownum, ".rds")),
    compress = FALSE
  )
}
write(as.character(Sys.time()), file.path(outdir, "time.log"), append = TRUE)
#Close cluster
stopCluster(cl)
rm(cl)

# End of simulation -------------------------------------------------------


# Merge files -------------------------------------------------------------
library(data.table)
res <- as.data.table(readRDS(file.path(outdir, "summarydata.RData")))

f <- list.files(
  outdir,
  pattern = "^out_[0-9]+\\.rds$",
  full.names = TRUE
)

stopifnot(length(f) > 0L)

tab <- lapply(f, readRDS)

# Validate individual results before combining
valid <- lengths(tab) == length(result_names)

if (!all(valid)) {
  stop(
    "Incorrect output length in: ",
    paste(basename(f[!valid]), collapse = ", ")
  )
}

tab <- as.data.table(do.call(rbind, tab))
setnames(tab, result_names)

stopifnot(
  !anyDuplicated(tab$rownum),
  all(tab$rownum %in% res$rownum)
)

merged <- merge(
  res,
  tab,
  by = "rownum",
  all.x = TRUE,
  sort = TRUE
)

message("Completed replications: ", nrow(tab))
message("Missing replications: ", nrow(res) - nrow(tab))

saveRDS(
  merged,
  file.path(outdir, paste0("sim_results_", Sys.Date(), ".RData"))
)
