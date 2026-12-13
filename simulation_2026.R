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
source("sim_data.R")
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
  vi = c(.001, .01, .1),
  r2 = c(0.05, 0.20, 0.50),
  moderators = c(2L, 4L, 6L),
  model = c("x[, 1]", "x[, 1]^3")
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
write(as.character(Sys.time()), file.path(outdir, "time.log"))
foreach(rownum = 1:nrow(summarydata), .packages = c("pema", "sn", "rstan", "glmnet", "lrma", "metafor"), .errorhandling = "remove", .final = function(x) NULL) %dopar% {
  # rownum <- sample.int(nrow(summarydata), 1L)
  assign(".Random.seed", seeds[[rownum]], envir = .GlobalEnv)
  data <- do.call(sim_data, as.list(summarydata[rownum, c("k_train", "vi", "r2", "moderators", "model")]))

  result_rma <- run_rma(data, max_mods = max_mods)
  result_2step <- run_2step(data, max_mods = max_mods)
  result_las <- run_brma_las(data, max_mods = max_mods)
  result_hs  <- run_brma_hs(data, max_mods = max_mods)
  folds <- sample(rep(seq_len(5), length.out = nrow(data$training)))
  result_lrma_new <- run_lrma_new(data, max_mods = max_mods, folds = folds)
  lambdas <- attr(result_lrma_new, "lambda")
  result_lrma <- run_lrma(data, max_mods = max_mods, lambdas = if(!is.null(lambdas)){lambdas}else{NULL}, folds = folds)

  out <- do.call(c, list(
    rownum,
    data$true_tau2,
    data$true_beta,
    result_rma,
    result_2step,
    result_las,
    result_hs,
    result_lrma,
    result_lrma_new
  ))
  saveRDS(out, file.path(outdir, paste0("out_", rownum, ".rds")), compress = FALSE)
}
write(as.character(Sys.time()), file.path(outdir, "time.log"), append = TRUE)
#Close cluster
stopCluster(cl)
rm(cl)

# End of simulation -------------------------------------------------------


# Merge files -------------------------------------------------------------
library(data.table)
res <- as.data.table(readRDS(file.path(outdir, "summarydata.RData")))

f <- list.files(path = outdir, pattern = "^out_", full.names = TRUE)
tab <- lapply(f, readRDS)
tab <- do.call(rbind, tab)
tab <- data.table(tab)
names(tab) <- paste0("X", seq_len(ncol(tab)))

accuracy_metrics <- c("r2", "mse", "r_actual_pred")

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
  cv_names("lrma_new", max_mods)
)
setnames(tab, names(tab), result_names)
setorderv(tab, cols = c("rownum"), order=1L, na.last=FALSE)
setorderv(res, cols = c("rownum"), order=1L, na.last=FALSE)
merged <- merge(
  res,
  tab,
  by = "rownum",
  all.x = TRUE,
  sort = TRUE
)


saveRDS(merged, file.path(outdir, paste0("sim_results_", Sys.Date(), ".RData")))
