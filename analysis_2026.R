# Simulation 2026: performance comparison
library(data.table)
library(ggplot2)

input_dir <- "output"
outdir <- "results"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
files <- list.files(input_dir, "^sim_results_.*\\.RData$", full.names = TRUE)
if (!length(files)) stop("No simulation results found.")
info <- file.info(files)
times <- if (.Platform$OS.type == "windows") info$ctime else info$mtime
if (all(is.na(times))) stop("No usable timestamps.")
input_file <- files[which.max(times)]
message("Reading ", input_file)
dat <- as.data.table(readRDS(input_file))
stopifnot(!anyDuplicated(dat$rownum))

algorithm_labels <- c(
  rma = "RMA", bivariate_selection = "Bivariate", stepwise = "stepwise",
  `2step_min` = "Two-step (min)", `2step_1se` = "Two-step (1SE)",
  las = "BRMA (LASSO)", hs = "BRMA (HS)",
  lrma_min = "LRMA (min)", lrma_1se = "LRMA (1SE)",
  `2step` = "Two-step", lrma = "LRMA"
)
algorithms <- names(algorithm_labels)[1:9]
label_algorithm <- function(x) unname(algorithm_labels[as.character(x)])

# Prefer the newer LRMA columns in legacy results.
new_cols <- grep("_lrma_new(_min|_1se)?$", names(dat), value = TRUE)
if (length(new_cols)) {
  target <- sub("_lrma_new", "_lrma", new_cols, fixed = TRUE)
  old <- intersect(target, names(dat))
  if (length(old)) dat[, (old) := NULL]
  setnames(dat, new_cols, target)
}

conditions <- intersect(c("k_train", "i2", "vi_sd", "r2", "rho", "model"), names(dat))
fac <- conditions[vapply(conditions, function(v) uniqueN(dat[[v]], na.rm = TRUE) > 1L, logical(1))]
if (!length(fac)) stop("No varying simulation conditions.")
stopifnot(all(c("true_beta", "true_tau2", "model", "rho") %in% names(dat)))
stopifnot(all(dat$model %in% c("linear", "cubic")))
if ("moderators" %in% names(dat)) stopifnot(all(dat$moderators == 12L))

# Targets for the best linear approximation (six relevant moderators).
dat[, true_beta_linear := fifelse(model == "cubic", 3 * true_beta, true_beta)]
dat[, true_tau2_linear := fifelse(model == "cubic",
                                  true_tau2 + true_beta^2 * (36 + 180 * rho^3), true_tau2)]

long <- rbindlist(lapply(algorithms, function(a) {
  cols <- paste0(c("r2.train_", "r2.test_", "beta1_", "tau2_"), a)
  selection <- paste0("selected", 1:12, "_", a)
  missing <- setdiff(c(cols, selection), names(dat))
  if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))
  sel <- as.matrix(dat[, ..selection])
  stopifnot(all(is.na(sel) | sel %in% c(0, 1)))
  z <- copy(dat[, c("rownum", conditions), with = FALSE])
  z[, `:=`(
    algorithm = a,
    train_r2 = dat[[cols[1L]]],
    test_r2 = dat[[cols[2L]]],
    Sensitivity = rowMeans(sel[, 1:6, drop = FALSE]),
    Specificity = 1 - rowMeans(sel[, 7:12, drop = FALSE]),
    bias_beta1 = dat[[cols[3L]]] - dat$true_beta_linear,
    bias_tau2 = dat[[cols[4L]]] - dat$true_tau2_linear
  )]

  z[, `:=`(
    Accuracy = (Sensitivity + Specificity) / 2,
    F1 = 2 * Sensitivity / (2 + Sensitivity - Specificity),
    abs_bias_beta1 = abs(bias_beta1),
    abs_bias_tau2 = abs(bias_tau2)
  )]
  z
}))
long[, algorithm := factor(algorithm, levels = algorithms)]

# Shared helpers ----------------------------------------------------------
write_csv <- function(x, name) {
  z <- copy(x)
  if ("algorithm" %in% names(z)) {
    z[, algorithm := label_algorithm(algorithm)]
  }

  fwrite(z, file.path(outdir, name))
}

mean_valid <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) mean(x) else NA_real_
}

summarize_metrics <- function(metrics) {
  long[, lapply(.SD, mean_valid), by = algorithm, .SDcols = metrics]
}

# Partial eta squared via adjusted sums of squares. For interactions,
# use orthonormal algorithm contrasts on complete paired replications.
# Multivariate residual SS is the sum of residual SS over contrasts.
# This avoids large replication dummy matrices and repeated long-data fits.
calculate_effects <- function(outcome) {
  d <- long[is.finite(get(outcome)), c("rownum", "algorithm", fac, outcome), with = FALSE]
  setnames(d, outcome, "value")
  d[, (fac) := lapply(.SD, factor), .SDcols = fac]
  stopifnot(!anyDuplicated(d[, .(rownum, algorithm)]))
  ref <- d[algorithm == "lrma_min"]
  wide <- dcast(d, as.formula(paste(paste(c("rownum", fac), collapse = " + "), "~ algorithm")),
                value.var = "value", drop = TRUE)
  for (a in setdiff(algorithms, names(wide))) wide[, (a) := NA_real_]
  Y <- as.matrix(wide[, ..algorithms])
  keep <- rowSums(!is.finite(Y)) == 0L
  wide <- wide[keep]
  Y <- Y[keep, , drop = FALSE]
  C <- qr.Q(qr(contr.helmert(length(algorithms))))

  eta <- function(data, response) {
    ans <- setNames(rep(NA_real_, length(fac)), fac)
    if (!nrow(data)) return(ans)
    active <- fac[vapply(fac, function(v) uniqueN(data[[v]]) > 1L, logical(1))]
    if (!length(active)) return(ans)
    data <- droplevels(as.data.frame(data))
    X <- model.matrix(reformulate(active), data)
    assignment <- attr(X, "assign")
    q <- qr(X)
    if (q$rank < ncol(X) || nrow(X) <= q$rank) return(ans)
    rss <- sum(qr.resid(q, response)^2)
    for (j in seq_along(active)) {
      reduced <- X[, assignment != j, drop = FALSE]
      ss <- max(0, sum(qr.resid(qr(reduced), response)^2) - rss)
      ans[active[j]] <- if (ss + rss > 0) ss / (ss + rss) else NA_real_
    }
    ans
  }
  data.table(metric = outcome, term = fac,
             eta2_lrma = unname(eta(ref, ref$value)),
             eta2_interaction = unname(eta(wide, Y %*% C)))
}

# Marginal plots: one column per varying simulation condition.
condition_labels <- c(k_train = "Sample size", i2 = "Typical I2",
                      vi_sd = "Sampling variance SD", r2 = "Population R2",
                      rho = "Correlation", model = "Model")

metric_labels <- c(train_r2 = "Training R2", test_r2 = "Test R2",
                   r2_diff = "Test - training R2", Sensitivity = "Sensitivity",
                   Specificity = "Specificity", Accuracy = "Accuracy",
                   bias_beta1 = "Signed beta1 error", bias_tau2 = "Signed tau2 error",
                   abs_bias_beta1 = "Absolute beta1 error", abs_bias_tau2 = "Absolute tau2 error",
                   runtime = "Runtime (seconds)", difference = "Seconds saved by LRMA",
                   ratio = "Runtime / LRMA runtime")

plot_marginal <- function(data, metrics, filename, bounded = FALSE,
                          ids = algorithms) {
  z <- melt(data, id.vars = c("algorithm", fac), measure.vars = metrics,
            variable.name = "metric", value.name = "value")
  lev <- lapply(fac, function(f) {
    x <- dat[[f]]
    if (is.factor(x)) levels(x) else as.character(sort(unique(x)))
  })
  keys <- unlist(Map(function(f, x) paste(f, x, sep = "__"), fac, lev),
                 use.names = FALSE)
  p <- rbindlist(lapply(fac, function(f) {
    tmp <- z[, .(value = mean_valid(value)), by = c("algorithm", "metric", f)]
    setnames(tmp, f, "level")
    tmp[, `:=`(condition = f, level = as.character(level))]
    tmp
  }))
  p[, factor_level := factor(paste(condition, level, sep = "__"), levels = keys)]
  p[, condition := factor(condition, levels = fac)]
  p[, metric := factor(metric, levels = metrics)]
  p[, algorithm := factor(algorithm, levels = ids)]
  g <- ggplot(p, aes(factor_level, value, color = algorithm,
                     group = algorithm, shape = algorithm)) +
    geom_point(na.rm = TRUE, size = 1.7) +
    geom_line(na.rm = TRUE, linewidth = .5) +
    facet_grid(metric ~ condition, scales = "free", space = "free_x",
               labeller = labeller(metric = metric_labels, condition = condition_labels)) +
    scale_x_discrete(labels = function(x) sub("^.*?__", "", x)) +
    scale_color_discrete(breaks = ids, labels = label_algorithm) +
    scale_shape_manual(values = setNames(rep_len(c(16,17,15,18,0,1,2,5,6), length(ids)), ids),
                       breaks = ids, labels = label_algorithm) +
    labs(x = "Simulation condition", y = "Mean", color = "Algorithm", shape = "Algorithm") +
    theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1),
                       strip.text = element_text(size = 9), legend.position = "bottom")
  if (bounded) g <- g + coord_cartesian(ylim = c(0, 1))
  ggsave(file.path(outdir, filename), g, width = 15,
         height = max(4.5, 2.2 * length(metrics) + 1.5))
}

# 1. Predictive performance ----------------------------------------------
long[, r2_diff := test_r2 - train_r2]
r2_overall <- summarize_metrics(c("train_r2", "test_r2", "r2_diff"))
setnames(r2_overall, c("train_r2", "test_r2", "r2_diff"),
         c("mean_r2.train", "mean_r2.test", "mean_r2.diff"))
write_csv(r2_overall, "01_r2_overall.csv")
plot_marginal(long, c("test_r2"), "Supplemental_Figure_1_r2.pdf")

# 2. Moderator selection -------------------------------------------------
selection_metrics <- c("Sensitivity", "Specificity", "F1")
write_csv(summarize_metrics(selection_metrics), "02_selection_overall.csv")
plot_marginal(long, selection_metrics, "Supplemental_Figure_2_selection.pdf", bounded = TRUE)

# 3. Parameter estimation ------------------------------------------------

bias_by_condition <- long[, .(
  bias_beta1 = mean(bias_beta1, na.rm = TRUE),
  bias_tau2 = mean(bias_tau2, na.rm = TRUE),
  var_beta1 = var(bias_beta1, na.rm = TRUE),
  var_tau2 = var(bias_tau2, na.rm = TRUE)
), by = c("algorithm", conditions)]

bias_metrics <- c(
  "bias_beta1", "bias_tau2",
  "var_beta1", "var_tau2"
)

bias_overall <- bias_by_condition[, lapply(
  .SD, mean, na.rm = TRUE
), by = algorithm, .SDcols = bias_metrics]
bias_overall <- bias_overall[, c(1, 2,4,3,5)]
write_csv(bias_overall, "03_bias_overall.csv")

plot_marginal(
  bias_by_condition,
  bias_metrics,
  "Supplemental_Figure_3_bias.pdf"
)

# 4. Runtime -------------------------------------------------------------
# CV solutions share one fitting runtime; count each procedure once.
runtime_ids <- unique(sub("_(min|1se)$", "", algorithms))
runtime_cols <- paste0("runtime_", runtime_ids)
stopifnot(all(runtime_cols %in% names(dat)))
runtime_long <- melt(dat[, c("rownum", fac, runtime_cols), with = FALSE],
                     id.vars = c("rownum", fac), variable.name = "algorithm", value.name = "runtime")
runtime_long[, algorithm := sub("^runtime_", "", algorithm)]
runtime_long[!is.finite(runtime) | runtime < 0, runtime := NA_real_]
ref <- runtime_long[algorithm == "lrma", .(rownum, runtime_lrma = runtime)]
runtime_long <- merge(runtime_long, ref, by = "rownum", all.x = TRUE)
runtime_long[, difference := runtime - runtime_lrma]
runtime_long[, ratio := fifelse(runtime_lrma > 0, runtime / runtime_lrma, NA_real_)]
runtime_overall <- runtime_long[, .(mean_runtime = mean_valid(runtime),
                                    mean_difference = mean_valid(difference), mean_ratio = mean_valid(ratio)), by = algorithm]
runtime_overall[, algorithm := factor(algorithm, levels = runtime_ids)]
setorder(runtime_overall, algorithm)
write_csv(runtime_overall, "04_runtime_overall.csv")
plot_marginal(runtime_long, c("runtime", "difference", "ratio"), "Supplemental_Figure_4_runtime.pdf", ids = runtime_ids)

# Combine effect sizes across all outcome metrics --------------------------

metrics <- c(
  "test_r2",
  "F1",
  "bias_beta1",
  "bias_tau2",
  "abs_bias_beta1",
  "abs_bias_tau2"
)

effects <- rbindlist(lapply(metrics, calculate_effects))

effects[, metric := factor(metric, levels = metrics)]

# Main effects of simulation conditions on LRMA (min)
effects_lrma <- dcast(
  effects,
  term ~ metric,
  value.var = "eta2_lrma"
)

# Algorithm-by-condition interactions
effects_interactions <- dcast(
  effects,
  term ~ metric,
  value.var = "eta2_interaction"
)

# Preserve the original order of simulation conditions
effects_lrma <- effects_lrma[match(fac, term)]
effects_interactions <- effects_interactions[match(fac, term)]

# Export
write_csv(effects_lrma, "eta2_lrma.csv")
write_csv(effects_interactions, "eta2_interactions.csv")
