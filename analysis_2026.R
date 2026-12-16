# Simulation 2026: performance comparison
# With six relevant moderators among twelve candidates, indiscriminately
# selecting all moderators now yields an F1 score of .667
library(data.table)
library(ggplot2)

files <- list.files("output", pattern = "^sim_results_.*\\.RData$",
                    full.names = TRUE)
if (!length(files)) stop("No extended simulation results found in output/.")
# On Windows, ctime is creation time; on Unix it is metadata-change time.
if (.Platform$OS.type != "windows") {
  warning("Creation time is not portable in base R; using modification time.")
  times <- file.info(files)$mtime
} else {
  times <- file.info(files)$ctime
}
if (all(is.na(times))) stop("No usable file timestamps.")
input_file <- files[which.max(times)]
message("Reading ", input_file)
outdir <- "results"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dat <- as.data.table(readRDS(input_file))
# Prefer the new LRMA implementation, if present.
new_cols <- grep("_lrma_new(_min|_1se)?$", names(dat), value = TRUE)
if (length(new_cols)) {
  old_cols <- grep("_lrma(_min|_1se)?$", names(dat), value = TRUE)
  if (length(old_cols)) dat[, (old_cols) := NULL]
  setnames(dat, new_cols, sub("_lrma_new", "_lrma", new_cols, fixed = TRUE))
}

# Map the names produced by the simulation's result_names convention.
algorithms <- c(
  "rma",
  "bivariate_selection",
  "stepwise",
  "2step_min",
  "2step_1se",
  "las",
  "hs",
  "lrma_min",
  "lrma_1se",
  "bsma_min",
  "bsma_1se"
)

algorithm_labels <- c(
  rma = "RMA",
  bivariate_selection = "Bivariate",
  stepwise = "stepwise",
  `2step_min` = "Two-step (min)",
  `2step_1se` = "Two-step (1SE)",
  las = "BRMA (LASSO)",
  hs = "BRMA (HS)",
  lrma_min = "LRMA (min)",
  lrma_1se = "LRMA (1SE)",
  `2step` = "Two-step",
  lrma = "LRMA",
  bsma_min = "BSMA (min)",
  bsma_1se = "BSMA (1SE)",
  bsma = "BSMA"
)
label_algorithm <- function(x) {
  ids <- as.character(x)
  labels <- unname(algorithm_labels[ids])
  if (anyNA(labels)) stop("Unknown algorithm: ", paste(unique(ids[is.na(labels)]), collapse = ", "))
  labels
}
algorithm_scales <- function() {
  list(
    scale_color_manual(values = setNames(gray(seq(.1, .7, length.out = length(algorithms))), algorithms),
                       breaks = algorithms, labels = label_algorithm),
    scale_shape_manual(values = setNames(c(16, 17, 15, 18, 0, 1, 2, 5, 6), algorithms),
                       breaks = algorithms, labels = label_algorithm),
    scale_linetype_manual(values = setNames(c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash", "solid", "dashed", "dotdash"), algorithms),
                          breaks = algorithms, labels = label_algorithm)
  )
}

conditions <- c(
  "k_train",
  "i2",
  "vi_sd",
  "r2",
  "rho",
  "model"
)

stopifnot(all(conditions %in% names(dat)))

condition_labels <- c(
  k_train = "Sample Size",
  i2 = "I²",
  vi_sd = "Sampling variance SD",
  r2 = "Population R²",
  rho = "Correlation",
  model = "Model"
)

# Population parameters of the best linear approximation
dat[, true_beta_linear := fifelse(
  model == "cubic",
  3 * true_beta,
  true_beta
)]

dat[, true_tau2_linear := fifelse(
  model == "cubic",
  true_tau2 + true_beta^2 * (36 + 180 * rho^3),
  true_tau2
)]

# Read algorithm-specific outputs into a tidy table.
parts <- lapply(algorithms, function(a) {
  required <- paste0(c("r2.test_", "mse.test_", "beta1_", "tau2_"), a)
  missing <- setdiff(required, names(dat))
  if (length(missing)) stop("Missing columns for ", a, ": ", paste(missing, collapse = ", "))
  selection <- paste0("selected", seq_len(12), "_", a)

  if (!all(selection %in% names(dat)))
    stop("Missing selection indicators for ", a)

  sel <- as.matrix(dat[, ..selection])

  tp <- rowSums(sel[, 1:6, drop = FALSE])
  fp <- rowSums(sel[, 7:12, drop = FALSE])

  fn <- 6 - tp
  tn <- 6 - fp
  if (!all(selection %in% names(dat))) stop("Missing selection indicators for ", a)
  runtime_name <- paste0("runtime_", sub("_(min|1se)$", "", a))
  if (!runtime_name %in% names(dat)) stop("Missing runtime column: ", runtime_name)
  z <- copy(dat[, c(
    "rownum",
    conditions,
    "true_tau2",
    "true_beta",
    "true_beta_linear",
    "true_tau2_linear"
  ), with = FALSE])
  z[, `:=`(
    algorithm = a,
    test_r2 = as.numeric(dat[[paste0("r2.test_", a)]]),
    test_mse = as.numeric(dat[[paste0("mse.test_", a)]]),
    beta1 = as.numeric(dat[[paste0("beta1_", a)]]),
    tau2 = as.numeric(dat[[paste0("tau2_", a)]]),
    Sensitivity = tp / 6,
    Specificity = tn / 6,
    F1 = 2 * tp / (2 * tp + fp + fn),
    n_selected = tp + fp,
    exact_recovery = as.numeric(tp == 6 & fp == 0),
    runtime = as.numeric(dat[[runtime_name]]),
    test_mse_theta = dat[[paste0("mse_theta.test_", a)]],
    test_mse_fx = dat[[paste0("mse_fx.test_", a)]],
    test_relative_error = dat[[paste0("relative_error.test_", a)]],
    test_r2_fx = dat[[paste0("r2_fx.test_", a)]]
  )]
  z
})
long <- rbindlist(parts, use.names = TRUE)
long[, algorithm := factor(algorithm, levels = algorithms)]

# Helper functions
summarize_distribution <- function(x) {

  N <- length(x)
  x <- x[is.finite(x)]
  n <- length(x)

  list(
    n = n,
    proportion_success = n / N,
    mean = if (n) mean(x) else NA_real_,
    sd = if (n > 1L) sd(x) else NA_real_,
    mcse = if (n > 1L) sd(x) / sqrt(n) else NA_real_,
    rmse = if (n) sqrt(mean(x^2)) else NA_real_,
    mae = if (n) mean(abs(x)) else NA_real_,
    p2_5 = if (n) unname(quantile(x, .025)) else NA_real_,
    p97_5 = if (n) unname(quantile(x, .975)) else NA_real_
  )
}
write_csv <- function(x, name) {
  z <- copy(x)
  if ("algorithm" %in% names(z)) {
    z[, algorithm_id := as.character(algorithm)]
    z[, algorithm := label_algorithm(algorithm_id)]
  }
  fwrite(z, file.path(outdir, name))
}

# 1. Overall test R2
r2 <- dat[, .SD, .SDcols = c("rownum", grep("^r2\\.(train|test)_", names(dat), value = TRUE))]
r2 <- r2[, (paste0("r2.diff_", algorithms)) := lapply(algorithms, function(v){get(paste0("r2.test_", v)) - get(paste0("r2.train_", v))})]
r2 <- melt(r2, id.vars = "rownum")
r2[, variable := factor(variable)]
r2[, (c("metric", "algorithm")) := variable]
levels(r2$metric) <- gsub("_.+", "", levels(r2$metric))
levels(r2$algorithm) <- gsub("^.+?_", "", levels(r2$algorithm))
r2[, variable := NULL]
r2_overall <- r2[ , as.list(summarize_distribution(value)), by = .(algorithm, metric)]
r2_overall <- dcast(r2_overall, algorithm ~ metric, value.var = setdiff(names(r2_overall),c("algorithm", "metric")))
r2_overall <- r2_overall[, .SD, .SDcols = c("algorithm", "mean_r2.train",
                                            "mean_r2.test", "mean_r2.diff", "sd_r2.train", "sd_r2.test",
                                            "sd_r2.diff")]
write_csv(r2_overall, "01_r2_overall.csv")

# 2. Marginal R2 by one condition at a time

r2 <- dat[, .SD, .SDcols = c("rownum", conditions, grep("^r2\\.(train|test)_", names(dat), value = TRUE))]
r2 <- r2[, (paste0("r2.diff_", algorithms)) := lapply(algorithms, function(v){get(paste0("r2.test_", v)) - get(paste0("r2.train_", v))})]
r2 <- melt(r2, id.vars = c("rownum", conditions))
r2[, variable := factor(variable)]
r2[, (c("metric", "algorithm")) := variable]
levels(r2$metric) <- gsub("_.+", "", levels(r2$metric))
levels(r2$algorithm) <- gsub("^.+?_", "", levels(r2$algorithm))
r2[, variable := NULL]

r2_marginal <- rbindlist(lapply(conditions, function(cond) {
  z <- r2[, as.list(summarize_distribution(value)),
          by = c("algorithm", "metric", cond)]
  setnames(z, cond, "level")
  z[, `:=`(condition = cond, level = as.character(level))]
  z
}), use.names = TRUE)

r2_marginal <- dcast(
  r2_marginal,
  algorithm + condition + level ~ metric,
  value.var = setdiff(names(r2_marginal),
                      c("algorithm", "condition", "level", "metric"))
)

r2_marginal <- r2_marginal[, .SD, .SDcols = c(
  "algorithm", "condition", "level",
  "mean_r2.train", "mean_r2.test", "mean_r2.diff",
  "sd_r2.train", "sd_r2.test", "sd_r2.diff"
)]
write_csv(r2_marginal, "02_test_r2_marginal.csv")

# Plot r2

# Keep each factor's original order (and avoid overlapping level labels).
condition_levels <- lapply(conditions, function(cond) {
  x <- dat[[cond]]
  if (is.factor(x)) levels(x) else if (is.numeric(x)) as.character(sort(unique(x))) else unique(as.character(x))
})
names(condition_levels) <- conditions
x_levels <- unlist(Map(function(cond, lev) paste(cond, lev, sep = "__"),
                       conditions, condition_levels), use.names = FALSE)
r2_marginal[, x_level := factor(paste(condition, level, sep = "__"), levels = x_levels)]
r2_marginal[, condition := factor(condition, levels = conditions)]

# Continuous conditions have many unique values. For plotting only, use
# equal-frequency bins; CSV tables retain the original exact condition values.
plot_r2 <- rbindlist(lapply(conditions, function(cond) {
  z <- copy(long)
  x <- dat[[cond]]
  if (is.numeric(x) && uniqueN(x) > 12L) {
    breaks <- unique(quantile(x, probs = seq(0, 1, length.out = 7), na.rm = TRUE))
    if (length(breaks) > 2L) z[, level := as.character(cut(get(cond), breaks = breaks,
                                                           include.lowest = TRUE, ordered_result = TRUE))]
    else z[, level := as.character(get(cond))]
  } else z[, level := as.character(get(cond))]
  z[, .(value = mean(test_r2, na.rm = TRUE)), by = .(algorithm, level)][, condition := cond][]
}), use.names = TRUE)
plot_r2[!is.finite(value), value := NA_real_]
plot_r2[, condition := factor(condition, levels = conditions)]
plot_r2[, factor_level := paste(condition, level, sep = "__")]
plot_levels <- unique(plot_r2[, .(condition, factor_level, level)])
setorder(plot_levels, condition)
# Explicitly restore original order for discrete conditions.
plot_order <- unlist(lapply(conditions, function(cond) {
  vals <- plot_levels[condition == cond, unique(level)]
  original <- condition_levels[[cond]]
  if (all(vals %in% original)) vals <- original[original %in% vals]
  else vals <- sort(vals)
  paste(cond, vals, sep = "__")
}), use.names = FALSE)
plot_r2[, factor_level := factor(factor_level, levels = plot_order)]

g_r2 <- ggplot(plot_r2, aes(factor_level, value, group = algorithm,
                            color = algorithm, shape = algorithm, linetype = algorithm)) +
  geom_line(na.rm = TRUE, linewidth = .55) + geom_point(na.rm = TRUE, size = 1.7) +
  facet_grid(~ condition, scales = "free_x", space = "free_x", labeller = labeller(condition = condition_labels)) +
  scale_x_discrete(labels = function(x) sub("^.*?__", "", x)) +
  algorithm_scales() +
  #scale_shape_manual(values = setNames(c(16, 17, 15, 18, 0, 1, 2), algorithms)) +
  #scale_linetype_manual(values = setNames(c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash", "solid"), algorithms)) +
  labs(x = NULL, y = "Mean test R²", color = "Algorithm", shape = "Algorithm", linetype = "Algorithm") +
  theme_bw() + theme(legend.position = "bottom", axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(outdir, "02_test_r2_marginal.pdf"), g_r2, width = 15, height = 5.5)

# 3. Paired relative prediction error comparisons -------------------------

# Positive improvement indicates superior performance of LRMA.
error_metric <- "test_relative_error"

stopifnot(error_metric %in% names(long))
stopifnot(!anyDuplicated(long[, .(rownum, algorithm)]))

# Pair LRMA solutions with competing algorithms
paired <- merge(
  long[
    algorithm %in% c("lrma_min", "lrma_1se"),
    .(
      rownum,
      lrma = as.character(algorithm),
      error_lrma = get(error_metric)
    )
  ],
  long[
    ,
    .(
      rownum,
      comparator = as.character(algorithm),
      error_other = get(error_metric)
    )
  ],
  by = "rownum",
  allow.cartesian = TRUE
)

paired <- paired[lrma != comparator]

# Retain valid paired observations
paired <- paired[
  is.finite(error_lrma) & is.finite(error_other)
]

paired[, improvement := error_other - error_lrma]

paired[, relative_improvement := fifelse(
  error_other > 0,
  improvement / error_other,
  NA_real_
)]

# Summarize paired comparisons
paired_summary <- paired[, c(
  summarize_distribution(improvement),
  .(
    mean_relative_improvement = mean(
      relative_improvement, na.rm = TRUE
    ),
    pct_lrma_better = 100 * mean(improvement > 0),
    pct_equal = 100 * mean(improvement == 0),
    pct_lrma_worse = 100 * mean(improvement < 0)
  )
), by = .(lrma, comparator)]

# Add informative labels while retaining algorithm identifiers
paired_summary[, `:=`(
  lrma_id = lrma,
  comparator_id = comparator,
  lrma = label_algorithm(lrma),
  comparator = label_algorithm(comparator)
)]

write_csv(
  paired_summary,
  "03_paired_prediction_improvements.csv"
)


# Identify the best-performing algorithm per replication ------------------

# Numerical tolerance for identifying tied solutions
tie_tol <- 1e-10

wins <- long[
  algorithm %in% algorithms & is.finite(get(error_metric)),
  .(
    algorithm = as.character(algorithm),
    error = get(error_metric)
  ),
  by = rownum
]

# Require valid results for every competing algorithm
wins <- wins[, {

  if (.N == length(algorithms) &&
      uniqueN(algorithm) == length(algorithms)) {

    best_error <- min(error)

    tied <- abs(error - best_error) <=
      tie_tol * max(1, abs(best_error))

    .(
      winner = if (sum(tied) == 1L) {
        algorithm[tied]
      } else {
        "Tie"
      },
      n_tied = sum(tied),
      best_error = best_error
    )

  } else {
    NULL
  }

}, by = rownum]


# Proportion of replications in which each algorithm performs best ---------

win_summary <- data.table(algorithm = algorithms)

win_summary[, `:=`(
  n_wins = vapply(
    algorithms,
    function(a) sum(wins$winner == a),
    integer(1)
  ),
  n_complete_replications = nrow(wins),
  n_total_replications = uniqueN(long$rownum),
  n_ties = sum(wins$n_tied > 1L)
)]

win_summary[, proportion_lowest := fifelse(
  n_complete_replications > 0,
  n_wins / n_complete_replications,
  NA_real_
)]

write_csv(
  win_summary,
  "03_lowest_prediction_error_proportions.csv"
)


# Classification tree predicting the best-performing algorithm ------------

library(rpart)
library(rpart.plot)
library(svglite)

# Merge simulation conditions and winning algorithms by replication ID.
# Exclude tied solutions from the classification tree.
whichbest <- merge(
  unique(dat[, c("rownum", conditions), with = FALSE]),
  wins[n_tied == 1L, .(rownum, winner)],
  by = "rownum"
)

whichbest[, winner := factor(
  label_algorithm(winner),
  levels = label_algorithm(algorithms)
)]

whichbest[, winner := droplevels(winner)]

# Treat the population model as categorical
whichbest[, model := factor(model)]

set.seed(631)

if (nrow(whichbest) > 0L &&
    nlevels(whichbest$winner) > 1L) {

  fit <- rpart(
    reformulate(conditions, response = "winner"),
    data = whichbest,
    method = "class",
    control = rpart.control(
      minbucket = max(1L, round(.01 * nrow(whichbest))),
      cp = .001,
      xval = 10
    )
  )

  # Prune using the one-standard-error rule
  cp_table <- fit$cptable

  idx_min <- which.min(cp_table[, "xerror"])

  threshold <- cp_table[idx_min, "xerror"] +
    cp_table[idx_min, "xstd"]

  cp_1se <- max(
    cp_table[cp_table[, "xerror"] <= threshold, "CP"]
  )

  fit_pruned <- prune(fit, cp = cp_1se)

  svglite(
    file.path(outdir, "plot_tree_whichbest.svg"),
    width = 12,
    height = 8
  )

  rpart.plot(
    fit_pruned,
    type = 2,
    extra = 104,
    fallen.leaves = TRUE,
    roundint = FALSE
  )

  dev.off()

  saveRDS(
    fit_pruned,
    file.path(outdir, "tree_whichbest.rds")
  )
}

# 4. Selection metrics: x1 is true positive; x2 is true negative.
# long[, `:=`(Sensitivity = selected1, Specificity = 1 - selected2)]
# long[, `:=`(tp = selected1, fp = selected2, fn = 1 - selected1)]
# #long[, precision := fifelse(tp + fp > 0, tp / (tp + fp), NA_real_)]
# long[, F1 := fifelse(2 * tp + fp + fn > 0, 2 * tp / (2 * tp + fp + fn), NA_real_)]
selection_overall <- long[, .(n = .N,
                              Sensitivity = mean(Sensitivity, na.rm = TRUE),
                              Specificity = mean(Specificity, na.rm = TRUE),
                              #precision = mean(precision, na.rm = TRUE),
                              F1 = mean(F1, na.rm = TRUE)), by = algorithm]
write_csv(selection_overall, "04_selection_overall.csv")

# 5. Marginal selection performance
selection_marginal <- rbindlist(lapply(conditions, function(cond) {
  z <- long[, .(n = .N,
                Sensitivity = mean(Sensitivity, na.rm = TRUE),
                Specificity = mean(Specificity, na.rm = TRUE),
                #precision = mean(precision, na.rm = TRUE),
                F1 = mean(F1, na.rm = TRUE)), by = c("algorithm", cond)]
  setnames(z, cond, "level")
  z[, `:=`(condition = cond, level = as.character(level))]
  z
}), use.names = TRUE)
write_csv(selection_marginal, "05_selection_marginal.csv")

# Reshape selection metrics to long format
selection_plot <- melt(
  selection_marginal,
  id.vars = c("algorithm", "condition", "level"),
  measure.vars = c("Sensitivity", "Specificity", "F1"),
  variable.name = "metric",
  value.name = "value"
)
selection_plot <- selection_plot[!is.na(algorithm), ]
# Set metric order
selection_plot[, metric := ordered(
  metric,
  levels = c("F1", "Sensitivity", "Specificity"))]

# Preserve algorithm order
selection_plot[, algorithm := factor(
  algorithm,
  levels = algorithms
)]

selection_plot[, factor_level := ordered(
  paste(condition, level, sep = "__"),
  levels = plot_order
)]



# Plot

g_selection <- ggplot(
  selection_plot,
  aes(
    x = factor_level,
    y = value,
    group = algorithm,
    color = algorithm,
    shape = algorithm,
    linetype = algorithm
  )
) +
  geom_line(na.rm = TRUE, linewidth = 0.55) +
  geom_point(na.rm = TRUE, size = 1.7) +
  facet_grid(
    metric ~ condition,
    scales = "free_x",
    space = "free_x",
    labeller = labeller(condition = condition_labels)
  ) +
  scale_x_discrete(
    labels = function(x) sub("^.*?__", "", x)
  ) +
  # scale_color_manual(
  #   values = c(
  #     "F1 score" = "black",
  #     "Specificity" = "gray40",
  #     "Sensitivity" = "gray80"
  #   )
  # ) +
  # scale_shape_manual(
  #   values = c(
  #     "Sensitivity" = 16,
  #     "Specificity" = 17,
  #     "F1 score" = 15
  #   )
  # ) +
  # scale_linetype_manual(
  #   values = c(
  #     "F1 score" = "solid",
  #     "Specificity" = "dashed",
  #     "Sensitivity" = "dotted"
  #   )
  # ) +
  algorithm_scales() +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25)
  ) +
  labs(
    x = NULL,
    y = "Mean selection performance",
    color = NULL,
    shape = NULL,
    linetype = NULL
  ) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = "gray90"),
    panel.grid.minor = element_blank()
  )

# Save
ggsave(
  file.path(outdir, "selection_marginal.pdf"),
  g_selection,
  width = 15,
  height = max(6, 1.5 * length(algorithms))
)


# 6. Bias for beta1 and tau2. For cubic models, interpret beta1 carefully.
long[, `:=`(
  bias_beta1 = beta1 - true_beta_linear,
  bias_tau2 = tau2 - true_tau2_linear
)]
bias_long <- melt(long, id.vars = c("rownum", "algorithm", conditions),
                  measure.vars = c("bias_beta1", "bias_tau2"),
                  variable.name = "parameter", value.name = "bias")
bias_overall <- bias_long[, summarize_distribution(bias), by = .(algorithm, parameter)]
write_csv(bias_overall, "06_parameter_bias_overall.csv")

# 7. Marginal bias by condition
bias_marginal <- rbindlist(lapply(conditions, function(cond) {
  z <- bias_long[, summarize_distribution(bias), by = c("algorithm", "parameter", cond)]
  setnames(z, cond, "level")
  z[, `:=`(condition = cond, level = as.character(level))]
  z
}), use.names = TRUE)
write_csv(bias_marginal, "07_parameter_bias_marginal.csv")

# 8. Speed ratios, within condition (same replication). Ratio > 1 means lrma faster.
# CV min/1se share runtime: compare against each other model's total runtime.
library(data.table)
library(ggplot2)

# Identify runtime columns automatically
runtime_cols <- paste0("runtime_", unique(sub("_(min|1se)$", "", algorithms)))

# Reshape to long format
runtime_long <- melt(
  as.data.table(dat),
  measure.vars = runtime_cols,
  variable.name = "algorithm",
  value.name = "runtime"
)

# Remove prefix
runtime_long[, algorithm := sub("^runtime_", "", algorithm)]

# Remove invalid runtimes
runtime_long <- runtime_long[
  is.finite(runtime) & runtime > 0
]

# Order algorithms by median runtime
runtime_long[, algorithm := reorder(algorithm, runtime, median)]

# Plot
g_speed <- ggplot(runtime_long, aes(x = algorithm, y = runtime)) +
  geom_boxplot(fill = "steelblue", alpha = 0.7) +
  scale_y_log10() +
  scale_x_discrete(labels = label_algorithm) +
  labs(
    x = "Algorithm",
    y = "Runtime (seconds, log scale)",
    title = "Computational performance"
  ) +
  theme_bw() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
ggsave(file.path(outdir, "g_speed.pdf"), g_speed, device = "pdf", width = 15, height = 10, units = "cm")
speed_summary <- runtime_long[, summarize_distribution(runtime), by = .(algorithm)]

write_csv(speed_summary, "08_speed_ratios_overall.csv")

# Interaction between I2 and vi_sd
precision_performance <- long[, .(
  error = mean(test_relative_error, na.rm = TRUE)
), by = .(algorithm, i2, vi_sd)]

precision_performance[, vi_sd := factor(vi_sd)]

g_precision <- ggplot(
  precision_performance,
  aes(
    x = factor(i2),
    y = error,
    color = algorithm,
    shape = algorithm,
    linetype = algorithm,
    group = algorithm
  )
) +
  geom_line() +
  geom_point() +
  facet_wrap(
    ~ vi_sd,
    labeller = label_both
  ) +
  algorithm_scales() +
  labs(
    x = expression(I^2),
    y = "Mean relative prediction error",
    color = "Algorithm",
    shape = "Algorithm",
    linetype = "Algorithm"
  ) +
  theme_bw() +
  theme(legend.position = "bottom")

ggsave(
  file.path(outdir, "precision_interaction.pdf"),
  g_precision,
  width = 10,
  height = 5
)

write_csv(
  precision_performance,
  "09_precision_interaction.csv"
)

time_file <- file.path("output", "time.log")
sim_time <- NA_real_
if (file.exists(time_file)) {
  times <- as.POSIXct(readLines(time_file))
  if (length(times) >= 2L) sim_time <- abs(difftime(tail(times, 1), times[1], units = "hours"))
}
# Text report
sink(file.path(outdir, "results.txt"))
cat("SIMULATION 2026: ANALYSIS SUMMARY\n", strrep("=", 45), "\n\n")
cat("Simulation runtime:", sim_time, "\n\n")
cat("Replications:", uniqueN(dat$rownum), "\nAlgorithms:", paste(label_algorithm(algorithms), collapse = ", "), "\n\n")
sink()
