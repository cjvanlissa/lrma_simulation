# Simulation 2026: performance comparison
library(data.table)
library(ggplot2)

files <- list.files("output", pattern = "^sim_results_.*_extended\\.RData$",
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
  "2step_min",
  "2step_1se",
  "las",
  "hs",
  "lrma_min",
  "lrma_1se"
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
  lrma = "LRMA"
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

conditions <- intersect(c("k_train", "vi", "r2", "moderators", "model"), names(dat))

dat[, true_tau2 := 1]
dat[, true_beta := sqrt(as.numeric(as.character(r2)) / (1 - as.numeric(as.character(r2))) *
                          true_tau2 / fifelse(as.character(model) == "x[, 1]^3", 15, 1))]

# Read algorithm-specific outputs into a tidy table.
parts <- lapply(algorithms, function(a) {
  required <- paste0(c("r2.test_", "mse.test_", "beta1_", "tau2_"), a)
  missing <- setdiff(required, names(dat))
  if (length(missing)) stop("Missing columns for ", a, ": ", paste(missing, collapse = ", "))
  selection <- paste0("selected", 1:2, "_", a)
  if (!all(selection %in% names(dat))) stop("Missing selection indicators for ", a)
  runtime_name <- paste0("runtime_", sub("_(min|1se)$", "", a))
  if (!runtime_name %in% names(dat)) stop("Missing runtime column: ", runtime_name)
  z <- copy(dat[, c("rownum", conditions, "true_tau2", "true_beta"), with = FALSE])
  z[, `:=`(
    algorithm = a,
    test_r2 = as.numeric(dat[[paste0("r2.test_", a)]]),
    test_mse = as.numeric(dat[[paste0("mse.test_", a)]]),
    beta1 = as.numeric(dat[[paste0("beta1_", a)]]),
    tau2 = as.numeric(dat[[paste0("tau2_", a)]]),
    selected1 = as.numeric(dat[[selection[1]]]),
    selected2 = as.numeric(dat[[selection[2]]]),
    runtime = as.numeric(dat[[runtime_name]])
  )]
  z
})
long <- rbindlist(parts, use.names = TRUE)
long[, algorithm := factor(algorithm, levels = algorithms)]

# Helper functions
summarize_distribution <- function(x) {
  N <- length(x)
  x <- x[is.finite(x)]
  list(
    n = length(x)/N,
    mean = mean(x),
    sd = sd(x),
    p2_5 = unname(quantile(x, .025)) ,
    p97_5 = unname(quantile(x, .975)))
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
  facet_grid(~ condition, scales = "free_x", space = "free_x") +
  scale_x_discrete(labels = function(x) sub("^.*?__", "", x)) +
  algorithm_scales() +
  #scale_shape_manual(values = setNames(c(16, 17, 15, 18, 0, 1, 2), algorithms)) +
  #scale_linetype_manual(values = setNames(c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash", "solid"), algorithms)) +
  labs(x = NULL, y = "Mean test R²", color = "Algorithm", shape = "Algorithm", linetype = "Algorithm") +
  theme_bw() + theme(legend.position = "bottom", axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(outdir, "02_test_r2_marginal.pdf"), g_r2, width = 15, height = 5.5)

# 3. Paired test MSE differences. Positive = lrma lower MSE.
# paired <- merge(long[algorithm %in% c("lrma_min", "lrma_1se"),
#                      .(rownum, lrma = as.character(algorithm), mse_lrma = test_mse)],
#                 long[, .(rownum, comparator = as.character(algorithm), mse_other = test_mse)],
#                 by = "rownum", allow.cartesian = TRUE)
# paired <- paired[lrma != comparator]
# paired[, improvement := mse_other - mse_lrma]
# paired[, relative_improvement := fifelse(is.finite(mse_other) & mse_other > 0,
#                                          improvement / mse_other, NA_real_)]
# paired_summary <- paired[, c(summarize_distribution(improvement),
#                              .(mean_relative_improvement = if (any(is.finite(relative_improvement)))
#                                mean(relative_improvement[is.finite(relative_improvement)]) else NA_real_,
#                                pct_lrma_better = if (any(is.finite(improvement)))
#                                  100 * mean(improvement[is.finite(improvement)] > 0) else NA_real_)),
#                          by = .(lrma, comparator)]
# write_csv(paired_summary, "03_paired_mse_improvements.csv")
# # Strict winner: ties do not count as unique wins; denominator requires all 7 MSEs.
# wins <- long[is.finite(test_mse), .(algorithm, test_mse), by = rownum]
# wins <- wins[, if (.N == length(algorithms)) .(winner = as.character(algorithm[which.min(test_mse)]),
#                                                n_tied = sum(test_mse == min(test_mse))) else NULL, by = rownum]
# win_summary <- data.table(algorithm = algorithms)
# win_summary[, `:=`(
#   n_wins = vapply(algorithms, function(a) sum(wins$winner == a & wins$n_tied == 1L), integer(1)),
#   n_complete_replications = nrow(wins)
# )]
# win_summary[, proportion_lowest := if (nrow(wins)) n_wins / nrow(wins) else NA_real_]
#
# library(rpart)
# library(rpart.plot)
# library(svglite)
#
# whichbest <- data.table(dat[, .SD, .SDcols = conditions], wins[, .SD, .SDcols = "winner"])
# set.seed(631)
# fit <- rpart(as.formula(paste0("winner ~", paste0(conditions, collapse = "+"))), data = whichbest, minbucket = round(.01*nrow(whichbest)))
#
# svglite(file.path(outdir, "plot_tree_whichbest.svg"), width = 6, height = 4)
# rpart.plot(fit)
# dev.off()
# write_csv(win_summary, "03_lowest_mse_proportions.csv")

# 4. Selection metrics: x1 is true positive; x2 is true negative.
long[, `:=`(Sensitivity = selected1, Specificity = 1 - selected2)]
long[, `:=`(tp = selected1, fp = selected2, fn = 1 - selected1)]
#long[, precision := fifelse(tp + fp > 0, tp / (tp + fp), NA_real_)]
long[, F1 := fifelse(2 * tp + fp + fn > 0, 2 * tp / (2 * tp + fp + fn), NA_real_)]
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
    space = "free_x"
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
long[, `:=`(bias_beta1 = beta1 - true_beta, bias_tau2 = tau2 - true_tau2)]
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
