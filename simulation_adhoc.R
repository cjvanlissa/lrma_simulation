library(metafor)
library(parallel)
library(foreach)
library(doSNOW)
library(data.table)

source("model_accuracy.R")
source("run_models.R")
source("sim_data.R")

outdir <- normalizePath("output", mustWork = TRUE)
newdir <- file.path(outdir, "selection_update")

dir.create(newdir, recursive = TRUE, showWarnings = FALSE)

# Load original simulation design and RNG streams
summarydata <- readRDS(
  file.path(outdir, "summarydata.RData")
)

seeds <- summarydata$seed
max_mods <- max(summarydata$moderators)

RNGkind("L'Ecuyer-CMRG")

# Identify completed replications
completed <- list.files(
  newdir,
  pattern = "^out_[0-9]+\\.rds$"
)

completed <- as.integer(
  sub("^out_([0-9]+)\\.rds$", "\\1", completed)
)

todo <- setdiff(summarydata$rownum, completed)

cat("Remaining replications:", length(todo), "\n")

# Run simulation
if (length(todo)) {

  cl <- makeCluster(30)

  clusterCall(cl, function(paths) {
    .libPaths(paths)
    NULL
  }, .libPaths())

  registerDoSNOW(cl)

  write(
    as.character(Sys.time()),
    file.path(newdir, "time.log"),
    append = TRUE
  )

  tryCatch({

    foreach(
      rownum = todo,
      .packages = "metafor",
      .errorhandling = "stop",
      .final = function(x) NULL
    ) %dopar% {

      tryCatch({

        # Reproduce original simulated dataset
        idx <- match(rownum, summarydata$rownum)

        assign(
          ".Random.seed",
          seeds[[idx]],
          envir = .GlobalEnv
        )

        data <- do.call(
          sim_data,
          as.list(summarydata[idx, c(
            "k_train", "vi", "r2",
            "moderators", "model"
          )])
        )

        # Run both additional algorithms
        result_bivariate <- run_bivariate_selection(
          data,
          max_mods = max_mods
        )

        result_stepwise <- run_stepwise(
          data,
          max_mods = max_mods
        )

        out <- c(
          rownum,
          result_bivariate,
          result_stepwise
        )

        saveRDS(
          out,
          file.path(newdir, paste0("out_", rownum, ".rds")),
          compress = FALSE
        )

        NULL

      }, error = function(e) {

        writeLines(
          conditionMessage(e),
          file.path(newdir, paste0("error_", rownum, ".txt"))
        )

        NULL
      })
    }

  }, finally = {
    stopCluster(cl)
  })

  write(
    as.character(Sys.time()),
    file.path(newdir, "time.log"),
    append = TRUE
  )
}

# Read new simulation results
f <- list.files(
  newdir,
  pattern = "^out_[0-9]+\\.rds$",
  full.names = TRUE
)

stopifnot(length(f) > 0L)

tab <- as.data.table(
  do.call(rbind, lapply(f, readRDS))
)

# Reproduce original naming convention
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

result_names <- c(
  "rownum",
  standard_names("bivariate_selection", max_mods),
  standard_names("stepwise", max_mods)
)

stopifnot(ncol(tab) == length(result_names))

setnames(tab, result_names)

stopifnot(!anyDuplicated(tab$rownum))

# Locate latest original simulation results
f <- list.files(
  outdir,
  pattern = "^sim_results_[0-9]{4}-[0-9]{2}-[0-9]{2}\\.RData$",
  full.names = TRUE
)

stopifnot(length(f) > 0L)

input_file <- tail(sort(f), 1L)

res <- as.data.table(readRDS(input_file))

# Remove previous versions of these algorithms, if present
old_cols <- grep(
  "_(bivariate_selection|stepwise)$",
  names(res),
  value = TRUE
)

if (length(old_cols)) {
  res[, (old_cols) := NULL]
}

# Merge by replication ID
merged <- merge(
  res,
  tab,
  by = "rownum",
  all.x = TRUE,
  sort = TRUE
)

# Save extended results without overwriting original
output_file <- file.path(
  outdir,
  paste0("sim_results_", Sys.Date(), "_extended.RData")
)

saveRDS(merged, output_file)

cat("Original results:", input_file, "\n")
cat("Updated results:", output_file, "\n")
cat("Completed replications:", nrow(tab), "\n")
cat("Missing replications:", nrow(summarydata) - nrow(tab), "\n")
