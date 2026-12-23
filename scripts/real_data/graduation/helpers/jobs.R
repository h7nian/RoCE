# Load RoCE and the fitting functions for both outcomes.
load_models <- function(envir = parent.frame()) {
  if (!requireNamespace("RoCE", quietly = TRUE)) stop("Install RoCE from the repository root.")
  source("adapters/gaussian.R", local = envir)
  envir$load_gaussian()
  source("helpers/target.R", local = envir)
  source("helpers/aggregation.R", local = envir)
  source("helpers/sample_size.R", local = envir)
  invisible(NULL)
}

# Read one prepared dataset and fit the requested target or SS comparison.
run_one <- function(i, jobs, analyze) {
  job <- jobs[i, ]
  message("Fitting ", job_names(job))
  bundle <- readRDS(job$file)
  fields <- c(consumption = "ctotal_pcmonth_end", food_security = "fs_adultskip_end")
  if (bundle$mi != job$imputation || bundle$outcome != fields[[job$outcome]])
    stop("The dataset does not match the outcome and imputation: ", job$file)
  analyze(job, bundle)
}

# Run the analyses sequentially or in parallel and return summaries in job order.
run_jobs <- function(jobs, analyze, work, workers = 1L) {
  if (!workers %in% 1:6) stop("Set ROCE_CORES to an integer from 1 to 6.")
  files <- c("CC.rds", sprintf("mi%02d.rds", 1:5))
  jobs$file <- file.path(work, jobs$outcome, "data-prep", files[jobs$imputation + 1L])
  if (!all(file.exists(jobs$file))) stop("Run 01_prepare.R first.")

  if (workers == 1L) {
    results <- lapply(seq_len(nrow(jobs)), run_one, jobs, analyze)
  } else {
    pool <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(pool))
    parallel::clusterCall(pool, start_worker, getwd(), .libPaths())
    results <- parallel::parLapplyLB(pool, seq_len(nrow(jobs)), run_one, jobs, analyze,
                                     chunk.size = 1L)
  }
  setNames(results, job_names(jobs))
}

# Load the same scripts and R libraries on each parallel worker.
start_worker <- function(path, libs) {
  setwd(path)
  .libPaths(libs, include.site = FALSE)
  source("helpers/jobs.R")
  source("helpers/summaries.R")
  load_models(globalenv())
}
