# Step 2. Fit the models for consumption and food security.
source("helpers/jobs.R", local = TRUE)
source("helpers/summaries.R", local = TRUE)

if (!exists("work", inherits = FALSE)) work <- path.expand("~/graduation-analysis")
load_models()

# Fit Gaussian models for consumption and binomial models for food security.
# Imputation 0 means complete cases; 1-5 are the MI datasets.
# Targets 1-6 follow the order in countries. Target 0 is the six-country comparison.
jobs <- analysis_jobs()

# Return either the SS arm estimates or the scores for a single target country.
analyze <- function(job, bundle) {
  # SS weights each country by its share of the sample.
  if (job$target == 0) return(fit_ss(bundle, job$outcome)[c("q", "U")])

  # Fit both arms with ten folds. Target-only uses all target covariates.
  # Each source model uses the covariates shared with the target.
  fit <- fit_target(bundle, job$outcome, job$target)
  fold_moments(fit)
}

# Run all 84 analyses. Step 3 uses the training and held-out summaries to estimate
# borrowing weights and treatment effects without fitting these models again.
workers <- as.integer(Sys.getenv("ROCE_CORES", "1"))
moments <- run_jobs(jobs, analyze, work, workers)
save_moments(moments, work)
message("Fold summaries saved in ", file.path(work, "summaries"), ". Next: 03_results.R")
