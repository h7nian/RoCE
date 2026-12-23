# Site numbers follow the survey coding. Match country names, not plotting order.
countries <- c("Ethiopia", "Ghana", "Honduras", "India", "Pakistan", "Peru")
outcomes <- c("consumption", "food_security")

# List the six target analyses and the sample-size comparison for each dataset.
# Target 0 denotes SS; imputation 0 denotes complete cases.
analysis_jobs <- function() {
  expand.grid(target = c(1:6, 0L), outcome = outcomes, imputation = 0:5,
              stringsAsFactors = FALSE)
}

# Label each analysis by outcome, dataset and target or SS.
job_names <- function(jobs) {
  sample <- ifelse(jobs$imputation == 0, "CC", sprintf("mi%02d", jobs$imputation))
  paste(jobs$outcome, sample, ifelse(jobs$target == 0, "SS", jobs$target), sep = "-")
}

# Store both arm means, their variances and their covariance in one row.
arm_row <- function(x, job, country, method) {
  data.frame(outcome = job$outcome, country, method, imputation = job$imputation,
             mu1 = x$q[[1]], mu0 = x$q[[2]], var_mu1 = x$U[1, 1],
             var_mu0 = x$U[2, 2], cov_mu1_mu0 = x$U[1, 2])
}

# Combine the arm estimates and label each source weight by country, fold and arm.
collect_results <- function(jobs, fits, countries) {
  arms <- weights <- vector("list", nrow(jobs))
  for (i in seq_len(nrow(jobs))) {
    job <- jobs[i, ]
    fit <- fits[[i]]
    if (job$target == 0) {
      arms[[i]] <- arm_row(fit, job, "All sites", "SS")
      next
    }
    target <- countries[job$target]
    arms[[i]] <- rbind(arm_row(fit$target, job, target, "Target-only"),
                       arm_row(fit$RoCE, job, target, "RoCE"))

    # Source indices follow the country order after removing the target.
    sources <- countries[-job$target]
    # Matrix rows are outer folds. Columns are the five treated coefficients
    # followed by the five control coefficients, in the same source order.
    w <- fit$weights
    weights[[i]] <- data.frame(
      outcome = job$outcome, imputation = job$imputation, target = target,
      fold = rep(seq_len(nrow(w)), ncol(w)),
      arm = rep(c("T", "C"), each = length(w) / 2),
      country = rep(sources, each = nrow(w), times = 2), weight = as.vector(w)
    )
  }

  list(arms = do.call(rbind, arms), source_weights = do.call(rbind, weights))
}

# Save fold summaries, cohort counts and selected covariates for Step 3.
save_moments <- function(moments, work) {
  x <- read.csv(file.path(work, "consumption", "data-prep", "cohort_counts.csv"))
  y <- read.csv(file.path(work, "food_security", "data-prep", "cohort_counts.csv"))
  stopifnot(identical(x$name, countries), identical(y$name, countries), all(x$own_X == y$p))
  cohorts <- data.frame(country = countries, released = y$released_n,
                        consumption_observed = x$MI_n, consumption_cc = x$CC_n,
                        food_security_observed = y$observed_y_n,
                        food_security_cc = y$complete_case_n, covariates = x$own_X)
  # Table S3 uses the covariates selected in Step 1.
  features <- jsonlite::read_json(file.path(work, "consumption/data-prep/features.json"),
                                  simplifyVector = TRUE)
  covariates <- do.call(rbind, lapply(seq_along(countries), function(i) {
    data.frame(country = countries[i], variable = features[[as.character(i)]])
  }))
  out <- file.path(work, "summaries")
  dir.create(out, showWarnings = FALSE)
  write.csv(cohorts, file.path(out, "cohorts.csv"), row.names = FALSE)
  write.csv(covariates, file.path(out, "covariates.csv"), row.names = FALSE)
  saveRDS(moments, file.path(out, "fold_moments.rds"), version = 2)
  invisible(out)
}
