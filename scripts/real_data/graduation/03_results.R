# Step 3. Estimate treatment effects and create the paper's tables and figures.
source("helpers/summaries.R", local = TRUE)
source("helpers/aggregation.R", local = TRUE)
source("helpers/report.R", local = TRUE)

# Read the summaries from Step 2 or, for reaggregate.R, the supplied summaries.
if (isTRUE(get0("use_supplied_summaries", inherits = FALSE))) {
  input <- "input"
  output <- file.path("..", "..", "..", "output", "graduation")
} else {
  if (!exists("work", inherits = FALSE)) work <- path.expand("~/graduation-analysis")
  input <- file.path(work, "summaries")
  output <- file.path(work, "output")
}

# For each target, estimate borrowing weights on the training folds and apply them
# to held-out observations. SS uses the sample-size weights from Step 2.
jobs <- analysis_jobs()
moments <- read_moments(input, jobs)
fits <- lapply(seq_len(nrow(jobs)), function(i) {
  if (jobs$target[i] == 0) return(moments[[i]])
  aggregate_target(moments[[i]], weight_rule = normalized_weights)
})
estimates <- collect_results(jobs, fits, countries)
arms <- estimates$arms
sources <- estimates$source_weights
save_arm_estimates(arms, sources, output)

# Estimate treatment minus control with 95% confidence intervals. Keep CC separate
# and combine the five MI estimates using Rubin's rules.
display_order <- c("Ethiopia", "India", "Pakistan", "Ghana", "Honduras", "Peru")
source("helpers/effects.R", local = TRUE)

# Tables S3-S4: covariate overlap and missingness. Figures 5-6 and S7-S8:
# treatment effects and borrowing weights for CC and MI, respectively.
source("helpers/tables.R", local = TRUE)
source("helpers/figures.R", local = TRUE)
render_figures(effects, weights, output)

graduation <- list(effects = effects, weights = weights, precision = precision,
                   overlap = overlap_counts, missingness = availability,
                   arms = estimates$arms, source_weights = estimates$source_weights)
message("Results saved in ", normalizePath(output))
if (interactive()) print(graduation$effects)
