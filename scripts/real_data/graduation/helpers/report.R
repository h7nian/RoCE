# Match fold summaries to analyses by name, regardless of their order on disk.
read_moments <- function(input, jobs) {
  moments <- readRDS(file.path(input, "fold_moments.rds"))
  ids <- job_names(jobs)
  stopifnot(!anyDuplicated(names(moments)), setequal(names(moments), ids))
  moments[ids]
}

# Save arm means, their covariance and fold-specific source weights before pooling.
save_arm_estimates <- function(arms, sources, output) {
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  write.csv(arms, file.path(output, "arms.csv"), row.names = FALSE)
  write.csv(sources, file.path(output, "source_weights.csv"), row.names = FALSE)
}
