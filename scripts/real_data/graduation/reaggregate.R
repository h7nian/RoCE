# Reproduce the figures and tables without the survey data or model fitting.
# Step 3 recomputes the borrowing weights and treatment effects from input/.
graduation <- local({
  use_supplied_summaries <- TRUE
  source("03_results.R", local = TRUE)
  graduation
})
