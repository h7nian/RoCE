# Step 1. Prepare the consumption and food security datasets.
# Save ScienceDataRelease.zip in Downloads, then run this script once.
source("helpers/prepare.R", local = TRUE)
source("helpers/survey.R", local = TRUE)
source("helpers/screening.R", local = TRUE)
source("helpers/imputation.R", local = TRUE)
preparation_packages()

# Read the household and adult surveys. Keep all derived data outside the repository.
if (!exists("raw", inherits = FALSE)) raw <- graduation_data()
if (!exists("work", inherits = FALSE)) work <- "~/graduation-analysis"
work <- new_work_folder(raw, work)
dictionary <- read.csv("helpers/baseline_dictionary.csv")
households <- read_release(raw, dictionary$variable)

# Select baseline covariates separately for each country.
covariates <- select_covariates(households, dictionary)

# Use the same covariates for both outcomes. Each cohort requires its own observed outcome.
prepare_outcomes(households, covariates, work)

# Create complete cases (CC) and five imputations (MI) of missing baseline covariates.
# Each outcome gets CC.rds and mi01.rds to mi05.rds with ten cross-fitting folds.
prepare_datasets(work)

# Consumption: CC and MI sample sizes by country and treatment group.
consumption <- read.csv(file.path(work, "consumption", "data-prep", "cohort_counts.csv"))

# Food security: observed outcomes, complete cases and missing covariates by country.
food_security <- read.csv(file.path(work, "food_security", "data-prep", "cohort_counts.csv"))
message("Data saved in ", work, ". Next: 02_analysis.R")
