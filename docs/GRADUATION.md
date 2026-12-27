# Reproduce the Graduation Program analysis

[Install RoCE](../README.md#install) from this repository (tested with 0.1.1). In a fresh RStudio session, set the working directory to [`scripts/real_data/graduation/`](../scripts/real_data/graduation/).

Choose **one** route: fit from the surveys or [use the supplied summaries](#reproduce-the-figures-and-tables-without-refitting).

## Run from the raw survey data

Save [ScienceDataRelease.zip](https://doi.org/10.7910/DVN/NHIXNT/8OZXAV) from [Harvard Dataverse v3.1](https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.7910/DVN/NHIXNT&version=3.1) in `Downloads`. Leave it zipped. Install `haven`, `jsonlite` and `mice` in addition to RoCE's dependencies. The original analysis used `mice` 3.19.0; other versions may change the imputations. [Package versions](../scripts/real_data/graduation/renv.lock) are provided for reference.

Step 1 creates `~/graduation-analysis/`. If it already exists, it must be empty. Click **Source** in each script in order, or run:

```r
# 1. Select covariates and prepare complete cases (CC) and five imputed datasets (MI).
source("01_prepare.R")

# 2. Fit models for consumption and food security, taking each country as the target.
source("02_analysis.R")

# 3. Estimate borrowing weights and treatment effects, then make the figures and tables.
source("03_results.R")
```

Step 1 [selects covariates by country](../scripts/real_data/graduation/helpers/screening.R) among households with observed consumption. Both outcomes use the same lists. Only baseline covariates are imputed.

Step 2 requires the full repository and a C++ compiler. Fitting can take several hours. Step 3 saves results in `~/graduation-analysis/output/`.

## Reproduce the figures and tables without refitting

Run only this script. You do not need the survey files or `mice`.

```r
source("reaggregate.R")
```

Step 3 recomputes weights, effects and 95% confidence intervals from the [fold summaries](../scripts/real_data/graduation/input/fold_moments.rds). Results go to `output/graduation/` under the repository root.

## Output files

After either route, use `View(graduation$effects)` or `View(graduation$weights)` in RStudio. CC denotes complete cases; MI combines five imputations. SS weights country means by sample size.

| Paper | Analysis | Output files |
| --- | --- | --- |
| Figure 5 | CC treatment effects and 95% intervals | `graduation-<outcome>.pdf`, `effects.csv` |
| Figure 6 | CC weights by target and arm | `coefficients-CC-<outcome>.pdf`, `weights.csv` |
| Table S3 | Covariate counts and pairwise overlap | `Table-S3.csv`, `Table-S3.tex` |
| Table S4 | Outcome availability and missing covariates | `Table-S4.csv`, `Table-S4.tex` |
| Figure S7 | MI treatment effects and 95% intervals | `graduation-MI-<outcome>.pdf`, `effects.csv` |
| Figure S8 | MI weights by target and arm | `coefficients-MI-<outcome>.pdf`, `weights.csv` |

The two `<outcome>` panels show effects on monthly consumption per person (`consumption`, 2014 PPP US dollars) and on the probability that no adult skipped a meal (`food-security`, percentage points).

In the weight panels, T and C denote treatment and control. The paper adds the color legend separately. From bottom to top, the segments represent Ethiopia, India, Pakistan, Ghana, Honduras and Peru. The target weight is one minus the sum of the five source weights.
