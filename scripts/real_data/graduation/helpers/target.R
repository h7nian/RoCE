# One bundle contains all six countries for one outcome and imputation.
# Map the chosen country to t and the remaining countries, in ID order, to s1:s5.
# A given source name can therefore denote different countries across targets.
source("adapters/shared_covariates.R", local = TRUE)

# Build the target and five source datasets. Use the full target covariate set
# locally and its intersection with each source for that pair.
target_inputs <- function(bundle, target) {
  target <- as.character(target)
  sites <- names(bundle$features)
  mapping <- c(target, setdiff(sites, target))
  names(mapping) <- c("t", paste0("s", seq_len(length(sites) - 1L)))
  shared <- lapply(mapping[-1], function(s) {
    intersect(bundle$features[[target]], bundle$features[[s]])
  })

  # Pair one country's standardized covariates with treatment and outcome rows.
  site_data <- function(site, fold) {
    rows <- bundle$rows[[site]]
    x <- bundle$views[[fold]]$X[[site]]
    stopifnot(identical(rownames(x), as.character(rows$id)),
              identical(colnames(x), bundle$features[[site]]))
    list(W_outcome = x, Z_site = x, A = as.numeric(rows$treatment),
         Y = as.numeric(rows[[bundle$outcome]]), n = nrow(rows), row_id = rows$id)
  }

  # Each outer fold has its own training-set centering and scaling.
  folds <- lapply(mapping, function(site) {
    indices <- bundle$partitions[[site]]
    ids <- unlist(lapply(indices, `[[`, "original_idx"), use.names = FALSE)
    stopifnot(identical(sort(ids), seq_len(nrow(bundle$rows[[site]]))))
    views <- lapply(seq_along(indices), function(k) {
      attr(indices, ".data_ref") <- site_data(site, k)
      indices
    })
    attr(indices, ".data_ref") <- attr(views[[1]], ".data_ref")
    attr(indices, ".outer_preprocessed_views") <- views
    indices
  })
  data <- lapply(folds, attr, which = ".data_ref")
  for (arm in 0:1) RoCE:::validate_crossfit_sample_sizes(data, 10L, A_val = arm)
  list(data = data, shared = shared, sites = mapping,
       folds = list(target_folds = folds$t, source_folds = folds[-1]))
}

# Fit both arms for one target using ten-fold cross-fitting. Return the scores
# needed to estimate borrowing weights and treatment effects in Step 3.
fit_target <- function(bundle, outcome, target) {
  inputs <- target_inputs(bundle, target)
  family <- if (outcome == "consumption") "gaussian" else "binomial"
  seed <- if (bundle$mi == 0) 20261020L else 20261019L + bundle$mi * 10000L
  set.seed(seed)

  # The two arms use the same outer partitions and covariate transformations.
  # Fit them separately, then choose their borrowing coefficients jointly.
  folds <- shared_folds(inputs)
  solver <- RoCE:::.set_nuisance_solver("proximal_newton")
  on.exit(RoCE:::.restore_nuisance_solver(solver))
  certificate <- RoCE:::.set_nuisance_cv_certificate(TRUE)
  on.exit(RoCE:::.restore_nuisance_cv_certificate(certificate), add = TRUE)
  cache <- RoCE:::.new_nuisance_cache(TRUE)
  treated <- fit_arm(folds, inputs$shared, 1L, family, cache)
  control <- fit_arm(folds, inputs$shared, 0L, family, cache)

  # Keep both arms' scores for joint weight estimation in Step 3.
  sizes <- vapply(inputs$data, function(site) site$n, numeric(1))
  list(arm_results = list(mu1 = treated, mu0 = control), n_folds = treated$n_folds,
       intermediates = list(sample_sizes = list(n_t = unname(sizes[1]), n_source = sizes[-1])),
       source_features = inputs$shared, family = family)
}
