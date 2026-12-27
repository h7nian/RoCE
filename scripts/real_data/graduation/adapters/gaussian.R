# Compile the Gaussian solver against the RoCE headers in this repository.
load_gaussian <- function() {
  headers <- normalizePath(file.path("..", "..", "..", "src"), winslash = "/", mustWork = TRUE)
  old <- Sys.getenv("PKG_CPPFLAGS", unset = NA_character_)
  on.exit(if (is.na(old)) Sys.unsetenv("PKG_CPPFLAGS") else Sys.setenv(PKG_CPPFLAGS = old))
  Sys.setenv(PKG_CPPFLAGS = paste0('-I"', headers, '" ', Sys.getenv("PKG_CPPFLAGS")))
  Rcpp::sourceCpp("adapters/gaussian.cpp", env = environment(load_gaussian),
                  cacheDir = file.path(tempdir(), "graduation-gaussian"))
}

# Select the penalty by cross-validation and refit consumption in dollar units
# using the same penalty grid and fold count as RoCE.
fit_gaussian <- function(W_outcome, Y, A, A_val, gamma_s, Z_site, M_tau,
                         warm_start, tol, nlambda, max_iter) {
  k <- RoCE:::.nuisance_cv_fold_count(A, A_val, "fit_unified_outcome")
  top <- RoCE:::compute_lambda_max_outcome(W_outcome, Y, A, gamma_s, A_val = A_val,
    family_int = 0L, link_int = 0L, Z_site = Z_site, calibrated = TRUE, M_tau = M_tau,
    use_weight_derivative = TRUE)
  ratio <- if (nrow(W_outcome) > ncol(W_outcome)) RoCE:::LAMBDA_MIN_RATIO_LOW_DIM else
    RoCE:::LAMBDA_MIN_RATIO_HIGH_DIM
  grid <- RoCE:::build_lambda_grid(top, ratio, nlambda)
  fit <- graduation_gaussian(W_outcome, Y, A, A_val, Z_site, gamma_s, M_tau,
                             grid, k, warm_start, tol, max_iter)
  lambda <- RoCE:::.select_nuisance_cv_lambda(fit$cv, "min", "fit_unified_outcome")
  RoCE:::.attach_nuisance_fit_attrs(RoCE:::.attach_nuisance_lambda_attrs(fit$alpha, lambda), fit)
}

# Calibrate the consumption and weight models using the initial fit of the
# other model, rather than its final coefficients.
gaussian_calibration <- function(folds, site, train, arm, radius, messages, cache) {
  target <- site == "t"
  blocks <- lapply(train, function(k) RoCE:::materialize_fold(folds, k))
  stopifnot(all(vapply(blocks, function(b) is.null(b$cv_group_id), logical(1))))
  alpha <- lapply(messages, `[[`, "alpha_init")
  gamma <- lapply(seq_along(train), function(i) {
    outside <- train[-i]
    d <- RoCE:::combine_folds(folds, outside)
    if (target) {
      RoCE:::.fit_nuisance_training_subset(".fit_initial_target_propensity", list(
        Z_site = d$Z_site, A = d$A, A_val = arm, nlambda = 100L, lambda_rule = "min",
        cv_group_id = NULL, initialization = "logistic", M_tau = radius, tol = 1e-10),
        site, outside, cache)
    } else {
      RoCE:::.fit_nuisance_training_subset("fit_initial_density_ratio", list(
        Z_site = d$Z_site, A = d$A, mean_phi = messages[[i]]$mean_phi, lambda = NULL,
        A_val = arm, M_tau = radius, nlambda = 100L, max_iter = RoCE:::MAX_ITER_DEFAULT,
        tol = 1e-10, lambda_rule = "min", cv_group_id = NULL), site, outside, cache)
    }
  })

  # Combine a field across the training folds.
  stack <- function(field) RoCE:::.stack_fold_field(blocks, field, "gaussian_calibration")
  X <- stack("W_outcome")
  A <- stack("A")
  moment <- if (target) {
    terms <- Map(function(b, pilot) {
      keep <- b$A != arm
      stopifnot(any(keep))
      sum(keep) * RoCE:::.mean_glm_gradient_site_basis(b$W_outcome[keep,,drop = FALSE],
        b$Z_site[keep,,drop = FALSE], pilot, 0L, 0L, Inf)
    }, blocks, alpha)
    Reduce(`+`, terms) / length(A)
  } else RoCE:::.average_numeric_list(lapply(messages, `[[`, "mean_grad_psi_init"))

  # Compute the calibration terms for the training design.
  plugin <- function(x) RoCE:::.calibration_plugin(lapply(blocks, `[[`, "W_outcome"), x, "compact")
  or <- plugin(alpha)
  ps <- plugin(gamma)
  weight <- RoCE:::.fit_nuisance_training_subset("fit_unified_density_ratio", list(
    Z_site = X, A = A, mean_grad_psi = moment, alpha_init = or$coefficients,
    W_outcome = or$design, lambda = NULL, calibrated = TRUE, M_tau = radius, A_val = arm,
    truncate_initial_outcome = FALSE, family_int = 0L, link_int = 0L,
    warm_start = as.numeric(RoCE:::.average_numeric_list(gamma)), nlambda = 100L,
    max_iter = RoCE:::MAX_ITER_DEFAULT, tol = 1e-10, lambda_rule = "min", cv_group_id = NULL),
    site, train, cache)
  key <- RoCE:::.nuisance_training_key("fit_unified_outcome", site, train, arm)
  seed <- RoCE:::.nuisance_training_seed(key)
  outcome <- RoCE:::with_seed(seed, fit_gaussian(X, stack("Y"), A, arm,
    ps$coefficients, ps$design, radius, as.numeric(RoCE:::.average_numeric_list(alpha)),
    1e-10, 100L, RoCE:::MAX_ITER_DEFAULT))
  attr(outcome, "cv_seed") <- seed
  attr(outcome, "training_folds") <- train
  list(outcome = outcome, weight = weight, initial_outcome = alpha, calibration_folds = train)
}
