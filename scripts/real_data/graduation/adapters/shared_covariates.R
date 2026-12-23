# Subset both model matrices and their scaling information to the shared columns.
.feature_view <- function(data, features) {
  if (is.null(features) || identical(colnames(data$W_outcome), features)) return(data)
  transforms <- attr(data$W_outcome,'feature_transform',exact=TRUE)
  data$W_outcome <- data$W_outcome[, features, drop=FALSE]
  data$Z_site <- data$Z_site[, features, drop=FALSE]
  if (!is.null(transforms)) {
    attr(data$W_outcome,'feature_transform') <- transforms[features]
    attr(data$Z_site,'feature_transform') <- transforms[features]
  }
  data
}

# Check that both countries use the same scaling for each shared covariate.
.validate_pair_transforms <- function(target, source, features, label) {
  tt <- attr(target$W_outcome,'feature_transform',exact=TRUE)
  st <- attr(source$W_outcome,'feature_transform',exact=TRUE)
  if (is.null(tt) && is.null(st)) return(invisible(TRUE))

  # Match each shared covariate to a named transformation.
  valid <- function(x) is.character(x) && !is.null(names(x)) &&
    !anyDuplicated(names(x)) && all(features %in% names(x)) &&
    !anyNA(x[features]) && all(nzchar(x[features]))
  if (!valid(tt) || !valid(st) || !identical(tt[features],st[features]))
    stop(label, ': mismatched or missing declared transform for shared features.',call.=FALSE)
  invisible(TRUE)
}

# Restrict the reference data and all fold-specific views to the same columns.
.feature_fold_view <- function(folds, features) {
  attr(folds, '.data_ref') <- .feature_view(attr(folds, '.data_ref'), features)
  outer <- attr(folds, '.outer_preprocessed_views', exact=TRUE)
  if (!is.null(outer)) attr(folds, '.outer_preprocessed_views') <-
    lapply(outer, .feature_fold_view, features=features)
  folds
}

# Keep the full target design and restrict each source to its shared covariates.
shared_folds <- function(inputs) {
  folds <- inputs$folds
  for (site in names(folds$source_folds)) {
    features <- inputs$shared[[site]]
    source <- folds$source_folds[[site]]
    if (length(features) < 2L) stop(site, ": glmnet needs two shared covariates.")
    for (k in seq_along(folds$target_folds)) {
      target_view <- RoCE:::.outer_fold_views(folds$target_folds, k)
      source_view <- RoCE:::.outer_fold_views(source, k)
      .validate_pair_transforms(attr(target_view, ".data_ref"), attr(source_view, ".data_ref"),
                                features, site)
    }
    folds$source_folds[[site]] <- .feature_fold_view(source, features)
  }
  folds
}

# Fit one arm for the target (radius 5) or a source (radius 3).
fit_country <- function(target, source, site, train, arm, family, cache) {
  anchor <- site == "t"
  radius <- if (anchor) 5 else 3
  if (anchor && family == "binomial") {
    return(RoCE:::.fit_target_calibration(target, train, arm, family, radius, 100L,
      fit_cache = cache, layout = "compact", tol = 1e-10,
      calibration_control = list(recipe = "score_derivative", target_radius = radius,
                                 target_propensity_initialization = "logistic")))
  }
  messages <- RoCE:::.prepare_source_calibration_messages(target, source, site, train,
    "one_round", arm, family, radius, 100L, "min", cache, "score_derivative")
  if (family == "gaussian") {
    return(gaussian_calibration(source, site, train, arm, radius, messages, cache))
  }
  RoCE:::.fit_source_calibration(source, site, train,
    function(s, k) messages[[paste0("k2_", k)]], arm, 1L, 1L, radius, 100L,
    RoCE:::MAX_ITER_DEFAULT, "min", fit_cache = cache, layout = "compact",
    tol = 1e-10, calibration_recipe = "score_derivative")
}

# Leave out fold k when fitting. Use scores on the training folds to choose
# weights and scores on fold k to estimate the effect.
score_fold <- function(k, folds, features, arm, family, cache) {
  target <- RoCE:::.outer_fold_views(folds$target_folds, k)
  source <- lapply(folds$source_folds, RoCE:::.outer_fold_views, k = k)
  train <- setdiff(seq_along(target), k)
  sites <- names(source)
  spec <- RoCE::resolve_glm_family(family)
  anchor <- fit_country(target, target, "t", train, arm, family, cache)
  models <- lapply(sites, function(s) {
    pair <- .feature_fold_view(target, features[[s]])
    fit_country(pair, source[[s]], s, train, arm, family, cache)
  })
  for (fit in c(list(anchor), models)) {
    stopifnot(identical(as.integer(fit$calibration_folds), train),
              isTRUE(attr(fit$outcome, "converged")), isTRUE(attr(fit$weight, "converged")))
  }

  # Evaluate the fitted models on training fold j or on the held-out fold k.
  evaluate <- function(j) {
    t <- RoCE:::materialize_fold(target, j)
    d <- lapply(source, RoCE:::materialize_fold, k = j)
    a <- RoCE:::.evaluate_target_calibration(anchor, t, arm, family, 5)
    pairs <- lapply(seq_along(sites), function(i) {
      RoCE:::.compute_inner_source_arm_info(d[[i]], .feature_view(t, features[[i]]),
        models[[i]]$weight, models[[i]]$outcome, 3, spec$family_int, spec$link_int, arm)
    })

    # Extract the same quantity from each target-source pair.
    values <- function(field) vapply(pairs, `[[`, numeric(1), field)
    z <- lapply(pairs, `[[`, "zeta")
    ids <- lapply(d, `[[`, "original_idx")
    # Every pair predicts on the same target households. Keep the cross-source
    # covariances and the covariance with the target-only score for that reason.
    common <- list(target_idx = t$original_idx, V_ot = a$V_ot, V_t = values("V_t"),
      V_s = values("V_s"), C_ot = vapply(z, function(x)
        RoCE:::calculate_covariance_term_cpp(a$varphi_ot, x), numeric(1)),
      C_cross = RoCE:::.compute_cross_covariance_matrix(z, length(z)),
      mu_pred_ts = values("mu_pred"), delta_ts = values("delta"), varphi_ot = a$varphi_ot,
      zeta_components = z, xi_components = lapply(pairs, `[[`, "xi"))
    if (j == k) return(c(common, list(source_idx = unname(ids), fold_target_estimate = a$estimate,
      fold_source_estimates = values("estimate"),
      source_variance_clip_diagnostics = lapply(pairs, `[[`, "clip_diagnostics"))))
    c(common, list(outer_fold = k, inner_fold = j, source_idx = ids,
      avg_target_est = a$estimate, avg_source_est = values("estimate"),
      n_t = t$n, n_s = unname(lengths(ids))))
  }
  inner <- setNames(lapply(train, evaluate), paste0("k2_", train))
  training <- RoCE:::.average_aggregation_components(inner)
  training$components <- inner
  held <- evaluate(k)
  clips <- setNames(lapply(held$source_variance_clip_diagnostics,
    function(x) list(correction_clip_diagnostics = x)), sites)
  list(held = held, training = training, source_results = clips)
}

# Combine predictions and residuals for one arm and keep the fold scores.
fit_arm <- function(folds, features, arm, family, cache) {
  parts <- lapply(seq_along(folds$target_folds), score_fold, folds, features, arm, family, cache)
  held <- lapply(parts, `[[`, "held")
  training <- lapply(parts, `[[`, "training")

  # Collect one held-out score component across folds.
  mat <- function(field) do.call(rbind, lapply(held, `[[`, field))
  source <- RoCE:::.pool_fold_pairwise_estimates(mat("mu_pred_ts"), mat("delta_ts"),
    lengths(lapply(held, `[[`, "target_idx")), do.call(rbind, lapply(held, function(x) lengths(x$source_idx))))
  list(n_folds = length(parts), crossfit_levels = 2L, source_estimates = setNames(source, names(features)),
       clip_diagnostics = RoCE:::.summarize_correction_clipping(parts, names(features)),
       intermediates = list(fold_info = held, inner_fold_info = training))
}
