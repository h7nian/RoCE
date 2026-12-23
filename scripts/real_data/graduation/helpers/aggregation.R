# Choose treatment and control weights jointly on each training sample.
# Minimize the following criterion, where j indexes source-arm pairs:
#   V_tau(eta) / V_tau(0) + sum_j (|Z_j| / c_n - 1)_+ |eta_j|.
# V_tau(0) is the target-only variance.
normalized_weights <- function(m) {
  n <- m$N_all
  c_n <- sqrt(log(n))
  V0 <- m$constant
  stopifnot(n > 1, is.finite(V0), V0 > 0)

  # RoCE minimizes n * V_tau plus the penalty. Dividing the variance terms
  # by n * V0 therefore gives the ratio above. Divide each discrepancy by
  # its matching scale so the Wald statistics and cutoff do not change.
  scale <- n * V0
  normalized <- list(N_all = n, constant = 1 / n, Q = m$Q / scale,
                     l = m$l / scale, discrepancy = m$discrepancy / sqrt(scale))
  stopifnot(all(diag(m$Q) >= RoCE:::VARIANCE_MIN),
            all(diag(normalized$Q) >= RoCE:::VARIANCE_MIN))

  # Express the stopping tolerance in the same units as the rescaled gradient.
  size <- max(abs(2 * m$Q), abs(2 * m$l))
  tol <- 1e-10 * max(1, size) / max(scale, size)
  RoCE:::.solve_joint_weights(normalized, lambda = 1 / c_n,
                              screening_rule = "soft_penalty", tol = tol)$weights
}

# Summarize each fold for Step 3. Training scores determine the weights;
# held-out scores determine the arm means and their covariance.
fold_moments <- function(fit) {
  sizes <- fit$intermediates$sample_sizes
  arms <- fit$arm_results[c("mu1", "mu0")]
  lapply(seq_len(fit$n_folds), function(k) {
    training <- lapply(arms, function(a) a$intermediates$inner_fold_info[[k]])
    scores <- RoCE:::.joint_inner_records(training$mu1, training$mu0)
    m <- RoCE:::.joint_inner_moments(scores)
    held <- lapply(arms, function(a) a$intermediates$fold_info[[k]])
    ids <- lapply(held, function(x) c(list(x$target_idx), unname(x$source_idx)))
    stopifnot(identical(ids$mu1, ids$mu0))
    check_training_rows(scores$ids, ids$mu1, sizes)

    # The first target column is the local score. The remaining columns are
    # predictions on those same households, one from each source model.
    target <- lapply(held, function(x) {
      predictions <- sweep(do.call(cbind, x$zeta_components), 2, x$mu_pred_ts, "+")
      cbind(x$varphi_ot + x$fold_target_estimate, predictions)
    })
    source <- lapply(seq_along(sizes$n_source), function(j) {
      residuals <- lapply(held, function(x) x$xi_components[[j]] + x$delta_ts[j])
      score_moments(do.call(cbind, residuals))
    })
    list(training = m[c("N_all", "constant", "l", "Q", "discrepancy")],
         target = score_moments(do.call(cbind, target)), source = source)
  })
}

# Return the sample size, column means and centered cross-products of the scores.
score_moments <- function(x) {
  mu <- colMeans(x)
  list(n = nrow(x), mean = unname(mu), cross = unname(crossprod(sweep(x, 2, mu, "-"))))
}

# Compute target-only and RoCE arm means and covariances for one target.
# Apply each fold's training weights to its held-out scores.
aggregate_target <- function(folds, weight_rule = normalized_weights) {
  K <- length(folds[[1]]$source)
  # The cutoff uses only training households across the six countries.
  held <- vapply(folds, function(f) f$target$n + sum(vapply(f$source, `[[`, numeric(1), "n")), numeric(1))
  training <- vapply(folds, function(f) f$training$N_all, numeric(1))
  stopifnot(length(folds) == 10L, all(training == sum(held) - held))
  weights <- t(vapply(folds, function(f) weight_rule(f$training), numeric(2 * K)))
  labels <- paste0("s", seq_len(K))
  colnames(weights) <- c(paste0("mu1:", labels), paste0("mu0:", labels))

  # Combine the target score with the five source predictions for fold k.
  target <- function(k, eta) {
    b <- rbind(1 - colSums(eta), eta)
    zeros <- numeric(K + 1L)
    project_scores(folds[[k]]$target, rbind(cbind(b[, 1], zeros), cbind(zeros, b[, 2])))
  }
  index <- seq_along(folds)
  eta <- lapply(index, function(k) matrix(weights[k, ], K, 2L))
  local <- pool_site(lapply(index, function(k) target(k, matrix(0, K, 2L))))
  contributions <- lapply(seq_len(K), function(j) {
    pool_site(lapply(index, function(k) {
      project_scores(folds[[k]]$source[[j]], diag(eta[[k]][j, ]))
    }))
  })
  anchor <- pool_site(lapply(index, function(k) target(k, eta[[k]])))
  sites <- c(list(anchor), contributions)
  total <- list(q = Reduce(`+`, lapply(sites, `[[`, "q")),
                U = Reduce(`+`, lapply(sites, `[[`, "U")))
  list(target = local, RoCE = total, weights = weights)
}

# Apply the same linear combination to the score means and cross-products.
project_scores <- function(x, B) {
  list(n = x$n, mean = drop(crossprod(B, x$mean)), cross = crossprod(B, x$cross %*% B))
}

# Combine held-out folds within one country, centering scores at its overall mean.
pool_site <- function(folds) {
  n <- sum(vapply(folds, `[[`, numeric(1), "n"))
  q <- Reduce(`+`, lapply(folds, function(f) f$n * f$mean)) / n
  centered <- lapply(folds, function(f) f$cross + f$n * tcrossprod(f$mean - q))
  list(q = setNames(q, c("mu1", "mu0")), U = Reduce(`+`, centered) / n^2)
}

# Verify that training and held-out rows partition each country's sample.
check_training_rows <- function(training, held_out, sizes) {
  n <- c(sizes$n_t, sizes$n_source)
  for (s in seq_along(training)) {
    rows <- c(unlist(training[[s]], use.names = FALSE), held_out[[s]])
    stopifnot(!anyDuplicated(rows), setequal(rows, seq_len(n[s])))
  }
}
