# Estimate both arm means in each country, then average them in proportion to
# country sample size. This six-country comparison uses no transport weights.
fit_ss <- function(bundle, outcome) {
  field <- bundle$outcome
  family <- if (outcome == "consumption") "gaussian" else "binomial"
  countries <- as.character(1:6)
  sites <- c("t", paste0("s", 1:5))

  fits <- lapply(countries, function(country) {
    rows <- bundle$rows[[country]]
    x <- bundle$completed[[country]]
    folds <- bundle$partitions[[country]]
    n <- nrow(rows)
    data <- list(W_outcome = x, Z_site = x, A = as.numeric(rows$treatment),
                 Y = as.numeric(rows[[field]]), n = n)

    # Match each actual training set to its prepared, training-only transform.
    attr(data, "training_preprocessor") <- function(training_rows) {
      k <- which(vapply(folds, function(fold)
        identical(as.integer(training_rows), setdiff(seq_len(n), fold$original_idx)),
        logical(1)))
      stopifnot(length(k) == 1L)
      x <- bundle$views[[k]]$X[[country]]
      list(W_outcome = x, Z_site = x)
    }

    # Reset the country seed for each arm to preserve the original folds and CV stream.
    lapply(0:1, function(arm) {
      set.seed(20261019L + as.integer(country))
      fit <- RoCE::estimate_target_only_crossfit(
        data, n_folds = 10L, family = family, A_val = arm,
        nuisance_lambda_rule = "min")
      stopifnot(length(fit$varphi_ot) == n, all(is.finite(fit$varphi_ot)))
      fit
    })
  })
  names(fits) <- sites
  sizes <- setNames(vapply(bundle$rows[countries], nrow, integer(1)), sites)
  weights <- sizes / sum(sizes)
  q <- vapply(c(2L, 1L), function(arm)
    sum(vapply(sites, function(site) weights[site] * fits[[site]][[arm]]$estimate,
               numeric(1))), numeric(1))
  names(q) <- c("mu1", "mu0")
  scores <- lapply(sites, function(site) {
    z <- weights[site] * cbind(fits[[site]][[2]]$varphi_ot,
                              fits[[site]][[1]]$varphi_ot)
    sweep(z, 2, colMeans(z), "-")
  })

  # Use the same random sign for both contributions of a given household.
  # The covariance across 5,000 multiplier draws then includes the cross-arm
  # term needed for the SS contrast and for pooling across imputations.
  set.seed(20261020L + bundle$mi * 100000L)
  draws <- t(replicate(5000L, Reduce("+", lapply(scores, function(z)
    colMeans(z * sample(c(-1, 1), nrow(z), replace = TRUE))))))
  list(q = q, U = stats::cov(draws), weights = weights)
}
