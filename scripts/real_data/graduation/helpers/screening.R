# Select one set of baseline covariates per country for both outcomes.
select_covariates <- function(households, dictionary) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  candidates <- dictionary$variable[!as.logical(dictionary$explicitly_excluded)]
  stopifnot(!anyNA(candidates), !anyDuplicated(candidates))
  selected <- lapply(seq_along(country_names), function(country) {
    # Both outcomes use the list selected among households with observed consumption.
    rows <- households$country == country & !is.na(households$ctotal_pcmonth_end)
    data <- households[rows, , drop = FALSE]
    # Exclude variables with at least 30% missing values or no variation.
    eligible <- vapply(data[candidates], function(x) {
      mean(is.na(x)) < 0.30 && length(unique(x[!is.na(x)])) > 1L
    }, logical(1))
    x <- as.matrix(data[candidates[eligible]])
    storage.mode(x) <- "double"

    # Identify provisional complete cases, then check redundancy in both samples.
    all_rows <- seq_len(nrow(x))
    initial <- remove_redundancy(x, list(all_rows))
    complete <- which(complete.cases(x[, initial, drop = FALSE]))
    samples <- screening_samples(data$treatment, complete, 20261019L + country)
    kept <- remove_redundancy(x, samples, final = TRUE)
    message(country_names[country], ": ", ncol(x), " candidates -> ", length(kept), " covariates")
    data.frame(country = country_names[country], variable = kept)
  })
  do.call(rbind, selected)
}

# List the full sample and training subsets, overall and by treatment arm.
screening_samples <- function(treatment, complete, seed) {
  samples <- list()
  for (rows in list(seq_along(treatment), complete)) {
    groups <- folds(data.frame(treatment = treatment[rows]), seed)
    training <- lapply(groups, function(group) rows[-group$original_idx])
    for (ids in c(list(rows), training)) {
      samples <- c(samples, list(ids, ids[treatment[ids] == 0], ids[treatment[ids] == 1]))
    }
  }
  samples
}

# Remove redundant covariates and return the rest in dictionary order.
remove_redundancy <- function(x, samples, final = FALSE) {
  # Prefer fewer missing values. Break ties by baseline consumption, then dictionary order.
  variables <- colnames(x)
  priority <- order(colSums(is.na(x)), variables != "ctotal_pcmonth_bsl", seq_along(variables))
  min_pairs <- if (final) 50L else 2L
  kept <- character()
  for (variable in variables[priority]) {
    redundant <- FALSE
    if (length(kept)) {
      for (rows in samples) {
        correlations <- vapply(kept, function(other) {
          observed <- complete.cases(x[rows, c(variable, other), drop = FALSE])
          if (sum(observed) < min_pairs) return(NA_real_)
          suppressWarnings(cor(x[rows[observed], variable], x[rows[observed], other]))
        }, numeric(1))
        redundant <- any(is.finite(correlations) & abs(correlations) >= 0.99)
        if (redundant) break
      }
      if (!redundant) {
        for (rows in samples) {
          r2 <- redundancy_r2(x[rows, kept, drop = FALSE], x[rows, variable], final)
          redundant <- !is.null(r2) && r2 >= 0.9999
          if (redundant) break
        }
      }
    }
    if (redundant && variable == "ctotal_pcmonth_bsl") stop("Baseline consumption is redundant.")
    if (!redundant) kept <- c(kept, variable)
  }
  variables[variables %in% kept]
}

# Measure how well the retained covariates predict a candidate on complete rows.
redundancy_r2 <- function(x, y, omit_constants = FALSE) {
  ok <- complete.cases(cbind(y, x))
  x <- x[ok, , drop = FALSE]
  y <- y[ok]
  n <- length(y)
  if (n < 2 || !is.finite(sd(y)) || sd(y) == 0) return(NULL)
  sx <- apply(x, 2, sd)
  if (omit_constants) {
    x <- x[, is.finite(sx) & sx > 0, drop = FALSE]
    sx <- sx[is.finite(sx) & sx > 0]
  }
  if (!ncol(x) || any(!is.finite(sx) | sx == 0) || n < max(50, 5 * (ncol(x) + 1))) {
    return(NULL)
  }
  D <- cbind(1, scale(x))
  yy <- (y - mean(y)) / sd(y)
  a <- svd(D)
  keep <- a$d > max(dim(D)) * max(a$d) * .Machine$double.eps
  b <- as.vector(a$v[, keep, drop = FALSE] %*%
                   (crossprod(a$u[, keep, drop = FALSE], yy) / a$d[keep]))
  1 - sum((yy - as.vector(D %*% b))^2) / sum(yy^2)
}
