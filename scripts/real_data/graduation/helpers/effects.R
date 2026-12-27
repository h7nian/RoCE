# Estimate treatment minus control and its 95% confidence interval.
# For MI, pool both arm means and their covariance using Rubin's rules.
pool_arms <- function(d) {
  d <- d[order(d$imputation), ]
  m <- nrow(d)
  Q <- as.matrix(d[c("mu1", "mu0")])
  W <- matrix(c(mean(d$var_mu1), mean(d$cov_mu1_mu0),
                mean(d$cov_mu1_mu0), mean(d$var_mu0)), 2, 2)
  B <- if (m == 1L) matrix(0, 2, 2) else cov(Q)
  V <- W + (1 + 1 / m) * B
  contrast <- c(1, -1)

  # Compute the variance of the treatment-minus-control contrast.
  project <- function(x) drop(crossprod(contrast, x %*% contrast))
  estimate <- sum(colMeans(Q) * contrast)
  se <- sqrt(project(V))
  if (!is.finite(se) || se <= 0) stop("Invalid standard error for the treatment effect.")
  between <- (1 + 1 / m) * project(B)
  # For MI, compute Rubin's degrees of freedom for the contrast itself.
  # Zero between-imputation variation gives the normal limiting interval.
  df <- if (between > 0) (m - 1) * (1 + project(W) / between)^2 else Inf
  half_width <- if (m == 1L) qnorm(0.975) * se else qt(0.975, df) * se
  # Convert the risk difference to percentage points exactly once.
  scale <- if (d$outcome[1] == "food_security") 100 else 1
  data.frame(d[1, c("outcome", "series", "country", "method")],
             estimate = scale * estimate, lower = scale * (estimate - half_width),
             upper = scale * (estimate + half_width))
}

arms$series <- ifelse(arms$imputation == 0, "CC", "MI")
groups <- split(arms, arms[c("outcome", "series", "country", "method")], drop = TRUE)
effects <- do.call(rbind, lapply(groups, pool_arms))
rownames(effects) <- NULL

# Compute the target coefficient separately for each imputation, fold and arm.
keys <- c("outcome", "imputation", "target", "fold", "arm")
anchor <- aggregate(sources["weight"], sources[keys], sum)
anchor$country <- anchor$target
anchor$weight <- 1 - anchor$weight
all_sites <- rbind(sources, anchor)
# Stacked bars require nonnegative weights.
if (any(!is.finite(all_sites$weight) | all_sites$weight < -1e-12 | all_sites$weight > 1 + 1e-12))
  stop("Cannot plot the estimated borrowing weights as stacked bars.")
all_sites$series <- ifelse(all_sites$imputation == 0, "CC", "MI")
# Report equal-weight means over ten folds (and five imputations for MI).
# The effect estimates above use fold-specific scores, not these mean weights.
weights <- aggregate(weight ~ outcome + series + target + arm + country, all_sites, mean)

# Manuscript precision comparisons use unrounded confidence limits.
widths <- transform(effects, width = upper - lower)
by_site <- c("outcome", "series", "country")
cols <- c(by_site, "width")
precision <- merge(widths[widths$method == "Target-only", cols],
                   widths[widths$method == "RoCE", cols],
                   by = by_site, suffixes = c("_target", "_roce"))
precision$reduction_pct <- 100 * (1 - precision$width_roce / precision$width_target)
write.csv(effects, file.path(output, "effects.csv"), row.names = FALSE)
write.csv(weights, file.path(output, "weights.csv"), row.names = FALSE)
write.csv(precision, file.path(output, "precision.csv"), row.names = FALSE)
