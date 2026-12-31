# Reference analysis for ZhuF_2020. This is a study-specific implementation
# of the CHAI approach by Wang, Saha, Peterson and Shi (2026), with empirical
# permutation nulls and a marginal distribution for unsupported taxa.
# Method and original implementation: https://github.com/ziyiwang726/chai
# The literature PCA itself does not depend on this script or on mclust.

log_sum_exp <- function(x) {
  top <- max(x)
  if (!is.finite(top)) stop("No finite density contribution from the mixture.")
  top + log(sum(exp(x - top)))
}

# For one taxon, evaluate its Gaussian kernel density at the observed LinDA
# statistic in log space. Use a trapezoidal integral of the same smoothed
# null for the distribution function evaluated at the simulated values.
permutation_null <- function(z, reference, draws) {
  h <- stats::bw.nrd0(reference)
  log_f0 <- log_sum_exp(stats::dnorm(z, reference, h, log = TRUE)) -
    log(length(reference))
  grid <- stats::density(reference, bw = h, n = 16384L,
                         from = min(reference) - 10 * h,
                         to = max(reference) + 10 * h)
  area <- c(0, cumsum(grid$y[-1] + grid$y[-length(grid$y)]))
  cdf <- stats::approx(grid$x, area / max(area), xout = draws, rule = 2)$y
  list(log_f0 = log_f0, cdf = cdf)
}

# Patra and Sen (2016), doi:10.1111/rssb.12148. For a candidate non-null
# proportion a, project Fn - (1-a)*F0 onto monotone functions in [0, a].
# Repeating tied values in isoreg gives each empirical jump its full weight.
estimate_pi0 <- function(draws, null_cdf) {
  n <- length(draws)
  empirical <- rank(draws, ties.method = "max") / n
  tolerance <- 0.1 * log(log(n)) / sqrt(n)
  exceeds <- function(a) {
    residual <- empirical - (1 - a) * null_cdf
    projection <- pmin(a, pmax(0, stats::isoreg(residual)$yf))
    sqrt(mean((residual - projection)^2)) > tolerance
  }

  # Match the analysis grid of 1/1200 and use the last point above tolerance.
  lower <- 0L
  upper <- 1201L
  while (upper - lower > 1L) {
    middle <- (lower + upper) %/% 2L
    if (exceeds(middle / 1200)) lower <- middle else upper <- middle
  }
  1 - lower / 1200
}

# Hold the full-data mixture memberships fixed. Recalculate the mixing
# proportions and Gaussian moments after omitting the taxon being scored.
predict_component <- function(training, weights, x, use_marginal) {
  mass <- sum(weights)
  if (mass < 1e-8) stop("Insufficient mixture mass after omitting a taxon.")
  # Compute centred cross-products before dividing by component mass.
  # Scaling the weights first can change the treatment of near-singular fits.
  z <- ncol(training)
  w <- as.matrix(weights)
  location <- c(crossprod(w, training[, -z, drop = FALSE]),
                crossprod(w, training[, z])) / mass
  dispersion <- crossprod(sweep(training, 2, location) * sqrt(weights)) / mass
  mu <- location[z]
  variance <- dispersion[z, z]
  log_mass <- log(mass / nrow(training))

  # With no observed matches, integrate out the scores in each component.
  # This choice applies to both the density and the Patra-Sen draws.
  if (!use_marginal) {
    covariance <- dispersion[-z, -z, drop = FALSE]
    cross_cov <- dispersion[-z, z]
    delta <- x - location[-z]
    # The study assigns zero weight to a singular component when x differs
    # from its centre. Singularity decisions can vary with the BLAS library.
    factor <- tryCatch(chol(covariance), error = function(e) NULL)
    if (is.null(factor)) {
      if (!any(delta != 0)) stop("Taxon at the centre of a singular component.")
      return(c(-Inf, unname(mu), sqrt(variance)))
    }
    distance <- sum(forwardsolve(t(factor), delta)^2)
    log_mass <- log_mass - sum(log(diag(factor))) -
      (length(x) * log(2 * pi) + distance) / 2

    # Stabilise the conditional moments while preserving the score density.
    diag(covariance) <- diag(covariance) + 1e-10
    coefficient <- solve(covariance, cross_cov)
    mu <- mu + sum(delta * coefficient)
    variance <- variance - sum(cross_cov * coefficient)
  }

  if (!is.finite(variance) || variance <= 0) stop("Invalid mixture variance.")
  c(log_mass, unname(mu), sqrt(variance))
}

score_taxon <- function(i, joint, membership, null_stats, supported) {
  feature <- ncol(joint)
  z <- joint[i, feature]
  training <- joint[-i, , drop = FALSE]
  components <- vapply(seq_len(ncol(membership)), function(k) {
    predict_component(training, membership[-i, k], joint[i, -feature],
                      use_marginal = !supported[i])
  }, numeric(3))

  log_prob <- components[1, ] - log_sum_exp(components[1, ])
  component_density <- stats::dnorm(z, components[2, ], components[3, ], log = TRUE)
  log_f <- log_sum_exp(log_prob + component_density)

  # Common random numbers across taxa reproduce the original Monte Carlo fit.
  set.seed(123L)
  index <- sample.int(ncol(components), 100L, replace = TRUE, prob = exp(log_prob))
  draws <- sort(stats::rnorm(100L, components[2, index], components[3, index]))
  null <- permutation_null(z, null_stats[i, ], draws)
  pi0 <- max(0.05, estimate_pi0(draws, null$cdf))
  c(pi0 = pi0, log_f0 = null$log_f0, log_f = log_f,
    local_fdr = exp(log(pi0) + null$log_f0 - log_f))
}

# Use the same ranking for the 473 conditional and seven marginal estimates.
# Raw estimates > 1 are kept for inspection but cannot enter the selection.
zhu_chai <- function(stat, scores, null_stats, supported) {
  stopifnot(length(stat) == nrow(scores), nrow(null_stats) == nrow(scores),
            length(supported) == length(stat), is.logical(supported),
            !anyNA(supported), all(is.finite(stat)), all(is.finite(scores)),
            all(is.finite(null_stats)))
  joint <- cbind(scores, stat)
  # Mclust evaluates the model-selection call in this function's environment.
  mclustBIC <- mclust::mclustBIC
  model <- mclust::Mclust(joint, G = 2:6, verbose = FALSE)
  if (is.null(model$z)) stop("Gaussian mixture estimation failed.")
  message("CHAI mixture: ", model$modelName, " with ", model$G, " components")
  estimates <- vapply(seq_along(stat), score_taxon, numeric(4),
                      joint = joint, membership = model$z, null_stats = null_stats,
                      supported = supported)
  values <- as.data.frame(t(estimates))
  if (any(!is.finite(values$local_fdr))) stop("Non-finite local FDR estimates.")
  ord <- order(values$local_fdr)
  values$rank <- match(seq_along(stat), ord)
  values$running_mean <- (cumsum(values$local_fdr[ord]) / seq_along(ord))[values$rank]
  values
}
