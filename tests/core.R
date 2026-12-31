library(litWPCA)

# A complete matrix with equal weights admits a direct solution via
# singular value shrinkage, including when the matrix is wide.
near <- function(a, b, tol = 1e-6)
    isTRUE(all.equal(a, b, tolerance = tol, check.attributes = FALSE))
set.seed(23)
x <- matrix(rnorm(36), 9, 4)
for (z in list(x, t(x))) {
    w <- matrix(1, nrow(z), ncol(z))
    fit <- weighted_pca(z, w, rank = 3, nstart = 2, tol = 1e-11)
    sv <- svd(scale(z, center = TRUE, scale = FALSE))
    s <- pmax(sv$d[1:3] - fit$ridge, 0)
    expected <- sv$u[, 1:3] %*% diag(s) %*% t(sv$v[, 1:3])
    stopifnot(near(fitted(fit), sweep(expected, 2, colMeans(z), "+"), 1e-5),
              near(fit$singular_values, s, 1e-5),
              near(crossprod(fit$loadings), diag(3)))
}

# Unsupported features and studies must be identifiable to downstream users.
dimnames(x) <- list(paste0("f", 1:9), paste0("s", 1:4))
w <- matrix(runif(length(x)), nrow(x), dimnames = dimnames(x))
x[1, ] <- NA
w[, 4] <- 0
w[4, 2] <- 0
x[3, 3] <- NA
w[3, 3] <- NA
seed <- .Random.seed
fit <- weighted_pca(x, w, rank = 2, nstart = 4, seed = 101)
stopifnot(identical(seed, .Random.seed),
          identical(rownames(fit$scores), rownames(x)),
          identical(rownames(fit$loadings), colnames(x)),
          identical(dimnames(fitted(fit)), dimnames(x)),
          all(fit$scores[1, ] == 0), !fit$supported[1], all(fit$supported[-1]),
          !fit$column_supported[4], all(fit$column_supported[-4]),
          all(is.na(fitted(fit)[, 4])), is.na(fit$intercept[4]),
          near(fitted(fit)[1, ], fit$intercept),
          near(fitted(fit), sweep(tcrossprod(fit$scores, fit$loadings),
                                   2, fit$intercept, "+"), 1e-5),
          fit$n_converged >= 1, fit$diagnostics$converged[fit$winner],
          near(fit$loss, min(fit$diagnostics$loss[fit$diagnostics$converged])))
# Results are invariant to arbitrary placeholders and a common weight factor.
x[4, 2] <- 1e6
x[, 4] <- -1e6
g <- weighted_pca(x, 8*w, rank = 2, nstart = 4, seed = 101)
stopifnot(near(fitted(fit), fitted(g)), near(fit$r_squared, g$r_squared),
          near(8*fit$loss, g$loss))
single <- weighted_pca(x, w, rank = 1, nstart = 1)
stopifnot(ncol(single$scores) == 1L, nrow(single$diagnostics) == 1L)

# Validate input types, alignment and edge cases before entering the solver.
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
stopifnot(fails(weighted_pca(x, w, rank = 0)),
          fails(weighted_pca(x, w, rank = 6)),
          fails(weighted_pca(x, w, rank = 1.5)),
          fails(weighted_pca(x, w[1:4, ], rank = 1)),
          fails(weighted_pca(x, w[9:1, ], rank = 1)),
          fails(weighted_pca(x, w, rank = 2, penalty = 0)),
          fails(weighted_pca(x, -w, rank = 1)),
          fails(weighted_pca(x, w*0, rank = 1)),
          fails(weighted_pca(x, w, rank = 1, tol = Inf)),
          fails(weighted_pca(matrix(1, 4, 3), matrix(1, 4, 3), rank = 1)),
          fails(weighted_pca(x, w, rank = 2, maxit = 1, tol = 1e-14)))
