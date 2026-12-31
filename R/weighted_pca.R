# Helpers shared by initialisation and component extraction.
.wpca_integer <- function(value, name, low = 1, high = .Machine$integer.max) {
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < low || value > high || value != floor(value)) {
        stop(name, " must be an integer from ", low, " to ", high, ".",
             call. = FALSE)
    }
    as.integer(value)
}

.wpca_decompose <- function(x, k) {
    if (ncol(x) > nrow(x)) {
        # Avoid a large p by p Gram matrix for wide inputs.
        sv <- svd(x, nu = 0L, nv = k)
        return(list(d = sv$d[seq_len(k)], v = sv$v))
    }
    eig <- eigen(crossprod(x), symmetric = TRUE)
    list(d = sqrt(pmax(eig$values[seq_len(k)], 0)),
         v = eig$vectors[, seq_len(k), drop = FALSE])
}

.wpca_starts <- function(spectral, scale, nstart, seed) {
    initial <- sweep(spectral, 2L, scale, "*")
    if (nstart == 1L) return(initial)

    # Restore the calling session's random-number stream, even on failure.
    env <- globalenv()
    old <- get0(".Random.seed", envir = env, inherits = FALSE)
    on.exit({
        if (is.null(old)) {
            if (exists(".Random.seed", envir = env, inherits = FALSE))
                rm(list = ".Random.seed", envir = env)
        } else {
            assign(".Random.seed", old, envir = env)
        }
    })
    set.seed(seed)
    p <- nrow(initial)
    z <- matrix(stats::rnorm(length(initial) * (nstart - 1L)), nrow = p)
    cbind(initial, sweep(z, 2L, rep(scale / sqrt(p), nstart - 1L), "*"))
}

# See ?weighted_pca for the objective, input convention and return values.
weighted_pca <- function(x, weights, rank = 5L, penalty = 0.05, nstart = 20L,
                         seed = 1L, maxit = 600L, tol = 1e-7) {
    if (!is.matrix(x) || !is.numeric(x) || !length(x) ||
        length(x) > .Machine$integer.max)
        stop("x must be a nonempty numeric matrix with at most 2^31 - 1 cells.")
    if (!is.matrix(weights) || !is.numeric(weights) ||
        !identical(dim(x), dim(weights)))
        stop("weights must be a numeric matrix with the same dimensions as x.")
    for (j in 1:2) {
        xn <- dimnames(x)[[j]]
        wn <- dimnames(weights)[[j]]
        if (!is.null(xn) && !is.null(wn) && !identical(xn, wn))
            stop("The names and order of x and weights must agree.")
    }
    rank <- .wpca_integer(rank, "rank", high = min(dim(x)))
    nstart <- .wpca_integer(nstart, "nstart",
                            high = floor(.Machine$integer.max / ncol(x) / rank))
    seed <- .wpca_integer(seed, "seed", low = 0)
    maxit <- .wpca_integer(maxit, "maxit", high = floor((.Machine$integer.max - 1)/4))
    if (!is.numeric(penalty) || length(penalty) != 1L ||
        !is.finite(penalty) || penalty <= 0)
        stop("penalty must be finite and strictly positive.")
    if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) ||
        tol <= 0 || tol >= 1)
        stop("tol must be greater than 0 and less than 1.")

    storage.mode(x) <- storage.mode(weights) <- "double"
    if (any(weights < 0, na.rm = TRUE) || any(is.infinite(weights)))
        stop("weights must be finite and nonnegative.")
    weights[is.na(x)] <- 0
    if (anyNA(weights))
        stop("Supply a finite weight for each observed value, or zero to omit it.")
    if (any(is.infinite(x)))
        stop("Use NA for missing values in x, not infinity.")
    observed <- weights > 0
    if (!any(observed)) stop("At least one entry must have positive weight.")
    # Zero is a storage placeholder only. The kernel visits positive weights.
    x[!observed] <- 0
    sw <- colSums(weights)
    mu <- colSums(weights * x) / ifelse(sw > 0, sw, 1)
    centered <- sweep(x, 2L, mu, "-")
    baseline <- sum(weights * centered^2)
    if (!is.finite(baseline)) stop("Check the scales of x and weights.")
    if (baseline <= 0 || !any(vapply(seq_len(ncol(x)), function(j) {
        length(unique(x[observed[, j], j])) > 1L
    }, logical(1))))
        stop("At least one column must vary among its positive-weight entries.")

    spec <- .wpca_decompose(weights * centered, rank)
    ridge <- penalty * spec$d[1L]
    if (!is.finite(ridge) || ridge <= 0)
        stop("The ridge parameter is not representable. Check the input scales.")
    initial <- .wpca_starts(spec$v, sqrt(spec$d / mean(weights[observed])),
                            nstart, seed)
    run <- function(limit) {
        .Call(C_fit_als, x, weights, initial, mu, rank, ridge, limit, tol)
    }
    fit <- run(maxit)
    if (!fit$winner) {
        maxit <- 4L * maxit
        fit <- run(maxit)
    }
    best <- fit$winner
    if (!best)
        stop("No start converged after ", maxit,
             " iterations. Increase maxit or inspect the weights.")

    low_rank <- tcrossprod(fit$U, fit$V)
    ans <- .wpca_decompose(low_rank, rank)
    component <- paste0("PC", seq_len(rank))
    scores <- low_rank %*% ans$v
    dimnames(scores) <- list(rownames(x), component)
    dimnames(ans$v) <- list(colnames(x), component)
    names(ans$d) <- component
    names(fit$mu) <- colnames(x)
    pred <- sweep(low_rank, 2L, fit$mu, "+")
    dimnames(pred) <- dimnames(x)
    rss <- sum(weights * (x - pred)^2)
    loss <- rss + ridge * (sum(fit$U^2) + sum(fit$V^2))
    if (!is.finite(loss) || abs(loss - fit$loss[best]) > 1e-7 * max(loss, 1))
        stop("Unable to reproduce the optimisation objective.")

    # A wholly unobserved column has no identifiable intercept.
    row_ok <- rowSums(observed) > 0
    col_ok <- colSums(observed) > 0
    pred[, !col_ok] <- NA_real_
    fit$mu[!col_ok] <- NA_real_
    diagnostics <- data.frame(start = seq_len(nstart),
                              initialisation = c("spectral", rep("random", nstart - 1L)),
                              converged = fit$converged,
                              iterations = fit$iterations, loss = fit$loss)
    structure(list(scores = scores, loadings = ans$v, singular_values = ans$d,
                   intercept = fit$mu, fitted = pred, supported = row_ok,
                   column_supported = col_ok, r_squared = 1 - rss / baseline,
                   loss = loss, ridge = ridge, iterations = fit$iterations[best],
                   n_converged = sum(fit$converged), winner = best,
                   diagnostics = diagnostics), class = "lit_wpca")
}

fitted.lit_wpca <- function(object, ...) object$fitted

print.lit_wpca <- function(x, ...) {
    cat(sprintf("Weighted PCA with %d components\n", ncol(x$scores)),
        sprintf("  Supported rows      %d of %d\n",
                sum(x$supported), length(x$supported)),
        sprintf("  Supported columns   %d of %d\n",
                sum(x$column_supported), length(x$column_supported)),
        sprintf("  Weighted R-squared  %.5f\n", x$r_squared),
        sprintf("  Converged starts    %d of %d (selected start %d)\n",
                x$n_converged, nrow(x$diagnostics), x$winner), sep = "")
    invisible(x)
}
