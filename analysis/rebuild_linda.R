# From the repository root, after running analysis/get_zhu.R:
# Rscript --vanilla analysis/rebuild_linda.R [--permutations]
# Reference versions: R 4.5.2, MicrobiomeStat 1.4, modeest 2.4.0.

joint_null <- function(x, md, formula, fit) {
  workers <- as.integer(Sys.getenv("WORKERS", "4"))
  if (is.na(workers) || workers < 1L) stop("WORKERS must be a positive integer.")
  if (.Platform$OS.type == "windows") workers <- 1L

  # Recreate the LinDA design and centred log-ratio transformation.
  for (v in names(md)) {
    if (is.numeric(md[[v]])) md[[v]] <- as.numeric(scale(md[[v]]))
  }
  M <- model.matrix(as.formula(formula), md)
  stopifnot(colnames(M)[2] == "study_conditionschizophrenia", qr(M)$rank == ncol(M))
  n <- nrow(M)
  df <- n - ncol(M)
  logs <- t(apply(x, 1L, function(y) {
    y[y == 0] <- min(y[y > 0]) / 2
    log2(y)
  }))
  Y <- t(logs) - colMeans(logs)
  H <- solve(crossprod(M))
  contrast <- (H %*% t(M))[2, ]
  Q <- qr.Q(qr(M))
  Q0 <- qr.Q(qr(M[, -2, drop = FALSE]))
  adjust <- function(b) {
    b - as.numeric(suppressMessages(modeest::meanshift(sqrt(n) * b))) / sqrt(n)
  }
  full_stat <- function(y) {
    b <- adjust(as.numeric(contrast %*% y))
    se <- sqrt(colSums(qr.resid(qr(M), y)^2) / df * H[2, 2])
    b / se
  }
  stopifnot(max(abs(full_stat(Y) - fit$stat)) < 1e-6)

  # Joint Freedman--Lane permutations within gender-by-smoking strata.
  reduced <- Q0 %*% crossprod(Q0, Y)
  residual <- Y - reduced
  ss <- colSums(residual^2)
  strata <- split(seq_len(n), interaction(md$gender, md$smoker, drop = TRUE))
  set.seed(20261206L)
  index <- replicate(9999L, {
    ord <- seq_len(n)
    for (ix in strata) ord[ix] <- ix[sample.int(length(ix))]
    ord
  })
  # Reduced fitted values cancel from the contrast and full-model residuals.
  # Row permutations also preserve each column's sum of squares.
  draw <- function(i) {
    r <- residual[index[, i], , drop = FALSE]
    b <- adjust(as.numeric(contrast %*% r))
    se <- sqrt((ss - colSums(crossprod(Q, r)^2)) / df * H[2, 2])
    b / se
  }
  first <- full_stat(reduced + residual[index[, 1], ])
  stopifnot(max(abs(first - draw(1L))) < 1e-6)
  batches <- split(seq_len(ncol(index)), ceiling(seq_len(ncol(index)) / 500L))
  parts <- parallel::mclapply(batches, function(ii) {
    vapply(ii, draw, numeric(nrow(x)))
  }, mc.cores = min(workers, length(batches)), mc.set.seed = FALSE)
  if (any(vapply(parts, inherits, logical(1), "try-error"))) stop("Permutation job failed.")
  null <- do.call(cbind, parts)
  dimnames(null) <- list(rownames(x), NULL)
  stopifnot(identical(dim(null), c(480L, 9999L)), all(is.finite(null)))
  null
}

rebuild <- function(args) {
  permute <- identical(args, "--permutations")
  if (length(args) && !permute) {
    stop("Usage: Rscript --vanilla analysis/rebuild_linda.R [--permutations]")
  }
  for (pkg in c("MicrobiomeStat", "modeest")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Install ", pkg, " before proceeding.")
  }
  paths <- file.path("local-only", c("ZhuF_2020_species_abundance.csv", "ZhuF_2020_metadata.csv"))
  if (!all(file.exists(paths))) stop("Run analysis/get_zhu.R from the repository root first.")
  A <- as.matrix(read.csv(paths[1], row.names = "species", check.names = FALSE))
  md <- read.csv(paths[2], row.names = "sample_id", check.names = FALSE)
  formula <- "~ study_condition + age + gender + BMI + smoker + dyastolic_p + systolic_p"
  md <- md[, all.vars(as.formula(formula))]
  md$study_condition <- factor(md$study_condition, levels = c("control", "schizophrenia"))
  md$gender <- factor(md$gender, levels = c("female", "male"))
  md$smoker <- factor(md$smoker, levels = c("no", "yes"))
  archive <- read.csv("inst/extdata/zhu_taxa.csv", check.names = FALSE)
  stopifnot(identical(dim(A), c(480L, 171L)), identical(colnames(A), rownames(md)),
            identical(rownames(A), archive$species), all(complete.cases(md)),
            sum(md$study_condition == "control") == 81L, all(is.finite(A)),
            all(A >= 0), all(rowSums(A) > 0), all(colSums(A) > 0))

  # Preserve detections when the 97th percentile is zero. Do not filter taxa.
  A <- sweep(A, 2L, colSums(A), "/")
  cap <- apply(A, 1L, quantile, probs = 0.97)
  x <- pmin(A, ifelse(cap == 0, Inf, cap))
  stopifnot(all(rowSums(x > 0) == rowSums(A > 0)))
  model <- MicrobiomeStat::linda(
    feature.dat = x, meta.dat = md, formula = formula,
    feature.dat.type = "proportion", prev.filter = 0, mean.abund.filter = 0,
    max.abund.filter = 0, is.winsor = FALSE, p.adj.method = "BH", alpha = 0.05
  )
  fit <- model$output[["study_conditionschizophrenia"]]
  stopifnot(identical(rownames(fit), rownames(x)), all(is.finite(fit$stat)), all(fit$lfcSE > 0))
  results <- data.frame(species = rownames(x), higher_taxa = archive$higher_taxa,
                        detected = rowSums(A > 0), prevalence = rowMeans(A > 0),
                        fit[, c("log2FoldChange", "lfcSE", "stat", "pvalue", "padj")])
  message(sprintf("480 taxa, %d BH discoveries at 5%%. Max |stat - archive|: %.3g",
                  sum(fit$padj <= .05), max(abs(fit$stat - archive$stat))))

  save_new <- function(file, value, csv = FALSE) {
    path <- file.path("local-only", file)
    if (file.exists(path)) {
      message("Keeping existing ", path, ". Move it before rerunning to refresh.")
    } else {
      if (csv) write.csv(value, path, row.names = FALSE) else saveRDS(value, path, compress = FALSE)
      message("Saved ", path)
    }
  }
  save_new("zhu_taxa.csv", results, csv = TRUE)
  save_new("linDA_observed.rds", as.numeric(fit$stat))
  if (permute) {
    null <- joint_null(x, md, formula, fit)
    ref <- readRDS("analysis/data/linDA_permutations.rds")
    stopifnot(identical(dimnames(null), dimnames(ref)), identical(dim(null), dim(ref)))
    message(sprintf("Max |permutation statistic - archive|: %.3g", max(abs(null - ref))))
    save_new("linDA_permutations.rds", null)
  }
}

rebuild(commandArgs(trailingOnly = TRUE))
