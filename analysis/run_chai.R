# Run from the repository root after installing litWPCA and mclust:
#   Rscript --vanilla analysis/run_chai.R
#   Rscript --vanilla analysis/run_chai.R --archived-scores
#   Rscript --vanilla analysis/run_chai.R --rebuilt
# Every option refits CHAI. Use --archived-scores to skip PCA and/or
# --rebuilt to use the output of analysis/rebuild_linda.R --permutations.

run_chai <- function(args) {
  if (anyDuplicated(args) || !all(args %in% c("--archived-scores", "--rebuilt"))) {
    stop("Usage: Rscript --vanilla analysis/run_chai.R [--rebuilt] [--archived-scores]")
  }
  for (pkg in c("litWPCA", "mclust")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Install the R package ", pkg, " before running this analysis.")
    }
  }
  if (!file.exists("analysis/chai/model.R")) {
    stop("Run this script from the litWPCA repository root.")
  }
  source("analysis/chai/model.R", local = TRUE)

  input <- litWPCA::zhu_example(lambda = 1)
  taxa <- input$taxa
  observed <- rowSums(input$weights > 0) > 0
  # Preserve full precision. Even decimal rounding can affect covariance
  # calculations for nearly singular components of the fitted mixture.
  reference <- readRDS("analysis/data/zhu_full_precision.rds")
  if ("--rebuilt" %in% args) {
    files <- file.path("local-only", c("zhu_taxa.csv", "linDA_observed.rds",
                                      "linDA_permutations.rds"))
    if (!all(file.exists(files))) {
      stop("Run Rscript --vanilla analysis/rebuild_linda.R --permutations first.")
    }
    message("Using locally rebuilt LinDA results and permutation nulls.")
    taxa <- read.csv(files[1])
    stat <- readRDS(files[2])
    null_stats <- readRDS(files[3])
  } else {
    stat <- reference$stat
    null_stats <- readRDS("analysis/data/linDA_permutations.rds")
  }
  stopifnot(nrow(taxa) == 480L, sum(!observed) == 7L,
            identical(taxa$species, input$taxa$species),
            identical(dim(null_stats), c(480L, 9999L)),
            identical(taxa$species, rownames(null_stats)),
            identical(taxa$species, rownames(reference$scores)),
            identical(dim(reference$scores), c(480L, 5L)),
            is.numeric(stat), length(stat) == nrow(taxa),
            is.null(names(stat)) || identical(names(stat), taxa$species),
            max(abs(stat - taxa$stat)) < 1e-12)

  if ("--archived-scores" %in% args) {
    message("Using archived weighted PCA scores.")
    scores <- reference$scores
  } else {
    message("Refitting weighted PCA with 20 starts.")
    fit <- litWPCA::weighted_pca(input$x, input$weights, rank = 5L,
                                penalty = 0.05, nstart = 20L, seed = 20261204L)
    stopifnot(all(fit$supported == observed))
    scores <- fit$scores
  }

  est <- zhu_chai(stat, scores, null_stats, observed)
  out <- data.frame(species = taxa$species, stat = stat,
                    evidence = ifelse(observed, "conditional", "marginal"),
                    est, BH_adjusted_p = stats::p.adjust(taxa$pvalue, "BH"))
  # Check identities as well as counts against the published fit. The
  # archived selection columns play no role in fitting or thresholding.
  published <- read.csv("inst/extdata/zhu_reference.csv")
  stopifnot(identical(published$species, out$species))
  for (q in c(0.05, 0.10, 0.20)) {
    field <- sprintf("selected_%02d", as.integer(round(100 * q)))
    expected <- as.logical(published[[field]])
    stopifnot(length(expected) == nrow(out), !anyNA(expected))
    chosen <- out$local_fdr <= 1 & out$running_mean <= q
    out[[field]] <- chosen
    message(sprintf("q = %.2f    CHAI: %d    BH: %d    differences from archived CHAI: %d",
                    q, sum(chosen), sum(out$BH_adjusted_p <= q), sum(chosen != expected)))
    if (any(chosen != expected)) {
      warning("CHAI selections differ from the archived fit at q = ", q,
              ". Check the input files, package versions and numerical libraries.",
              call. = FALSE)
    }
  }
  dir.create("local-only", showWarnings = FALSE)
  file <- "local-only/chai_results.csv"
  write.csv(out[order(out$rank), ], file, row.names = FALSE)
  message("Results written to ", file)
  invisible(out)
}

run_chai(commandArgs(trailingOnly = TRUE))
