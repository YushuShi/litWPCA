# Run with Rscript --vanilla analysis/run_zhu.R after installing litWPCA.
library(litWPCA)
d <- zhu_example(lambda = 1)
fit <- weighted_pca(d$x, d$weights, rank = 5L, penalty = 0.05,
                    nstart = 20L, seed = 20261204L)
print(fit)
stopifnot(identical(rownames(fit$scores), d$taxa$species),
          identical(fit$supported, d$supported))

# Compare subspaces, so sign reversals and rotations do not count as errors.
basis <- function(matrix) qr.Q(qr(scale(matrix, center = TRUE, scale = FALSE)))
ref <- as.matrix(d$reference[paste0("PC", 1:5)])
overlap <- sum(crossprod(basis(fit$scores), basis(ref))^2) / ncol(ref)
cat(sprintf("Overlap with the archived score space: %.8f\n", overlap))
if (overlap < 0.99999) warning("Check the fit against the archived scores.")
out <- data.frame(species = d$taxa$species, supported = fit$supported,
                  studies = rowSums(d$weights > 0), fit$scores)
dir.create("local-only", showWarnings = FALSE)
write.csv(out, "local-only/zhu_scores.csv", row.names = FALSE)
cat("Scores written to local-only/zhu_scores.csv\n")
