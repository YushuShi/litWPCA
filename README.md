# litWPCA

**Weighted principal component analysis for sparse literature evidence in R**

`litWPCA` turns a collection of study findings into a small set of scores for each feature. Give a finding more weight when the study is larger, reduce its weight when it describes a broader group, and leave unreported associations out of the fit. The same estimator accepts any numeric matrix and a matching matrix of nonnegative weights.

The worked example accompanies *Literature-informed microbial selection in schizophrenia*. It combines evidence from **42 studies** with **480 gut microbial taxa** measured in the [Zhu et al. cohort](https://doi.org/10.1038/s41467-020-15457-9). The cohort includes 90 participants with schizophrenia and 81 controls.

[Curated matches](inst/extdata/schizophrenia_matches.csv) · [Study list](inst/extdata/schizophrenia_studies.csv) · [Zhu taxon statistics](inst/extdata/zhu_taxa.csv) · [Data dictionary](analysis/DATA.md) · [Analysis scripts](analysis/)

## Install

Use R 4.0 or later with a C compiler. Source installation requires the appropriate R build tools, such as Rtools on Windows or the Xcode Command Line Tools on macOS. The PCA package uses only packages distributed with R.

```r
install.packages("remotes")  # once
remotes::install_github("YushuShi/litWPCA")
```

Alternatively, clone the repository and run `R CMD INSTALL .` from its root. Access to a private copy requires GitHub authentication.

## Fit the Zhu example

The package includes the curated literature data and taxon-level LinDA results. No participant data or downloads are required for this example after installation.

```r
library(litWPCA)

zhu <- zhu_example(lambda = 1)
fit <- weighted_pca(zhu$x, zhu$weights, rank = 5, penalty = 0.05,
                    nstart = 20, seed = 20261204)
print(fit)
head(fit$scores)                       # five scores per taxon
zhu$taxa$species[!fit$supported]        # seven taxa with no usable match
sum(zhu$weights > 0)                   # 5,112 contributing cells
```

Five components explain **91.68% of the weighted variation** among the observed entries. This measures the fit to reported associations. It does not measure prediction accuracy for missing associations.

The original matrix retains 47 study columns in their original order for reproducibility. Five have no positive weights. Of the 480 taxa, 139 have a direct match, 334 have only broader matches, and seven have no usable historical evidence. For these seven, the ridge penalty yields zero scores. The downstream analysis uses the marginal distribution of the test statistic for them and ranks all 480 taxa together.

## Use your own data

Start with one row per feature and study. Use a consistent sign convention for the normal score `z`. Set `n` to the sample size for that comparison. The optional `gap` counts levels between the reported and target features, such as zero for species and one for genus. Resolve repeated reports from the same cohort before fitting.

```r
reports <- data.frame(
  feature = c("A", "B", "C", "A", "C", "B", "C"),
  study   = c(  1,   1,   1,   2,   2,   3,   3),
  z       = c(2.4,  -2,   0, 1.9, 0.5,  -1, 0.6),
  n       = c(100, 100, 100, 150, 150,  90,  90),
  gap     = c(  0,   1,   0,   0,   2,   0,   1)
)
m <- literature_matrix(reports, features = c("A", "B", "C", "D"), lambda = 1)
custom <- weighted_pca(m$x, m$weights, rank = 1, seed = 7)
custom$scores
custom$supported
fitted(custom)
```

`literature_matrix()` calculates `x = z / sqrt(n)` and `weight = n * exp(-lambda * gap)`. A measured zero retains its weight. An absent result or missing sample size gets weight zero. Use `lambda = 0` to remove the hierarchy discount. Supply your full feature list to keep unmatched rows such as D.

For other applications, pass your own matrices directly to `weighted_pca(x, weights, rank = 2)`. The estimator fits unpenalised study intercepts and a regularised low-rank matrix by alternating ridge regressions. It keeps the converged fit with the lowest penalised loss. See `?weighted_pca` for the objective, returned values and diagnostics. Weighting alone cannot remove all bias from selective reporting.

## Reproduce the primary analysis

Run these commands in a terminal. The first script recomputes the principal components. The second fits conditional hypothesis testing using auxiliary information (CHAI) using the archived LinDA statistics and 9,999 joint permutations. The large permutation file stays outside the installed R package.

```sh
git clone https://github.com/YushuShi/litWPCA.git
cd litWPCA
R CMD INSTALL .
Rscript -e 'install.packages("mclust", repos = "https://cloud.r-project.org")'
Rscript --vanilla analysis/run_zhu.R
Rscript --vanilla analysis/run_chai.R
```

The scripts write `local-only/zhu_scores.csv` and `local-only/chai_results.csv`. The CHAI script checks the identity of each selected taxon against the [archived results](inst/extdata/zhu_reference.csv). Benjamini–Hochberg (BH) uses the original two-sided LinDA p-values.

| Nominal FDR target | CHAI | BH |
| ---: | ---: | ---: |
| 5% | 7 | 3 |
| 10% | 21 | 4 |
| 20% | 62 | 13 |

These are selection counts. The true false discovery rate and power are unknown in this cohort. The reference run used R 4.5.2 and `mclust` 6.1.2. Nearly singular Gaussian mixture components can make selections sensitive to rounding and numerical libraries. Use `Rscript --vanilla analysis/run_chai.R --archived-scores` to refit CHAI with the original full-precision scores.

### Optional rebuild from ZhuF_2020

To repeat LinDA and the permutation calibration from the original sample profiles, first install the additional dependencies in R.

```r
install.packages(c("BiocManager", "MicrobiomeStat", "modeest"))
BiocManager::install("curatedMetagenomicData")
```

Then run the following from the repository root.

```sh
Rscript --vanilla analysis/get_zhu.R
Rscript --vanilla analysis/rebuild_linda.R --permutations
Rscript --vanilla analysis/run_chai.R --rebuilt
```

The download script retrieves the [Bioconductor](https://bioconductor.org/packages/curatedMetagenomicData/) release `2021-03-31.ZhuF_2020.relative_abundance` (ExperimentHub EH5944). With a populated, writable ExperimentHub cache, use `--offline` on the first command. Omit `--permutations` to run LinDA alone. The reference run used `curatedMetagenomicData` 3.19.0, `MicrobiomeStat` 1.4 and `modeest` 2.4.0.

The repository excludes participant-level files. Keep downloaded profiles and metadata in the Git-ignored `local-only/` directory. Retrieval and LinDA scripts protect existing inputs and rebuilt data. Move these files before a fresh rebuild. The two analysis scripts replace their own result CSVs on each run.

## Sources

- Zhu F et al. (2020). [Metagenome-wide association of gut microbiome features for schizophrenia](https://doi.org/10.1038/s41467-020-15457-9). *Nature Communications* 11, 1612.
- Wang Z, Saha S, Peterson CB and Shi Y (2026). [Covariate-informed multiple testing via the conditional local false discovery rate with applications to microbiome data](https://arxiv.org/abs/2612.10252). [CHAI implementation](https://github.com/ziyiwang726/chai/tree/645b55fd97e08a7b9f369c83ba77e7b87e5880dd).
- [metaBug](https://github.com/YushuShi/metaBug) supplied the literature evidence. The [cohort audit](inst/extdata/cohort_audit.csv) records the inclusion and overlap decisions. See the [data dictionary](analysis/DATA.md) for how the evidence was matched and scored.
