# Schizophrenia data and analysis conventions

The curated data are in [inst/extdata](../inst/extdata/). Each file has a header. Empty numeric fields in CSV files denote unavailable values. In R, `litWPCA::zhu_example()` loads the data and aligns rows and columns by identifier. The package builds the PCA inputs from historical reports alone. LinDA statistics and archived selections are used separately.

## Historical evidence

The source was the metaBug export of gastrointestinal comparisons of schizophrenia and control groups. We excluded the Zhu discovery study (PMID 32235826), reports reusing its samples and studies flagged for possible overlap with that cohort. For other overlapping samples, we retained the largest relevant comparison. Ties favoured the original report and then the earlier publication. A smaller report was never used to fill missing cells from a larger one.

| File | Unit and fields |
| --- | --- |
| [cohort_audit.csv](../inst/extdata/cohort_audit.csv) | One row per screened PMID (103). `decision` and `reason` explain retention, exclusion or zero weight. `linked_pmids` gives related reports, `retained_n` the cohort size when resolved, and `usable_links` the number of positive-weight cells. GI denotes gastrointestinal. |
| [schizophrenia_studies.csv](../inst/extdata/schizophrenia_studies.csv) | One row per original matrix column (47). `study` is the PMID. `author`, `year` and `doi` identify the publication. `n` is the retained study size, `matches` counts signed matches and `usable` counts those with a usable sample size. To list the 42 contributors, filter on `usable > 0`. |
| [schizophrenia_matches.csv](../inst/extdata/schizophrenia_matches.csv) | One row per matched feature and study (5,393). Records with a missing comparison size (281) remain visible for audit. The 5,112 remaining records enter the fit. |
| [schizophrenia_matches.rds](../inst/extdata/schizophrenia_matches.rds) | The same records with original numeric precision. This is the copy used by `zhu_example()`. |

### How to read a match

- `feature` identifies a target taxon in the Zhu dataset. `study` links to the publication table. `source_id` is the one-based row number in the original extraction export. A broader report can populate several target rows, so matches sharing a source ID represent the same reported finding.
- `reported_taxon` and `matched_rank` describe the published finding. Names were harmonised across taxonomies. The closest eligible match was retained, breaking ties by match priority and source order. `gap` measures the distance to the target. Direct matches have gap zero. Some named targets with CAG identifiers have an additional terminal level, so use the supplied distance rather than recreating it from the rank alone.
- `z` equals `-s * qnorm(p / 2)` for the two-sided p-value, with `s = 1` for higher abundance in schizophrenia and `s = -1` for higher abundance in controls. The `evidence` field distinguishes a numerical result (`numeric`), an upper bound used as the p-value (`upper_bound`), and a direction without a p-value (`direction_only`, assigned 0.05). Entirely unreported associations have no record.
- `n` is the comparison-specific sample size used in the weight. A study-wide size does not substitute for an unresolved comparison size. For PMID 38959253, the Clostridium and Megasphaera comparisons use the larger 59-person sample.
- The 5,112 contributing matches comprise 193 direct matches and 4,919 broader matches. These are feature–study cells, so their count exceeds the number of independently extracted findings.

## ZhuF_2020 and reference results

The target is the 2021-03-31 release of ZhuF_2020 relative abundances from `curatedMetagenomicData` (EH5944). All 480 taxa were retained without a prevalence filter. LinDA adjusted for age, gender, BMI, smoking, diastolic blood pressure and systolic blood pressure. The metadata column `dyastolic_p` follows the spelling in the source. Within each taxon, abundances were capped at the 97th percentile only when that percentile was positive. LinDA replaced zeros with half the smallest positive abundance before the centred log-ratio transformation.

| File | Contents |
| --- | --- |
| [zhu_taxa.csv](../inst/extdata/zhu_taxa.csv) | One row per taxon. `species` and `higher_taxa` identify each row. `detected` and `prevalence` give the count and fraction of nonzero observations. `log2FoldChange` is the adjusted schizophrenia–control contrast, `lfcSE` its standard error, `stat` the raw LinDA statistic, `pvalue` the two-sided p-value and `padj` its BH adjustment. |
| [zhu_reference.csv](../inst/extdata/zhu_reference.csv) | Archived primary results for comparison. `PC1` to `PC5` are the fitted scores, `pi0` is the estimated null probability after the 0.05 floor, `raw_clfdr` is the local FDR estimate before truncation, `rank` orders these estimates, and `selected_05`, `selected_10` and `selected_20` flag selections at the three nominal targets. |
| [data/zhu_full_precision.rds](data/zhu_full_precision.rds) | List of original `stat` values and a 480-by-5 `scores` matrix. The default analysis recomputes scores. |
| [data/linDA_permutations.rds](data/linDA_permutations.rds) | Matrix with 480 taxon rows and 9,999 joint Freedman–Lane permutations. Each column uses the same within-stratum residual permutation across taxa. No column represents a participant. |

The [CHAI script](run_chai.R) fits a Gaussian mixture to the five scores and observed statistic. When scoring each taxon it holds mixture memberships fixed and recomputes the moments without that taxon. For the 473 taxa with evidence it uses the conditional density. For the other seven it integrates over the scores to obtain the marginal density. The same choice applies to the 100 simulated draws used to estimate the null probability. Each taxon retains its own kernel-smoothed permutation null.

The script orders all 480 local FDR estimates together. It selects the largest eligible prefix whose mean is at most the nominal target, excluding individual estimates above one. Archived selection flags are used only to check the results. The [README](../README.md) gives commands for the primary analysis and the optional rebuild.
