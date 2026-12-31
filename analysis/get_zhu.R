# Run from the repository root: Rscript --vanilla analysis/get_zhu.R
# Use --offline if ExperimentHub already has EH5944 and its index cached.
# Install once with BiocManager::install("curatedMetagenomicData").
# Zhu et al. (2020), https://doi.org/10.1038/s41467-020-15457-9

get_zhu <- function(offline = FALSE) {
    if (!requireNamespace("curatedMetagenomicData", quietly = TRUE)) {
        stop('Install BiocManager, then run BiocManager::install("curatedMetagenomicData").',
             call. = FALSE)
    }
    version <- as.character(utils::packageVersion("curatedMetagenomicData"))
    message("curatedMetagenomicData ", version, " (reference version 3.19.0)")
    if (offline) ExperimentHub::setExperimentHubOption("LOCAL", TRUE)
    ExperimentHub::setExperimentHubOption("ASK", FALSE)

    # Pin the study, assay and release. The package aligns profiles to its tree.
    resource <- "2021-03-31.ZhuF_2020.relative_abundance"
    study <- tryCatch(
        curatedMetagenomicData::curatedMetagenomicData(
            pattern = "^2021-03-31[.]ZhuF_2020[.]relative_abundance$",
            dryrun = FALSE, counts = FALSE, rownames = "long"
        ),
        error = function(e) stop(
            "Could not load EH5944. Check the ExperimentHub connection or cache ",
            "and the installed curatedMetagenomicData version.\n",
            conditionMessage(e), call. = FALSE)
    )
    if (!identical(names(study), resource)) {
        stop("Expected exactly one resource: ", resource, call. = FALSE)
    }

    zhu <- study[[resource]]
    x <- SummarizedExperiment::assay(zhu, "relative_abundance")
    x <- x[grepl("[|]s__[^|]+$", rownames(x)), , drop = FALSE]
    rownames(x) <- sub("^.*[|]s__", "", rownames(x))
    md <- as.data.frame(SummarizedExperiment::colData(zhu))
    md$sample_id <- rownames(md)
    md <- md[, c("sample_id", setdiff(names(md), "sample_id")), drop = FALSE]

    # Keep all species. The source uses percentages, before LinDA normalisation.
    fields <- c("study_condition", "age", "gender", "BMI", "smoker",
                "dyastolic_p", "systolic_p")
    if (!identical(dim(x), c(480L, 171L)) || anyDuplicated(rownames(x)) ||
        anyDuplicated(md$sample_id) || !identical(colnames(x), md$sample_id) ||
        !all(is.finite(x)) || any(x < 0) || any(colSums(x) <= 0) ||
        !all(fields %in% names(md)) || !all(complete.cases(md[fields])) ||
        sum(md$study_condition == "control") != 81L ||
        sum(md$study_condition == "schizophrenia") != 90L) {
        stop("EH5944 does not match the reference cohort. Check the package ",
             "version, taxonomic tree and metadata before proceeding.", call. = FALSE)
    }

    out <- "local-only"
    if (!dir.exists(out) && !dir.create(out, mode = "0700")) {
        stop("Cannot create local-only/ in the current directory.", call. = FALSE)
    }
    paths <- file.path(out, c("ZhuF_2020_species_abundance.csv", "ZhuF_2020_metadata.csv"))
    if (any(file.exists(paths))) {
        stop("A ZhuF_2020 CSV already exists in local-only/. Move it before rerunning.",
             call. = FALSE)
    }
    utils::write.csv(data.frame(species = rownames(x), x, check.names = FALSE),
                     paths[1], row.names = FALSE)
    utils::write.csv(md, paths[2], row.names = FALSE)
    message("Saved 480 species and 171 samples (90 cases, 81 controls) in local-only/.")
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) && !identical(args, "--offline")) {
    stop("Usage: Rscript --vanilla analysis/get_zhu.R [--offline]", call. = FALSE)
}
get_zhu(offline = length(args) == 1L)
