.lit_ids <- function(x, label, unique_ids = FALSE) {
    if (!is.atomic(x) || !is.null(dim(x)) || anyNA(x))
        stop(label, " must contain nonmissing identifiers.")
    x <- as.character(x)
    if (any(!nzchar(trimws(x)))) stop(label, " contains an empty identifier.")
    if (unique_ids && (!length(x) || anyDuplicated(x)))
        stop(label, " must be a nonempty vector of distinct identifiers.")
    x
}

# Assemble one matrix entry per matched feature and study. The caller resolves
# overlapping cohorts and multiple reports before invoking this function.
literature_matrix <- function(reports, features = NULL, studies = NULL, lambda = 1) {
    if (!is.data.frame(reports) || anyDuplicated(names(reports)) ||
        !all(c("feature", "study", "z", "n") %in% names(reports)))
        stop("Supply a data frame with columns feature, study, z and n.")
    if (!is.numeric(lambda) || length(lambda) != 1L ||
        !is.finite(lambda) || lambda < 0)
        stop("lambda must be one nonnegative finite number.")
    f <- .lit_ids(reports[["feature"]], "feature")
    s <- .lit_ids(reports[["study"]], "study")
    if (is.null(features)) features <- unique(f)
    if (is.null(studies)) studies <- unique(s)
    features <- .lit_ids(features, "features", TRUE)
    studies <- .lit_ids(studies, "studies", TRUE)
    index <- cbind(match(f, features), match(s, studies))
    if (anyNA(index)) stop("All reports must match the supplied features and studies.")
    if (anyDuplicated(index, MARGIN = 1L))
        stop("Resolve duplicate feature-study pairs before building the matrix.")

    field <- function(name) {
        v <- reports[[name]]
        if (is.logical(v) && all(is.na(v))) v <- as.numeric(v)
        if (!is.numeric(v) || !is.null(dim(v)) ||
            any(is.infinite(v)) || any(is.nan(v)))
            stop(name, " must contain finite numbers or NA.")
        v
    }
    z <- field("z")
    n <- field("n")
    gap <- if ("gap" %in% names(reports)) field("gap") else rep(0, nrow(reports))
    if (any(n <= 0, na.rm = TRUE)) stop("Sample sizes must be positive or NA.")
    if (any(gap < 0, na.rm = TRUE)) stop("Rank gaps must be nonnegative or NA.")

    x <- matrix(NA_real_, length(features), length(studies),
                dimnames = list(features, studies))
    w <- x
    w[] <- 0
    ok <- !is.na(z) & !is.na(n) & !is.na(gap)
    ij <- index[ok, , drop = FALSE]
    x[ij] <- z[ok] / sqrt(n[ok])
    w[ij] <- n[ok] * exp(-lambda * gap[ok])
    if (any(!is.finite(x[ij])) || any(w[ij] == 0))
        stop("Numerical overflow or underflow. Check z, n, gap and lambda.")
    list(x = x, weights = w, supported = rowSums(w > 0) > 0,
         column_supported = colSums(w > 0) > 0)
}

zhu_example <- function(lambda = 1) {
    path <- function(name) system.file("extdata", name, package = "litWPCA",
                                       mustWork = TRUE)
    # The CSV companion is for inspection. Preserve the original doubles here.
    matches <- readRDS(path("schizophrenia_matches.rds"))
    studies <- utils::read.csv(path("schizophrenia_studies.csv"),
                               colClasses = c(study = "character"))
    taxa <- utils::read.csv(path("zhu_taxa.csv"))
    out <- literature_matrix(matches, taxa$species, studies$study, lambda)
    out$matches <- matches
    out$studies <- studies
    out$taxa <- taxa
    out$reference <- utils::read.csv(path("zhu_reference.csv"))
    out$audit <- utils::read.csv(path("cohort_audit.csv"),
                                 colClasses = c(pmid = "character"))
    out
}
