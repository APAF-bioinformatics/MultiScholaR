# KIT-093: the notebook's expression filter (dev/distributable/plans/transcriptomics_workflow.rmd:166-175) as a kernel.
# The edgeR calls are the notebook's, unchanged.

#' The notebook's expression filter.
#' @param counts Numeric genes-by-runs count matrix in design order (whole numbers; checked).
#' @param group The design's group factor, in the same order.
#' @param protected Gene IDs exempt from the `filterByExpr` mask (KIT-312: the user's supplied RUV controls); the
#'   zero-variance rule still applies to them. Empty (the default): the filter as before.
#' @return A list: `effective_lib_size` (lib.size x TMM norm.factors of the unfiltered counts, the sizes
#'   `filterByExpr.DGEList` uses), `min_sample_size` and `median_lib_size` (as `filterByExpr.default` computes them,
#'   recorded for a partitioned variant; the mask always comes from the edgeR call), `keep_expr` (the
#'   `edgeR::filterByExpr` mask), `keep_var` (the zero-variance mask on the expression-filtered counts) and
#'   `filtered_counts`. Refuses `trx_filter_empty` when no gene survives.
#' @noRd
trxExpressionFilter <- function(counts, group, protected = character(), excluded = rep(FALSE, ncol(counts))) {
    validateTrxCounts(counts)
    requireOptionalPackage("edgeR", "the transcriptomics expression filter")
    dge_raw <- edgeR::DGEList(counts = counts, group = group)
    dge_raw <- edgeR::calcNormFactors(dge_raw, method = "TMM")
    effective <- dge_raw$samples$lib.size * dge_raw$samples$norm.factors
    # VAL-1253: pooled and QC samples are not counted by the filter's decision (they keep their TMM factors).
    statistics <- list(effective_lib_size = effective,
        min_sample_size = trxFilterMinSampleSize(group[!excluded]),
        median_lib_size = stats::median(if (omicsPooledInThreshold()) effective else effective[!excluded]))
    keep_expr <- if (any(excluded)) trxFilterKeepCounted(counts, excluded, effective, statistics) else
        edgeR::filterByExpr(dge_raw, group = group)
    rescued_expr <- NULL
    if (length(protected)) {
        rescued_expr <- rownames(counts) %in% protected & !keep_expr
        keep_expr <- keep_expr | rownames(counts) %in% protected
    }
    # drop = FALSE: a single surviving gene stays a matrix (the notebook would fail there); identical otherwise.
    filtered <- counts[keep_expr, , drop = FALSE]
    gene_vars <- apply(filtered[, !excluded, drop = FALSE], 1, stats::var)
    keep_var <- gene_vars > 0
    filtered <- filtered[keep_var, , drop = FALSE]
    if (!length(keep_var) || !any(keep_var)) {
        trxAbort("no gene survives the expression and zero-variance filters", c("trx_filter_empty", "trx_error"))
    }
    # KIT-312: `rescued_expr` (the controls the mask would have removed) is present for a run with a list only.
    c(statistics, list(keep_expr = keep_expr, keep_var = keep_var, filtered_counts = filtered),
        if (!is.null(rescued_expr)) list(rescued_expr = rescued_expr))
}

#' filterByExpr.default's minimum group size, by edgeR's own rule and defaults (large.n, min.prop).
#' @noRd
trxFilterMinSampleSize <- function(group) {
    f <- formals(utils::getS3method("filterByExpr", "default", envir = asNamespace("edgeR")))
    n <- tabulate(as.factor(group))
    m <- min(n[n > 0L])
    if (m > f$large.n) m <- f$large.n + (m - f$large.n) * f$min.prop
    m
}

#' `filterByExpr`'s rule (its defaults) on the counted samples only (VAL-1253: not the pooled or QC ones): a gene is kept
#' when its CPM, on the effective library sizes, reaches 10 counts at the median library size in at least the minimum
#' group size of samples, and it has at least 15 counts in all.
#' @param statistics `min_sample_size` and `median_lib_size`.
#' @noRd
trxFilterKeepCounted <- function(counts, excluded, effective, statistics) {
    counted <- counts[, !excluded, drop = FALSE]
    cpm <- edgeR::cpm(counted, lib.size = effective[!excluded])
    rowSums(cpm >= 10 / statistics$median_lib_size * 1e6) >= statistics$min_sample_size - 1e-14 &
        rowSums(counted) >= 15 - 1e-14
}
