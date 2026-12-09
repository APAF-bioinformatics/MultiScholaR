# KIT-093: the statistics behind the notebook's PCA and RLE diagnostics (dev/distributable/plans/
# transcriptomics_workflow.rmd:441-498, 731-732), for the raw, TMM, RUVs and post-RUVIII stages. PCA is stats::prcomp with
# the notebook's defaults (count data are complete, so never pcaWithMissing).

#' PCA statistics of one stage (rmd:472-484).
#' @param mat A genes-by-runs expression matrix.
#' @param design The validated design (joined by `Run`).
#' @return A list: `pca_scores` (the scores of every PC with the design, the notebook's plotted data), `pca_variance`
#'   (every PC's variance fraction, `var` of the plotted scores over their sum, unrounded) and `pca_axis_labels` (the
#'   notebook's labels from `summary(prcomp)`).
#' @noRd
trxPcaStats <- function(mat, design) {
    pca_res <- stats::prcomp(t(mat))
    var_explained <- summary(pca_res)$importance[2, ] * 100
    pca_df <- as.data.frame(pca_res$x) |>
        tibble::rownames_to_column("Run") |>
        dplyr::left_join(design, by = "Run")
    scores <- as.matrix(pca_df[grepl("^PC[0-9]+$", names(pca_df))])
    v <- apply(scores, 2L, stats::var)
    list(pca_scores = pca_df, pca_variance = v / sum(v),
        pca_axis_labels = c(x = sprintf("PC1 (%.2f%%)", var_explained[1]), y = sprintf("PC2 (%.2f%%)", var_explained[2])))
}

#' RLE statistics of one stage (rmd:441-461).
#' @param mat A genes-by-runs expression matrix.
#' @param design The validated design (joined by `Run`).
#' @return A list: `rle_matrix` (the gene-median-centred matrix in long form with the design, the notebook's plotted
#'   data), `rle_whiskers` (per-run quartiles and 1.5 IQR whiskers) and `rle_ylim` (the plot's y limits: the whisker
#'   range plus 5% each side).
#' @noRd
trxRleStats <- function(mat, design) {
    gene_medians <- apply(mat, 1, stats::median)
    rle_matrix <- sweep(mat, 1, gene_medians, "-")
    rle_long <- as.data.frame(rle_matrix) |>
        tibble::rownames_to_column("gene") |>
        tidyr::pivot_longer(cols = !dplyr::all_of("gene"), names_to = "Run", values_to = "rle_value") |>
        dplyr::left_join(design, by = "Run")
    q1 <- tapply(rle_long$rle_value, rle_long$Run, stats::quantile, 0.25, na.rm = TRUE)
    q3 <- tapply(rle_long$rle_value, rle_long$Run, stats::quantile, 0.75, na.rm = TRUE)
    whiskers <- data.frame(Run = names(q1), q1 = unname(q1), q3 = unname(q3), iqr = unname(q3 - q1),
        upper_whisker = unname(q3 + 1.5 * (q3 - q1)), lower_whisker = unname(q1 - 1.5 * (q3 - q1)))
    ylim_vals <- c(min(whiskers$lower_whisker), max(whiskers$upper_whisker))
    buffer <- (ylim_vals[2] - ylim_vals[1]) * 0.05
    list(rle_matrix = rle_long, rle_whiskers = whiskers, rle_ylim = c(ylim_vals[1] - buffer, ylim_vals[2] + buffer))
}

# KIT-104 W2: the expression-filter sub-tab's statistics, text, table and figure, moved unchanged with their names from
# R/mod_trx_qc_filter.R (:29-65) for the QC core and the trx configuration (`filtering_figure`). They are defined there
# too until KIT-104 W6 deletes the module copies (KIT-103 W2's precedent for the trx design functions).

#' The raw-logCPM PCA and RLE statistics of a state (the `trx_qc_figures` operation's stage `raw`, in process).
#' @noRd
trxQcRawStats <- function(object) {
    x <- trxAssayInputs(object)
    design <- trxFigureDesign(x)
    raw <- trxTmmLogCpm(x$counts, x$design$group)$log_cpm_raw
    list(pca = trxPcaStats(raw, design), rle = trxRleStats(raw, design))
}

#' The filter's result text: the genes at each step, the zero-variance step named.
#' @noRd
trxQcFilterText <- function(counts) {
    # KIT-341 (UX-T08), DRAFT wording for the owner: the lasting result in plain numbers.
    count <- function(x) format(x, big.mark = ",", trim = TRUE)
    kept <- sprintf("Kept %s of %s genes (%s removed: %s too low to test, %s with the same value in every sample).",
        count(counts$after_zero_variance), count(counts$before), count(counts$before - counts$after_zero_variance),
        count(counts$before - counts$after_filter_by_expr), count(counts$after_filter_by_expr - counts$after_zero_variance))
    paste("Expression Filter Applied", "=========================", kept, "", "Genes with too few counts removed (edgeR expression filter, library sizes scaled), then genes with the same count in every sample removed",
        "", sprintf("Genes before filtering: %d", counts$before), sprintf("After the low-count filter: %d", counts$after_filter_by_expr),
        sprintf("After removing genes with the same count in every sample: %d", counts$after_zero_variance), "", "Step saved: expression filter.", sep = "\n")
}

#' The per-run metrics table: library size and genes detected.
#' @noRd
trxQcMetricsTable <- function(metrics) {
    data.frame(Run = names(metrics$library_size), `Library size` = unname(metrics$library_size),
        `Genes detected` = unname(metrics$detected_genes), check.names = FALSE, stringsAsFactors = FALSE)
}

#' The filtering progress figure from the counts and the metrics: the genes at each step (when given), and per run the
#' library size and the genes detected.
#' @return A ggplot.
#' @noRd
trxQcFilteringFigure <- function(counts, metrics) {
    panel <- function(name, x, value) data.frame(panel = name, x = x, value = as.numeric(value), stringsAsFactors = FALSE)
    rows <- rbind(if (!is.null(counts)) panel("Genes retained by step", c("Before", "Low-count filter", "Same count in every sample"), unlist(counts)),
        panel("Library size per run", names(metrics$library_size), metrics$library_size),
        panel("Genes detected per run", names(metrics$detected_genes), metrics$detected_genes))
    rows$x <- factor(rows$x, levels = unique(rows$x))
    rows$panel <- factor(rows$panel, levels = unique(rows$panel))
    ggplot2::ggplot(rows, ggplot2::aes(x = .data$x, y = .data$value)) + ggplot2::geom_col(fill = "steelblue") +
        ggplot2::facet_wrap(ggplot2::vars(.data$panel), scales = "free", ncol = 1) + ggplot2::labs(x = NULL, y = NULL) +
        ggplot2::theme_bw() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

