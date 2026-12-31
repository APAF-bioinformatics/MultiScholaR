# The differential expression heat map (P-10): transcriptomics' values in the shared heat map
# (`daHeatmapProduct`, `renderProtDAHeatmapProduct`).

#' The words that say which values the RNA heat map draws (DRAFT wording for the owner).
#' @noRd
trxDaHeatmapValuesNote <- function() {
    paste("The heat map draws the normalised log2 counts per million (logCPM) after the RUV step: the table",
        "'ruv_normalised_log_values.tsv', or 'normalised_log_values.tsv' when no RUV was applied. When the normalisation",
        "removed no unwanted factor these are the TMM logCPM.",
        "They are for display: the test itself uses the read counts.")
}

#' The logCPM values of the chosen genes of a RUVs state (the matrix the publication writes to
#' `ruv_normalised_log_values.tsv`), with the state's design.
#' @param state The state's name or reference; the head when NULL.
#' @param ids The genes, in the order wanted.
#' @return `list(values, design, sample_id, group_id, corrected)`; `values` is genes by runs, `corrected` whether the RUV
#'   step removed unwanted factors from them.
#' @noRd
trxDaHeatmapValues <- function(manager, state, ids) {
    if (is.character(state)) state <- getWorkflowStateReference(manager, state)
    state <- state %||% getWorkflowStateReference(manager)
    meta <- readWorkflowOmicsMetadata(transcriptomicsDeclarationBinding, manager, state)
    values <- withWorkflowStateScope(manager, function() trxSavedMatrix(manager, trxStateRuvs(manager, state)$corrected))
    list(values = values[intersect(ids, rownames(values)), , drop = FALSE], design = as.data.frame(omicsApplyFigureLevels(meta$design_matrix, meta$slots$args$figure_levels)),
        sample_id = meta$slots$sample_id, group_id = meta$slots$group_id,
        corrected = any(startsWith(names(meta$design_matrix), "W_")))
}

#' The heat map of a comparison: the genes that pass the false discovery rate threshold, those with the largest fold
#' changes first. `da_results_list$read_source(ids)` gives their values (`trxDaHeatmapValues`).
#' @inheritParams generateProtDAHeatmap
#' @param selected_assay Unused: transcriptomics has one count table.
#' @return `list(plot, row_clusters, col_clusters)`, or NULL when there is nothing to draw.
#' @noRd
generateTrxDAHeatmap <- function(da_results_list, selected_contrast, selected_assay = NULL, top_n = 50,
    clustering_method = "ward.D2", distance_method = "euclidean", cluster_rows = TRUE, cluster_cols = TRUE,
    scale_data = "row", color_scheme = "RdBu", show_gene_names = FALSE, da_q_val_thresh = 0.05,
    tree_cut_method = "none", n_clusters = 4, cut_height = 10, min_cluster_size = 5) {
    long <- da_results_list$da_genes_long
    if (is.null(long) || is.null(selected_contrast)) return(NULL)
    if (is.null(top_n) || is.na(top_n)) top_n <- 50
    rows <- long[long$comparison == selected_contrast & !is.na(long$FDR) & long$FDR < as.double(da_q_val_thresh), ,
        drop = FALSE]
    if (!nrow(rows)) return(NULL)
    rows <- utils::head(rows[order(abs(rows$logFC), decreasing = TRUE), , drop = FALSE], top_n)
    source <- da_results_list$read_source(as.character(rows$GeneID))
    if (!nrow(source$values)) return(NULL)
    if ("GeneName" %in% names(rows)) rows$gene_names <- ifelse(nzchar(rows$GeneName), rows$GeneName, NA_character_)
    product <- daHeatmapProduct(source$values, rows, "GeneID", source$design, source$sample_id, source$group_id,
        selected_contrast, scale_data, distance_method, clustering_method, cluster_rows, cluster_cols, tree_cut_method,
        n_clusters, cut_height, min_cluster_size)
    renderProtDAHeatmapProduct(c(product, list(noun = "gene", values_name = "logCPM", row_title = "Genes",
        title_words = "differentially expressed genes:",
        title_note = if (isTRUE(source$corrected)) trxCorrectedNoteText)), color_scheme, show_gene_names, TRUE, scale_data)
}
