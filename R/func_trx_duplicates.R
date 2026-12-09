# KIT-341 (VAL-834): duplicate gene IDs in the transcriptomics count table. Where a gene ID is on more than one row, the
# row with the highest mean count across the design's samples is kept (the first of equal rows); the other rows leave.
# The shared duplicates tab detects and resolves them (`omic_qc_duplicates`).

#' The count table's name (`counts` when the list is unnamed).
#' @noRd
trxCountTableName <- function(object) {
    name <- names(object@count_data)[1L]
    if (is.null(name) || is.na(name) || !nzchar(name)) "counts" else name
}

#' Resolve duplicate gene IDs: keep, for each ID, the row with the highest mean count over the design's samples.
#' @param object A `TranscriptomicsAssayData`.
#' @return `list(object, stats)`; `stats` holds `original`, `resolved` and `removed` row counts under the table's name.
#' @noRd
trxResolveDuplicateGenes <- function(object) {
    table <- object@count_data[[1L]]
    ids <- as.character(table[[object@gene_id_column]])
    before <- nrow(table)
    if (anyDuplicated(ids)) {
        samples <- intersect(as.character(object@design_matrix[[object@sample_id]]), names(table))
        mean_count <- rowMeans(as.matrix(as.data.frame(table)[, samples, drop = FALSE]))
        ranked <- order(-mean_count, seq_len(before))
        kept <- sort(ranked[!duplicated(ids[ranked])])
        table <- table[kept, , drop = FALSE]
        rownames(table) <- NULL
        object@count_data[[1L]] <- table
    }
    list(object = object, stats = stats::setNames(list(list(original = before, resolved = nrow(table), removed = before - nrow(table))),
        trxCountTableName(object)))
}

#' The duplicate-resolution step of the transcriptomics route: whole matrix, no parameter.
#' @noRd
trxDuplicateResolutionOperation <- function(binding) {
    newOmicsOperation(binding, "trx_duplicate_resolution", "whole_matrix", parameters = character(),
        product_type = "trx.duplicate_resolution_result",
        kernel = function(object, parameters, store) {
            resolved <- trxResolveDuplicateGenes(object)
            list(final = store$checkpoint(resolved$object, "trx-duplicates-resolved"), stats = resolved$stats)
        })
}

#' The duplicate gene IDs of a count table's ID column, in `findDuplicateFeatureIDs`' shape (a table of the IDs and their
#' number of rows, per assay; NULL when there is none).
#' @param ids The gene IDs, one per row.
#' @param id_column The ID column's name.
#' @param assay The table's name.
#' @noRd
trxDuplicateGeneTable <- function(ids, id_column, assay = "counts") {
    ids <- as.character(ids)
    repeated <- ids[duplicated(ids)]
    found <- NULL
    if (length(repeated)) {
        counts <- table(ids[ids %in% repeated])
        found <- data.frame(id = names(counts), count = as.integer(counts), stringsAsFactors = FALSE)
        names(found)[[1L]] <- id_column
    }
    stats::setNames(list(found), assay)
}

#' Duplicate gene IDs of a transcriptomics object.
#' @noRd
findTrxDuplicateGeneIDs <- function(theObject) {
    trxDuplicateGeneTable(theObject@count_data[[1L]][[theObject@gene_id_column]], theObject@gene_id_column,
        trxCountTableName(theObject))
}

#' Detect duplicate gene IDs in the head state, reading the ID column only (the binding's `detect_duplicates`).
#' @return `list(duplicates, total)` as `detectWorkflowOmicsDuplicates`.
#' @noRd
trxDetectDuplicates <- function(binding, manager) {
    shiny::req(manager)
    reference <- getWorkflowStateReference(manager)
    shiny::req(reference)
    duplicates <- withWorkflowStateScope(manager, function() {
        id_column <- trxReadTemplate(manager, reference)@gene_id_column
        ids <- omicsVisitAssays(binding, manager, reference, function(assay, scope) omicsReadRows(scope, id_column)[[id_column]])
        found <- lapply(names(ids), function(assay) trxDuplicateGeneTable(ids[[assay]], id_column, assay)[[1L]])
        stats::setNames(found, names(ids))
    })
    list(duplicates = duplicates, total = sum(vapply(duplicates, function(table) if (is.null(table)) 0L else nrow(table), integer(1))))
}
