# KIT-093: the transcriptomics whole-number count policy. Counts are stored as double (as vroom reads them); only
# integer-valued, finite, non-negative values pass, and every sample must have a non-zero library.

#' Raise a classed transcriptomics refusal.
#' @param message The message.
#' @param class The specific class, followed by its parent classes.
#' @return Does not return.
#' @noRd
trxAbort <- function(message, class) {
    rlang::abort(message, class = class)
}

#' Validate transcriptomics counts against the whole-number policy.
#' Runs before any statistics: in the class validity and at the entry of every kernel that takes a count matrix.
#' Callable on its own so that an import can show the refusal by class.
#' @param counts A numeric genes-by-samples matrix (or a data frame of numeric sample columns).
#' @return `counts`, unchanged, when it passes. Otherwise a classed error inheriting `trx_counts_invalid`:
#'   `trx_counts_na` (NA or NaN), `trx_counts_nonfinite` (`Inf`, `-Inf`), `trx_counts_negative`,
#'   `trx_counts_fractional` (not whole) or `trx_counts_zero_library` (a sample summing to zero).
#' @noRd
validateTrxCounts <- function(counts) {
    x <- as.matrix(counts)
    refuse <- function(fault, what, cells, then = "") {
        at <- arrayInd(which(cells)[[1L]], dim(x))
        trxAbort(paste0(sprintf("%s count (%d cell(s); first: gene %s, sample %s)", what, sum(cells),
            rownames(x)[at[[1L]]] %||% at[[1L]], colnames(x)[at[[2L]]] %||% at[[2L]]), then),
            c(fault, "trx_counts_invalid", "trx_error"))
    }
    if (!is.numeric(x)) trxAbort("counts must be numeric", c("trx_counts_invalid", "trx_error"))
    if (anyNA(x)) refuse("trx_counts_na", "NA or NaN", is.na(x))
    if (any(is.infinite(x))) refuse("trx_counts_nonfinite", "non-finite", is.infinite(x))
    if (any(x < 0)) refuse("trx_counts_negative", "negative", x < 0)
    if (any(x != round(x))) {
        refuse("trx_counts_fractional", "non-whole", x != round(x), paste(". Estimated counts (for example from Salmon,",
            "RSEM or kallisto) and TPM, FPKM or CPM values are not accepted and are not rounded: import a table of",
            "whole-number read counts"))
    }
    empty <- colSums(x) == 0
    if (any(empty)) {
        trxAbort(sprintf("sample(s) with a zero library: %s", paste(colnames(x)[empty] %||% which(empty), collapse = ", ")),
            c("trx_counts_zero_library", "trx_counts_invalid", "trx_error"))
    }
    counts
}

# KIT-102 W2: the transcriptomics import's preview and count check, moved into the core from the
# import section of mod_transcriptomics.R (:82-111 at c1041c56). The import itself is
# `importOmicsTables()` (utils_workflow_omics_import.R) with `checkTrxImportCounts` as its `check`
# (`omicGuiConfig("transcriptomics")$import`).

#' The import's preview of a count table, in `previewOmicsImport()`'s shape: read as the notebook reads
#' it (vroom), the id column proposed (`GeneID` when present) and the name column (`GeneName`, else the first
#' other column that holds text; none when there is no such column, G1-10), every other column a sample
#' except the known non-sample columns (`omicsNonSampleColumns()`).
#' @param path The count table.
#' @param import The omic's `config$import`; not used (the count table has one format and reader).
#' @noRd
previewTrxCountsImport <- function(path, import = NULL, format = NULL) {
    path <- omicsImportAsText(path)
    layout <- omicsImportTextLayout(path)
    # KIT-237 R2: read in full (altrep = FALSE); a lazy read keeps the file mapped, and Windows then refuses to
    # overwrite or delete it while the session holds the table. The values are the same.
    # A file that is not UTF-8 needs its separator given: vroom cannot guess it then.
    # `vroom` finds the separator itself (also spaces), except where it cannot or may be misled by decimal commas.
    delim <- if (layout$encoding != "UTF-8") layout$delim %||% " " else if (layout$scan$comma) layout$delim
    decimal <- omicsImportDecimalMark(path, layout$delim, layout, "counts")
    data <- tryCatch(vroom::vroom(path, delim = delim,
        show_col_types = FALSE, progress = FALSE, altrep = FALSE,
        col_types = omicsImportColumnTypes(path, delim %||% layout$delim, 0L, layout$encoding,
            c(decimal$grouped, decimal$unread)),
        locale = omicsImportLocale(layout$encoding, decimal$mark)),
        error = \(e) if (is.null(layout$delim)) omicsImportOneColumnAbort() else
            omicsImportAbort("The file could not be read as a table.", "omics_import_unreadable"))
    # KIT-410: a count column the first rows left empty is read again, so the refusal counts only its blank cells.
    data <- recoverSparseNumericColumns(data, path, decimal = decimal$mark)
    data <- omicsImportUngroup(data, decimal$grouped)
    # The reader's lazy problems pointer is not a value the session can hold by reference.
    attr(data, "problems") <- NULL
    headers <- names(data)
    if (length(headers) < 2L) omicsImportOneColumnAbort()
    id <- proposeTrxGeneIdColumn(data)
    name <- proposeTrxGeneNameColumn(data, id)
    others <- setdiff(headers, c(id, name))
    result <- list(data = data, sample_columns = others[!omicsCountNonSample(data, others)])
    notes <- omicsImportCheckNumbers(data, path, delim %||% layout$delim, layout, "counts", decimal)
    if (nrow(notes)) result$number_notes <- notes
    if (length(decimal$marks)) result$number_marks <- decimal$marks
    list(headers = headers, detected_format = "trx_counts", format_confidence = 1,
        import_result = result,
        assay_data = data,
        updates = list(id = list(choices = headers, selected = id),
            annotation = list(choices = c("(None)" = "", headers), selected = name),
            is_pattern = NULL))
}

#' The gene-ID column to propose: `GeneID`, else the first column. A first column that only numbers the rows (by its
#' name and its values) gives way to a gene-ID column further on, else to the next column when that holds text.
#' @noRd
proposeTrxGeneIdColumn <- function(data) {
    headers <- names(data)
    if ("GeneID" %in% headers) return("GeneID")
    names <- tolower(trimws(sub("\\.\\.\\.[0-9]+$", "", headers)))
    # A first column called X, No or n that numbers the rows is not the gene ID where a gene-ID column follows.
    ordinal <- length(omicsOrdinalColumn(data)) > 0L
    if (!ordinal && !(omicsRowNumberColumns(data)[[1L]] && names[[1L]] %in% OMICS_ROW_NUMBER_NAMES)) return(headers[[1L]])
    gene <- headers[names %in% OMICS_GENE_ID_NAMES]
    if (!length(gene) && ordinal) gene <- headers[names %in% OMICS_ENSEMBL_ID_NAMES]
    if (length(gene)) return(gene[[1L]])
    if (trxColumnHoldsText(data[[2L]])) headers[[2L]] else headers[[1L]]
}

#' The gene-name column to propose: a column with a usual gene-name spelling, else the first other column that holds
#' text and is not a known non-sample column, else another gene-ID column; `""` when there is none (a column of counts
#' is a sample, G1-10).
#' @noRd
proposeTrxGeneNameColumn <- function(data, id) {
    others <- setdiff(names(data), id)
    rank <- match(tolower(trimws(others)), OMICS_GENE_NAME_SPELLINGS)
    if (any(!is.na(rank))) return(others[[which.min(rank)]])
    for (column in others[!omicsNonSampleColumns(others, "counts")]) {
        if (trxColumnHoldsText(data[[column]])) return(column)
    }
    # A second gene-ID column is kept as the names: left without a role it would not be saved with the counts.
    gene <- others[tolower(others) %in% OMICS_GENE_ID_NAMES]
    if (length(gene)) gene[[1L]] else ""
}

#' Whether fewer than half of a column's filled cells are numbers.
#' @noRd
trxColumnHoldsText <- function(values) {
    filled <- values[!is.na(values) & nzchar(trimws(as.character(values)))]
    length(filled) > 0L && !is.numeric(values) && mean(omicsImportNumberCells(gsub("(?<=[0-9])[ '\u00a0\u2009\u202f\u2019](?=[0-9]{3})", "",
        filled, perl = TRUE))) < 0.5
}

#' KIT-093's count policy at import on every column but the id and name columns: the `check` plugin of
#' the transcriptomics import. A refusal keeps KIT-093's class and names it in its message, which the
#' tab shows.
#' @param assayList The assembled assays (one count table).
#' @return `assayList`, invisibly and unchanged, when it passes.
#' @noRd
checkTrxImportCounts <- function(assayList, idCol, annotationCol) {
    table <- assayList[[1L]]
    if (!omicsImportScalarString(annotationCol)) {
        trxAbort("a gene name column is required (trx_counts_invalid)", c("trx_counts_invalid", "trx_error"))
    }
    absent <- setdiff(c(idCol, annotationCol), names(table))
    if (length(absent)) {
        trxAbort(sprintf("the count table lacks the column(s) %s (trx_counts_invalid)", paste(absent, collapse = ", ")),
            c("trx_counts_invalid", "trx_error"))
    }
    withCallingHandlers(validateTrxCounts(as.data.frame(table)[setdiff(names(table), c(idCol, annotationCol))]),
        trx_counts_invalid = \(error) trxAbort(sprintf("%s (%s)", conditionMessage(error), class(error)[[1L]]),
            setdiff(class(error), c("rlang_error", "error", "condition"))))
    invisible(assayList)
}
