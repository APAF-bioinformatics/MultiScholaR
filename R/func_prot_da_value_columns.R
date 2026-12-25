# The per-sample value columns of the proteomics results files. The long table the model writes holds `log2norm.*` (the
# values that were tested) and `raw.*`; every caller of the model passes it the same matrix twice, so `raw.*` repeated
# `log2norm.*`. The files the user gets carry instead the values after quality control and before normalisation, on the
# log2 scale, under `log2_before_normalisation.*` (owner decision S-3, G1-14). The stored tables are not changed.

#' Why a results file has no before-normalisation columns.
#' @noRd
PROT_DA_NO_BEFORE_REASON <- paste("The results files have no 'log2_before_normalisation' columns: the values before",
    "normalisation are not available for these results. To include them, run the analysis again from the imported data.")

#' The empty `raw.*` columns with which a table of unequal groups is padded: a number and a side, no sample.
#' @noRd
isDaRawPadding <- function(columns) grepl("^raw\\.[0-9]+\\.(left|right)$", columns)

#' Replace the `raw.*` columns of a long results table by the values before normalisation, matched by protein and sample.
#' @param long The long results table.
#' @param before `list(table, id_column)`: the protein table before normalisation, or NULL when it is not available.
#' @param id_column The protein identifier column of `long`.
#' @return `list(table, reason)`; without values the `raw.*` columns are left out and `reason` says so (NULL otherwise).
#' @noRd
labelProtDaBeforeColumns <- function(long, before = NULL, id_column = NULL) {
    raw <- grep("^raw\\.", names(long), value = TRUE)
    if (!length(raw)) return(list(table = long, reason = NULL))
    dropped <- list(table = long[, setdiff(names(long), raw), drop = FALSE], reason = PROT_DA_NO_BEFORE_REASON)
    if (is.null(before) || !all(c("numerator", "denominator") %in% names(long)) || !id_column %in% names(long)) return(dropped)
    groups <- unique(as.character(c(long$numerator, long$denominator)))
    samples <- vapply(sub("^raw\\.", "", raw), function(name) {
        for (group in groups[endsWith(name, paste0(".", groups))]) {
            sample <- substr(name, 1L, nchar(name) - nchar(group) - 1L)
            if (sample %in% names(before$table)) return(sample)
        }
        NA_character_
    }, character(1L))
    # With unequal groups the model's table pads the smaller group with empty columns (`raw.4.right`), which belong to no
    # sample: they are left out. Any other column that matches no sample is a real mismatch.
    padding <- is.na(samples) & vapply(raw, function(name) all(is.na(long[[name]])), logical(1L))
    long <- long[, setdiff(names(long), raw[padding]), drop = FALSE]
    raw <- raw[!padding]
    samples <- samples[!padding]
    # an older project's identifiers can be numbers on one side: 100000 is not to be compared as "1e+05"
    rows <- match(as.character(omicsIdsAsText(long[[id_column]])), as.character(omicsIdsAsText(before$table[[before$id_column]])))
    if (anyNA(samples) || anyNA(rows)) return(dropped)
    for (i in seq_along(raw)) long[[raw[[i]]]] <- before$table[[samples[[i]]]][rows]
    names(long)[match(raw, names(long))] <- sub("^raw\\.", "log2_before_normalisation.", raw)
    list(table = long, reason = NULL)
}

#' The name of the state the first normalisation step read, or NULL when the session holds none (a session adopted
#' from a file that kept only its final state). A limpa run without the between-sample step has no such step: the protein
#' table it quantified and filtered is the one.
#' @noRd
protDaStateBeforeNormalisation <- function(manager) {
    if (!inherits(manager, "DIAStateAdapter")) return(NULL)
    history <- diaStateHistory(manager)
    first <- which(history %in% c("protein_normalised", "normalized", "ruv_corrected"))
    # limpa without the between-sample step: nothing was normalised, so the values before normalisation are those of the
    # last protein table made before the sample filters' end.
    unnormalised <- history[history %in% c("protein_dpc_quant", "peptide_count_filtered")]
    if (!length(first) && "protein_dpc_quant" %in% unnormalised) return(unnormalised[[length(unnormalised)]])
    if (!length(first) || first[[1L]] == 1L) return(NULL)
    history[[first[[1L]] - 1L]]
}

#' The protein table the first normalisation step of the session read.
#' @param manager The session owner.
#' @return `list(table, id_column)`, or NULL when the session holds no state before the normalisation.
#' @noRd
protDaBeforeNormalisation <- function(manager) {
    state <- protDaStateBeforeNormalisation(manager)
    if (is.null(state)) return(NULL)
    tryCatch(withDIAStateScope(manager, function() {
        reference <- getDIAStateReference(manager, state)
        # the design matrix too: the object is not valid without the samples its table holds
        object <- readDIAExecutionComponents(manager, reference, fields = c("protein_quant_table", "design_matrix"))
        list(table = as.data.frame(object@protein_quant_table), id_column = object@protein_id_column)
    }), error = function(e) {
        logger::log_warn(paste("The protein table before normalisation could not be read:", conditionMessage(e)))
        NULL
    })
}

#' Log, and in the app show, why a results file has no before-normalisation columns; nothing when `reason` is NULL.
#' @noRd
noticeProtDaBeforeReason <- function(reason) {
    if (is.null(reason)) return(invisible(NULL))
    logger::log_warn(reason)
    if (!is.null(shiny::getDefaultReactiveDomain())) shiny::showNotification(reason, id = "da_before_reason", type = "warning", duration = NULL)
    invisible(NULL)
}
