# The per-sample value columns of the proteomics results files. The long table the model writes holds `log2norm.*` (the
# values that were tested) and `raw.*`; every caller of the model passes it the same matrix twice, so `raw.*` repeated
# `log2norm.*`. The files the user gets carry instead the values after quality control and before normalisation, on the
# log2 scale, under `log2_before_normalisation.*` (owner decision S-3, G1-14). The stored tables are not changed.

#' Why a results file has no before-normalisation columns.
#' @noRd
PROT_DA_NO_BEFORE_REASON <- paste("The results files have no 'log2_before_normalisation' columns: the values before",
    "normalisation are not available for these results. To include them, run the analysis again from the imported data.")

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
    message("DABEFORE label before_null=", is.null(before), " id_column=", paste(id_column, collapse = ","), " names=", paste(utils::head(names(long), 4), collapse = ","))
    if (is.null(before) || !all(c("numerator", "denominator") %in% names(long)) || !id_column %in% names(long)) return(dropped)
    groups <- unique(as.character(c(long$numerator, long$denominator)))
    samples <- vapply(sub("^raw\\.", "", raw), function(name) {
        for (group in groups[endsWith(name, paste0(".", groups))]) {
            sample <- substr(name, 1L, nchar(name) - nchar(group) - 1L)
            if (sample %in% names(before$table)) return(sample)
        }
        NA_character_
    }, character(1L))
    rows <- match(as.character(long[[id_column]]), as.character(before$table[[before$id_column]]))
    message("DABEFORE match samples=", paste(utils::head(samples, 4), collapse = ","), " na=", sum(is.na(samples)), " rows_na=", sum(is.na(rows)), "/", length(rows))
    if (anyNA(samples) || anyNA(rows)) return(dropped)
    for (i in seq_along(raw)) long[[raw[[i]]]] <- before$table[[samples[[i]]]][rows]
    names(long)[match(raw, names(long))] <- sub("^raw\\.", "log2_before_normalisation.", raw)
    list(table = long, reason = NULL)
}

#' The name of the state the first normalisation step read, or NULL when the session holds none (a session adopted
#' from a file that kept only its final state).
#' @noRd
protDaStateBeforeNormalisation <- function(manager) {
    if (!inherits(manager, "DIAStateAdapter")) return(NULL)
    history <- diaStateHistory(manager)
    first <- which(history %in% c("protein_normalised", "normalized", "ruv_corrected"))
    if (!length(first) || first[[1L]] == 1L) return(NULL)
    history[[first[[1L]] - 1L]]
}

#' The protein table the first normalisation step of the session read.
#' @param manager The session owner.
#' @return `list(table, id_column)`, or NULL when the session holds no state before the normalisation.
#' @noRd
protDaBeforeNormalisation <- function(manager) {
    state <- protDaStateBeforeNormalisation(manager)
    message("DABEFORE class=", paste(class(manager), collapse = ","), " history=", paste(if (inherits(manager, "DIAStateAdapter")) diaStateHistory(manager), collapse = ","), " state=", state %||% "NULL")
    if (is.null(state)) return(NULL)
    tryCatch(withDIAStateScope(manager, function() {
        reference <- getDIAStateReference(manager, state)
        object <- readDIAExecutionComponents(manager, reference, fields = "protein_quant_table")
        message("DABEFORE read ", nrow(object@protein_quant_table), "x", paste(utils::head(names(object@protein_quant_table), 6), collapse = ","), " id=", paste(object@protein_id_column, collapse = ","))
        list(table = as.data.frame(object@protein_quant_table), id_column = object@protein_id_column)
    }), error = function(e) {
        logger::log_warn(paste("The protein table before normalisation could not be read:", conditionMessage(e)))
        message("DABEFORE error ", conditionMessage(e))
        NULL
    })
}

#' Log, and in the app show, why a results file has no before-normalisation columns; nothing when `reason` is NULL.
#' @noRd
noticeProtDaBeforeReason <- function(reason) {
    if (is.null(reason)) return(invisible(NULL))
    logger::log_warn(reason)
    if (!is.null(shiny::getDefaultReactiveDomain())) shiny::showNotification(reason, type = "warning", duration = NULL)
    invisible(NULL)
}
