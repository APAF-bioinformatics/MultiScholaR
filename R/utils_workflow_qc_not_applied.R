# G1-32 (owner decision S-8): no later step is refused; every quality-control step that was not applied is named at the
# end of quality control and in the report.

#' The quality-control steps of a route, in the order of its tabs: the tab's words, named by the state the step saves.
#' @param omic `proteomics`, `lipidomics`, `metabolomics` or `transcriptomics`. @param route The proteomics route.
#' @return A named character vector (state = title); empty for any other omic.
#' @noRd
qcStepTitles <- function(omic, route = NULL) {
    shared <- function(prefix) stats::setNames(c("Intensity Filter", "Duplicate Resolution"),
        paste0(prefix, c("_intensity_filtered", "_duplicates_resolved")))
    if (identical(omic, "lipidomics")) return(shared("lipid"))
    if (identical(omic, "metabolomics")) return(shared("metab"))
    if (identical(omic, "transcriptomics")) return(c(trx_duplicates_resolved = "Duplicate Genes",
        trx_expression_filtered = "Expression Filter"))
    if (!identical(omic, "proteomics")) return(character())
    protein <- c(protein_accession_cleaned = "Accession Cleanup", protein_intensity_filtered = "Protein Intensity Filter",
        duplicates_removed = "Duplicate Removal", protein_replicate_filtered = "Protein Replicate Filter")
    switch(toupper(as.character(route %||% "")[[1L]]),
        DIA = c(qvalue_filtered = "Q-Value Filter", protein_peptide_filtered = "Protein Evidence",
            precursor_rollup = "Precursor Rollup", intensity_filtered = "Intensity Filter",
            sample_filtered = "Sample Quality", replicate_filtered = "Replicate Filter", imputed = "Imputation",
            protein_s4_created = "IQ Protein Rollup", protein),
        DIA_LIMPA = c(qvalue_filtered = "Q-Value Filter", precursor_rollup = "Precursor Rollup", log2_matrix = "Log2 Matrix",
            peptide_accession_cleaned = "Peptide Accession Cleanup", protein_dpc_quant = "DPC Quantification",
            protein_normalised = "Between-Sample Normalisation", peptide_count_filtered = "Peptide Count Filter"),
        TMT = , LFQ = protein, character())
}

#' The titles of the steps of the route that the history does not hold, or that were skipped.
#' @param history State names. @inheritParams qcStepTitles
#' @param skipped State names of steps that were committed without being applied (`qcSkippedSteps()`).
#' @return A character vector.
#' @noRd
qcStepsNotApplied <- function(history, omic, route = NULL, skipped = character()) {
    titles <- qcStepTitles(omic, route)
    unname(titles[!names(titles) %in% setdiff(as.character(unlist(history)), skipped)])
}

#' The states of the history whose step was skipped: today the imputation, which commits its state either way.
#' @param manager The session's state owner.
#' @return "imputed" or an empty vector; a state that cannot be read counts as applied.
#' @noRd
qcSkippedSteps <- function(manager) {
    status <- tryCatch({
        if (!"imputed" %in% as.character(unlist(manager$getHistory()))) return(character())
        readWorkflowStateMetadata(manager, getWorkflowStateReference(manager, "imputed"))$config$imputation_summary$status
    }, error = function(e) NULL)
    if (identical(status, "skipped")) "imputed" else character()
}

#' `Not applied in this analysis: <steps>.`, or NULL when every step was applied.
#' @inheritParams qcStepsNotApplied
#' @noRd
qcNotAppliedSentence <- function(history, omic, route = NULL, skipped = character()) {
    missing <- qcStepsNotApplied(history, omic, route, skipped)
    if (length(missing)) sprintf("Not applied in this analysis: %s.", paste(missing, collapse = ", "))
}

#' The sentence that ends proteomics quality control, with the steps left out named.
#' @param manager The session's state owner. @param count Proteins that remain. @param current The state of the step
#'   that ends quality control, which is not in the history yet.
#' @return One string.
#' @noRd
qcProteinCompleteSentence <- function(manager, count, current) {
    history <- tryCatch(c(unlist(manager$.context$snapshot$state_history), current), error = function(e) NULL)
    missing <- if (!is.null(history)) qcNotAppliedSentence(history, "proteomics",
        tryCatch(manager$workflow_type, error = function(e) NULL), qcSkippedSteps(manager))
    paste(c(sprintf("Quality control is complete: %d proteins remain.", count), missing,
        "Next: open the Normalisation tab."), collapse = " ")
}

#' The report's sentence on the quality-control steps, from the analysis record beside the study parameters. A record
#' that is absent or unreadable gives no sentence.
#' @param record_path Path of `analysis_record.json`.
#' @param only States the list is limited to: a template whose method sentences already say of the other steps that
#'   they were not applied names each step once. NULL lists every step.
#' @return One string, empty when there is nothing to say.
#' @noRd
qcStepsReportSentence <- function(record_path, only = NULL) {
    record <- tryCatch(jsonlite::read_json(record_path, simplifyVector = FALSE), error = function(e) NULL, warning = function(w) NULL)
    if (is.null(record)) return("")
    history <- vapply(record$steps, \(step) as.character(step$state %||% ""), character(1))
    skipped <- history[vapply(record$steps, \(step) isTRUE(unlist(step$outcomes$skipped)), logical(1))]
    skipped <- intersect(skipped, "imputed")
    history <- history[!history %in% skipped]
    if (!is.null(only)) history <- c(history, setdiff(names(qcStepTitles(record$omic_type %||% "", record$workflow)), only))
    sentence <- qcNotAppliedSentence(history, record$omic_type %||% "", record$workflow)
    if (is.null(sentence)) "" else paste0("Quality control. ", sentence, "\n")
}

#' Whether the step may run now on DIA: without the Q-value filter the user is asked before going on (owner decision S-8),
#' once per import: the answer is kept in the session until the filter is undone, the analysis is started again, a
#' session is loaded or data are imported (a design folder with its data included). Any state that cannot be read asks nothing.
#' @param session The module's session. @param workflow_data The workflow bus. @param confirm_id The modal button's id.
#' @param evidence TRUE for Protein Evidence: after a precursor rollup made without the Q-value filter the table no longer
#'   holds what that step counts, so the question says so and offers no way on.
#' @return TRUE to run the step now.
#' @noRd
qcQvalueLimitApplied <- function(session, workflow_data, confirm_id, evidence = FALSE) {
    manager <- workflow_data$state_manager
    route <- toupper(as.character(tryCatch(manager$workflow_type, error = function(e) NULL) %||% "")[1L])
    history <- tryCatch(as.character(unlist(manager$getHistory())), error = function(e) NULL)
    if (!isTRUE(route %in% c("DIA", "DIA_LIMPA")) || !length(history) || "qvalue_filtered" %in% history) return(TRUE)
    if (evidence && "precursor_rollup" %in% history) {
        shiny::showModal(shiny::modalDialog(title = "Protein Evidence cannot run yet",
            shiny::p("The precursor rollup was applied without the Q-value filter, so the table no longer holds the",
                "identifications this step counts."),
            shiny::p("To run it: apply the Q-Value Filter (Q-Value Filter tab), then the Precursor Rollup again, then this step."),
            footer = shiny::modalButton("Go back")))
        return(FALSE)
    }
    if (identical(session$userData$qc_qvalue_declined, qcQvalueAnswerKey(workflow_data))) return(TRUE)
    shiny::showModal(shiny::modalDialog(title = "Q-value filter not applied",
        shiny::p("The Q-value filter has not been applied, so identifications above its 1 % limit stay in the results."),
        shiny::p("To apply it, go back and use the Q-Value Filter tab."),
        footer = shiny::tagList(shiny::modalButton("Go back"),
            shiny::actionButton(session$ns(confirm_id), "Go on without it", class = "btn-warning"))))
    FALSE
}

#' What an answer to the Q-value question belongs to: this project, this import and this loaded session.
#' @noRd
qcQvalueAnswerKey <- function(workflow_data) {
    shiny::isolate(list(workflow_data$state_manager, workflow_data$analysis_restart, workflow_data$native_session_restored,
        workflow_data$new_data_at))
}

#' The server's half of the question, for one step's button.
#' @param input,session The step module's. @param workflow_data The workflow bus. @param confirm_id The modal button's id.
#' @param own A pattern of the step's own operations (`workflowPressRefused`).
#' @param evidence As in `qcQvalueLimitApplied`.
#' @return `function(apply)`: runs `apply()` now, or keeps it until the question is answered.
#' @noRd
installQcQvalueQuestion <- function(input, session, workflow_data, confirm_id, own, evidence = FALSE) {
    pending <- NULL
    shiny::observeEvent(input[[confirm_id]], {
        if (workflowPressRefused(session, own = own)) return(invisible(NULL))
        shiny::removeModal()
        session$userData$qc_qvalue_declined <- qcQvalueAnswerKey(workflow_data)
        apply <- pending
        pending <<- NULL
        if (!is.null(apply)) apply()
    })
    function(apply) {
        if (qcQvalueLimitApplied(session, workflow_data, confirm_id, evidence)) return(apply())
        pending <<- apply
        invisible(NULL)
    }
}
