# MultiScholaR: Interactive Multi-Omics Analysis
# Copyright (C) 2024-2026 Ignatius Pang, William Klare, and APAF-bioinformatics
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

# The shared parts of the page layout (where am I, step list, next line, action bar, result card, number box). No page
# calls them yet. ALL WORDING HERE IS A PROPOSAL FOR THE OWNER.
# WIRING: a page removes its old button gate (register*Gate, register*ButtonState) in the same commit as it adopts
# `registerOmicAction()`, and its reason includes the busy text and the quiet-picture exception. One owner per button:
# no other code may disable or enable it. Every workflow page passes all of `omicSavedFacts()` to `omicNextStep()`.

# ------------------------------------------------------------------------------------------------
# The step list.
# ------------------------------------------------------------------------------------------------

#' The word each step state carries, so that no state is told by colour alone.
#' @noRd
omicStepWords <- function() {
    c(done = "Done", now = "Do this now", wait = "Not ready yet", optional = "Optional", outdated = "Out of date",
        open = "Can run now", not_done = "Not done", skipped = "Skipped", needed = "Needed to finish",
        not_recorded = "Not recorded")
}

#' The state of each step, from the saved tab statuses only, so that it goes back when they do (undo, new import).
#' A step the work has passed counts as done: one before the last completed step (a loaded session completes only the
#' normalisation), leaving aside the optional steps and the report, which may be made without the steps before it.
#' @param tabs The shell's tabs (`omicGuiConfig()$shell$tabs`).
#' @param tab_status Named list of statuses; "complete" is done, "in_progress" (an opened peptide checkpoint) holds
#'   the work at its step.
#' @param optional Status keys of the steps that may be left out.
#' @param ruv_open TRUE while the normalisation still owes a step (correlation filter, RUV, or a filter that left no
#'   sample).
#' @param normalised Whether the state owner's head is a normalised table: TRUE makes the steps up to the normalisation
#'   done whatever the statuses say, FALSE none from the normalisation on; NA when the head cannot tell.
#' @param no_comparisons TRUE when the differential analysis has no comparison to test.
#' @param outdated Status keys whose results no longer match the data.
#' @return A data frame: `key`, `value`, `name`, `state` (`done`, `now`, `wait`, `optional`, `outdated`) and `word`.
#' @noRd
omicStepStates <- function(tabs, tab_status, optional = NULL, ruv_open = FALSE, no_comparisons = FALSE,
                           outdated = character(), normalised = NA) {
    keys <- vapply(tabs, `[[`, character(1), "status_key")
    status <- vapply(keys, \(key) as.character(tab_status[[key]] %||% "disabled"), character(1), USE.NAMES = FALSE)
    core <- !keys %in% c(optional, "session_summary", "integration_record")
    done <- status == "complete"
    # The chain never opens a step past a closed one, so an open step after a closed one was reached another way.
    reached <- which(core & status != "disabled" & c(FALSE, cumsum(core & status == "disabled")[-length(keys)] > 0L))
    done[seq_len(max(0L, which(core & done), utils::head(reached, 1L) - 1L))] <- TRUE
    norm <- match("normalization", keys)
    if (!is.na(norm) && isTRUE(normalised)) done[seq_len(norm)] <- TRUE
    if (!is.na(norm) && isFALSE(normalised)) done[seq(norm, length(keys))] <- FALSE
    held <- c(which(status == "in_progress"), if (ruv_open) norm)
    if (length(held)) done[seq(min(held), length(keys))] <- FALSE
    # No comparison to test: Design is the step to work on; what is finished after it stays finished.
    da <- which(keys %in% c("differential_expression", "differential_analysis"))
    if (no_comparisons && length(da) && !done[[da[[1L]]]]) done[[match("design_matrix", keys)]] <- FALSE
    state <- ifelse(done, "done", ifelse(keys %in% optional, "optional", "wait"))
    open <- which(state == "wait")
    if (length(open)) state[[open[[1L]]]] <- "now"
    # a differential analysis whose results no longer match says so also where its step is the next to run
    state[keys %in% outdated & (state != "now" | keys %in% c("differential_expression", "differential_analysis"))] <- "outdated"
    # C3: an outdated step is work to do, so no step after it is "Do this now".
    # (an optional one never holds a later step back)
    holds <- which(state == "outdated" & !keys %in% optional)
    if (length(holds)) state[state == "now" & seq_along(state) > min(holds)] <- "wait"
    data.frame(key = keys, value = vapply(tabs, `[[`, character(1), "value"),
        name = trimws(vapply(tabs, `[[`, character(1), "title")), state = state,
        word = unname(omicStepWords()[state]))
}

#' `omicStepStates()` from the same facts as the next line, so that both name the same step.
#' @noRd
omicFactStates <- function(omic, facts, tabs = omicPageTabs(omic)) {
    owes <- isTRUE(facts$ruv_open) || isTRUE(facts$filter_open) || isTRUE(facts$no_samples)
    states <- omicStepStates(tabs, facts$tab_status, omicPageOptional(omic), ruv_open = owes,
        no_comparisons = isTRUE(facts$comparisons == 0), outdated = facts$outdated,
        normalised = facts$normalised %||% NA)
    # Run is on: the step does not wait, though Quality control stays the step to do.
    if (identical(omic, "proteomics") && isTRUE(facts$norm_open)) {
        states$word[states$key == "normalization" & states$state == "wait"] <- omicStepWords()[["open"]]
    }
    states
}

#' The state names a finished normalisation run, or a step after it, leaves on the state owner.
#' @noRd
OMIC_PAGE_NORMALISED_STATE <- paste0("(^|_)(normalized|ruv_corrected|ruv_covariates|ruvs|correlation_filtered|",
    "norm_complete|enrichment_completed|loaded_for_de)$")

#' What the next line and the step list read from the workflow bus; read reactively, it follows the bus. The facts come
#' from what the state owner holds and from the functions that gate the buttons; `tab_status` is for what they cannot
#' tell (the steps before the normalisation, and the finished steps after it).
#' @return A list: `tab_status`, `ruv` (RUV chosen), `ruv_failed`, `ruv_open`, `filter_open`, `normalised` (NA when no
#'   state is saved), `no_samples` (the normalised table has none left), `comparisons`.
#' @noRd
omicSavedFacts <- function(workflowData) {
    workflowData$state_update_trigger
    status <- workflowData$tab_status
    selected <- isTRUE(workflowData$ruv_correction_selected)
    workflowData$ruv_run_failed
    manager <- workflowData$state_manager
    head <- if (!is.null(manager)) manager$current_state
    normalised <- if (is.null(head) || identical(head, "initial")) NA else grepl(OMIC_PAGE_NORMALISED_STATE, head)
    filter_open <- protDaCorrelationPending(manager) ||
        omicDaFilterPending(workflowData, lipidomicsDeclarationBinding) ||
        omicDaFilterPending(workflowData, metabolomicsDeclarationBinding)
    failed <- protNormRuvFailed(workflowData)
    contrasts <- workflowData$contrasts_tbl
    # A change of the comparisons alone: the finished analysis stays Done, its results valid for what it tested.
    tested <- workflowData$comparisons_tested
    recompare <- FALSE
    daKeys <- c("differential_expression", "differential_analysis")
    waiting <- daKeys[vapply(daKeys, \(key) identical(status[[key]], "pending"), logical(1))]
    if (!is.null(tested) && length(waiting) && identical(workflowDaResultStatus(manager), "current")) {
        for (key in waiting) status[[key]] <- "complete"
        recompare <- omicsDesignContrastsChanged(contrasts, tested)
    }
    # A proteomics protein table can be normalised before Quality control has ended (S-8).
    norm_open <- !isTRUE(normalised) && !identical(status$quality_control, "complete") &&
        isTRUE(protNormQcTable(manager)$ready)
    list(tab_status = status, ruv = selected, ruv_failed = failed, comparisons_changed = recompare,
        norm_open = norm_open,
        ruv_open = failed || (isTRUE(normalised) && protNormRuvPendingForDa(workflowData)),
        filter_open = filter_open, normalised = normalised,
        no_samples = isTRUE(normalised) && !is.null(protDaNoSamplesText(manager)),
        comparisons = if (is.null(contrasts)) 0L else nrow(contrasts),
        outdated = omicSavedOutdated(workflowData, status))
}

#' The identity of the present result: what a saved record holds (the steps to the analysed table and the
#' differential analysis, `workflowSummarySaveIdentity()`), the present enrichment and the comparisons. NULL where the session cannot tell.
#' @noRd
omicResultIdentity <- function(workflowData) {
    manager <- shiny::isolate(workflowData$state_manager)
    contrasts <- shiny::isolate(workflowData$contrasts_tbl)
    if (!isTRUE(usesWorkflowReferenceStates(manager))) return(NULL)
    tryCatch(list(record = workflowSummarySaveIdentity(withWorkflowStateScope(manager,
        function() buildWorkflowAnalysisRecord(manager))),
        enrichment = withWorkflowStateScope(manager, function() diaEnrichmentProduct(manager)),
        comparisons = contrasts),
        error = function(error) {
            logger::log_warn(logger::skip_formatter(paste("What the present result was made from could not be read:",
                conditionMessage(error))))
            NULL
        })
}

#' Says that something was just made from the present result (`what`: `report`, `copy`, `session_export`, or another
#' name), so that `omicOutdated()` can tell when it no longer is.
#' @noRd
noteOmicMade <- function(workflowData, what) {
    made <- shiny::isolate(workflowData$made_from)
    made[[what]] <- omicResultIdentity(workflowData) %||% list()
    workflowData$made_from <- made
    omicResultsChanged(workflowData)
}

#' Whether the project holds a report that this run of the app did not make (a loaded session, a reopened project).
#' Such a report's "made from" is not known, so the Summary step is not shown as done for it.
#' @noRd
omicEarlierReport <- function(workflowData, status, paths) {
    # an incomplete report of this session is not an earlier one
    if (!is.null(workflowData$made_from[["report"]]) || isTRUE(workflowData$report_incomplete)) return(FALSE)
    folders <- c(paths$results_summary_dir, paths$study_report_dir)
    identical(status[["session_summary"]], "complete") ||
        length(folders) > 0L && length(list.files(folders, "[.]docx$")) > 0L
}

#' Tells the shell to look again at what is out of date; called when a result is made or replaced.
#' @noRd
omicResultsChanged <- function(workflowData) {
    workflowData$results_made <- (shiny::isolate(workflowData$results_made) %||% 0L) + 1L
    invisible(NULL)
}

#' THE rule for "Out of date", for every page: something is out of date when what it was made from is no longer the
#' present result. It compares identities and lists no events. Do not write a second rule.
#' @param workflowData The workflow bus (read reactively).
#' @param paths The omic's project paths, to judge the saved analysis settings (`save`); without them they are left out.
#' @return A character vector: `differential`, `enrichment`, `save` and every name given to `noteOmicMade()` whose
#'   identity has changed.
#' @noRd
omicOutdated <- function(workflowData, paths = NULL) {
    workflowData$state_update_trigger
    workflowData$tab_status
    workflowData$results_made
    workflowData$contrasts_tbl
    manager <- workflowData$state_manager
    out <- character()
    if (identical(workflowDaResultStatus(manager), "stale")) out <- "differential"
    stale <- isTRUE(tryCatch(omicEnrichResultsStale(list(analysis_complete = TRUE), workflowData,
        list(state_name = "enrichment_completed")), error = function(error) FALSE))
    if (stale) out <- c(out, "enrichment")
    if (!is.null(paths$source_dir) && identical(workflowSummarySaveStatus(manager, paths$source_dir), "changed")) {
        out <- c(out, "save")
    }
    made <- workflowData$made_from
    if (length(made)) {
        present <- omicResultIdentity(workflowData)
        if (!is.null(present)) out <- c(out, names(made)[!vapply(made, identical, logical(1), y = present)])
    }
    out
}

#' The steps that are out of date (`omicOutdated()`), as status keys: the finished ones, and the differential analysis
#' also where its step is pending again, because its stored results are then of earlier data.
#' @noRd
omicSavedOutdated <- function(workflowData, status) {
    out <- omicOutdated(workflowData)
    keys <- c(if ("differential" %in% out) c("differential_expression", "differential_analysis"),
        if ("enrichment" %in% out) "enrichment_analysis",
        if (any(c("report", "copy") %in% out)) "session_summary")
    keys[vapply(keys, \(key) identical(status[[key]], "complete") ||
        startsWith(key, "differential") && identical(status[[key]], "pending"), logical(1))]
}

# ------------------------------------------------------------------------------------------------
# The next line.
# ------------------------------------------------------------------------------------------------

#' The names of the pages as the next line writes them.
#' @noRd
omicPageNames <- function(omic) {
    c(setup_import = "Import", design_matrix = "Design", quality_control = "Quality control",
        normalization = "Normalisation",
        differential = if (identical(omic, "transcriptomics")) "Differential expression" else "Differential abundance",
        enrichment_analysis = "Enrichment", session_summary = "Summary and report", integration_import = "Import",
        integration_alignment = "Sample matching", integration_model = "Model", integration_results = "Results",
        integration_enrichment = "Enrichment", integration_record = "Record",
        integration_coregulation = "Co- and anti-regulation")
}

#' The one text table of the next line: `<page>.<state>[.<variant>]` = the sentence and, when the user acts on another
#' page, that page. `{name}` is filled in by `omicNextStep()`; `{button}` is always the page's own button.
#' @noRd
omicNextStepTexts <- function() {
    say <- function(text, go = NULL) list(text = text, go = go)
    list(
        running = say("Please wait. The result appears on this page."),
        running.bar = say("Running {step}. Started {started}. Other buttons are paused until it has finished."),
        early = say("Next: go to {page}. This page opens after it."),
        early.open = say("Next: go to {page}."),
        later = say("Next: open {page}."),

        home.not_ready = say("Next: choose what you want to analyse."),
        home.ready = say("Next: press Start Analysis."),
        home.done = say("Next: open {omic_name} in the menu on the left."),
        home.refused = say("Next: choose a folder you may write to."),

        setup_import.not_ready = say("Next: choose your {files}, then press {button}."),
        setup_import.not_ready.chosen = say("Next: correct what is named beside the button, then press {button}."),
        setup_import.ready = say("Next: check the format and the columns, then press {button}."),
        setup_import.ready.proteomics = say("Next: check the format, then press {button}."),
        setup_import.done = say("Next: open Design and give every sample a group.", "design_matrix"),
        setup_import.refused = say("Next: choose {file}, then press {button}."),

        design_matrix.not_ready = say("Next: go to Import and import your data.", "setup_import"),
        design_matrix.incomplete = say("Next: give {samples} a group."),
        design_matrix.ready = say("Next: check the groups, add at least one comparison, then press {button}."),
        design_matrix.ready.compared = say("Next: check the groups and comparisons, then press {button}."),
        design_matrix.done = say("Next: open Quality control and work from left to right.", "quality_control"),
        design_matrix.refused = say("Next: close {file}, then press {button} again."),

        applet.not_ready = say("Next: give every run a group."),
        applet.ready = say("Next: press Save Design."),
        applet.done = say("Design saved. You can close this tab."),
        applet.refused = say("Next: close {file}, then press Save Design again."),

        quality_control.not_ready = say("Next: go to Design, give every sample a group and save.", "design_matrix"),
        quality_control.ready = say("Next: check the settings of step {n}, {name}, then press {button}."),
        quality_control.ready.first_wide = say(paste("Next: check the settings, then press {button}. To go on without a",
            "filter, open {finish}.")),
        quality_control.ready.finish = say("Next: press {button}."),
        quality_control.ready.detect = say("Next: press {button} to look for IDs that occur more than once."),
        quality_control.ready.found = say("Next: {found} Press {button}."),
        quality_control.ready.engine = say("Next: install fastlimpadpc or limpa; this step needs one of them."),
        quality_control.refused.failed = say("Next: read why it failed below, then press {button} again."),
        quality_control.refused.removal = say("Next: read why it was not done below, choose other samples, then press {button}."),
        quality_control.ready.trx = say(paste("Next: resolve duplicate genes (only if an ID occurs twice), then apply",
            "the Expression Filter.")),
        quality_control.done = say("Next: open step {n}, {name}."),
        quality_control.done.trx = say("Next: open {finish}."),
        quality_control.done.last = say("Next: open Normalisation.", "normalization"),
        quality_control.refused = say("Next: correct '{box}', then press {button}."),
        quality_control.refused.empty = say("Next: the filter left nothing. Press {button}, change the settings, then apply the filter again."),
        quality_control.refused.again = say("Next: open step {n}, {name}. To change this filter, press Undo first."),

        normalization.not_ready = say("Next: go to Quality control and finish its steps.", "quality_control"),
        normalization.ready = say("Next, step 1 of {of}: check the method, then press {button}."),
        normalization.ready.trx = say("Next: check the settings, then press {button}."),
        normalization.ready.limpa = say(paste("Next, step 1 of {of}: press {button}. It draws the figures; the values",
            "stay as Quality control made them.")),
        normalization.ready.limpa_no_ruv = say("Next, step 1 of 2: press {button}. Without RUV there is no step 3."),
        normalization.filter = say("Next, step 2 of {of}: look at the PCA, then apply or skip the correlation filter."),
        normalization.ruv = say("Next, step 3 of 3: press Compute RUV-III Covariates."),
        normalization.done = say("Next: open Differential abundance.", "differential"),
        normalization.done.trx = say("Next: look at the PCA and RLE plots, then open Differential expression.",
            "differential"),
        normalization.refused = say("Next, step 1 of {of}: {remedy}, then press {button}."),
        normalization.refused.trx = say("Next: {remedy}, then press {button}."),
        normalization.refused.filter = say("Next, step 2 of {of}: press Skip (or Apply) again."),
        normalization.refused.empty = say(paste("Next, step 2 of {of}: set the threshold to {threshold} or lower and",
            "press Apply, or press Skip.")),
        normalization.refused.empty_none = say("Next, step 2 of {of}: press Skip."),
        normalization.refused.ruv = say("Next: change the RUV settings or choose no removal, then run again."),
        normalization.refused.ruv_limpa = say(paste("Next, step 3 of 3: change the RUV settings, or choose no removal;",
            "then press Compute RUV-III Covariates.")),

        differential.not_ready = say("Next: go to Normalisation and apply or skip the correlation filter.",
            "normalization"),
        differential.not_ready.run = say("Next: go to Normalisation and run it.", "normalization"),
        differential.not_ready.ruv = say("Next: go to Normalisation and press Compute RUV-III Covariates.",
            "normalization"),
        differential.not_ready.samples = say(paste("Next: go to Normalisation and apply the correlation filter with a",
            "lower threshold, or skip it."), "normalization"),
        differential.not_ready.contrasts = say("Next: go to Design, add a comparison and save.", "design_matrix"),
        differential.ready = say("Next: check the settings, then press {button}."),
        differential.ready.outdated = say("Next: press {button} again: the results are out of date."),
        differential.not_ready.outdated = say(
            "Next: the results are out of date. Read beside {button} why it cannot be used yet."),
        differential.done = say("Next: open Summary and report.", "session_summary"),
        differential.done.proteomics = say("Next: open Summary and report. Enrichment is optional.", "session_summary"),
        differential.refused = say("Next: {remedy}, then press {button}."),
        differential.refused.unsaved = say(paste("Next: the results are not saved. Read why below, correct it, then press",
            "{button} again.")),

        enrichment_analysis.not_ready = say("Next: go to Differential abundance and run it.", "differential"),
        enrichment_analysis.not_ready.run = say("Next: go to Normalisation and run it.", "normalization"),
        enrichment_analysis.not_ready.filter = say("Next: go to Normalisation and apply or skip the correlation filter.",
            "normalization"),
        enrichment_analysis.not_ready.filter_ruv = say(paste("Next: go to Normalisation, apply or skip the correlation",
            "filter, then press Compute RUV-III Covariates."), "normalization"),
        enrichment_analysis.not_ready.ruv = say("Next: go to Normalisation and press Compute RUV-III Covariates.",
            "normalization"),
        enrichment_analysis.not_ready.organism = say(paste("Next (optional): enter the taxonomy number of your",
            "organism, then press {button}. Or open Summary and report.")),
        enrichment_analysis.not_ready.table = say(
            "Next: go to Differential abundance and run it on the current table.", "differential"),
        enrichment_analysis.ready = say(paste("Next (optional): check the organism, then press {button}. Or open Summary",
            "and report.")),
        enrichment_analysis.ready.stale = say(paste("Next (optional): press {button} to use the new differential",
            "analysis. Or open Summary and report.")),
        enrichment_analysis.done = say("Next: open Summary and report.", "session_summary"),
        enrichment_analysis.done.nothing_tested = say(paste("Next: lower the fold change cutoffs and press {button}, or",
            "open Summary and report.")),
        enrichment_analysis.refused = say("Next: {remedy}, then press {button}."),

        session_summary.not_ready = say(paste("Next: go to {da} and run it. Without it the report has no differential",
            "results."), "differential"),
        session_summary.not_ready.closed = say(
            "Next: open {da} and press 'Load Filtered Session' to open the saved analysis.", "differential"),
        session_summary.ready.integration = say("Save again: the integration file is not written yet. Press {button}."),
        session_summary.report.incomplete = say(paste("The report just made is incomplete: its methods, results and",
            "discussion could not be written, and the file says why. Save the analysis settings, then press {button}",
            "again.")),
        session_summary.done.stale = say("Next: the report holds earlier results. Save, collect and generate it again."),
        session_summary.ready = say("Next, step 1 of 3: press {button}."),
        session_summary.collect = say("Next, step 2 of 3: press {button}."),
        session_summary.report = say("Next, step 3 of 3: press {button}."),
        session_summary.done = say(paste("Finished. Your results are in {folder}. To combine this analysis with another",
            "omic, open Integration.")),
        session_summary.refused = say("Next, step {n} of 3: close {file}, then press {button} again."),
        session_summary.ruviii = say(paste("Next: press Run RUVIII Export. The integration file needs it before you press",
            "Save Workflow Arguments.")),
        session_summary.ruviii.done = say("Next: press Run RUVIII Export. The integration file still needs it."),

        integration_import.not_ready = say(paste("Next: finish at least two omics and press Save Workflow Arguments on",
            "their Summary pages.")),
        integration_import.not_ready.one = say(paste("Next: go to {omic_name} and press Save Workflow Arguments on its",
            "Summary page. Then press {button} here.")),
        integration_import.ready = say("Next: check the list, then press Import selected data."),
        integration_import.done = say("Next: open Sample matching and check the sample table.", "integration_alignment"),
        integration_import.refused = say("Next: go to {omic_name} and {action}."),

        integration_alignment.not_ready = say("Next: go to Import.", "integration_import"),
        integration_alignment.ready = say("Next: check the pairs, then press Confirm this sample table."),
        integration_alignment.ready.mismatch = say(paste("Next: correct the names below, or confirm the table if these",
            "really are different samples.")),
        integration_alignment.ready.mismatch_none = say(
            "Next: correct the names with 'Correct the match', then confirm the table."),
        integration_alignment.done = say("Next: open Model and press Train the model.", "integration_model"),
        integration_alignment.refused = say("Next: correct {sample}, then confirm again."),
        integration_alignment.refused.input = say("Next: read the reason below, correct the input, then import again.",
            "integration_import"),

        integration_model.not_ready = say("Next: go to Sample matching and confirm the table.", "integration_alignment"),
        integration_model.ready = say("Next: press Train the model. The standard values are filled in."),
        integration_model.ready.own = say("Next: check the settings, then press Train the model."),
        integration_model.ready.changed = say("Next: the settings have changed. Press Train the model again."),
        integration_model.done = say("Next: open Results.", "integration_results"),
        integration_model.refused = say("Next: {remedy}, then train again."),

        integration_results.not_ready = say("Next: go to Model and train it.", "integration_model"),
        integration_results.not_ready.stale = say("Next: go to Model and train it again.", "integration_model"),
        integration_results.ready = say(paste("Next: look at the summary box, then press Save tables and figures to the",
            "project.")),
        integration_results.done = say("Next: open Record. Enrichment is optional.", "integration_record"),
        integration_results.refused = say("Next: free {file}, then save again."),

        integration_enrichment.not_ready = say("Next: go to Model.", "integration_model"),
        integration_enrichment.not_ready.pathways = say("Next: press Download the pathway tables. This step is optional."),
        integration_enrichment.ready = say("Next: press Run the enrichment."),
        integration_enrichment.done = say("Next: open Record.", "integration_record"),
        integration_enrichment.refused = say("Next: {remedy}."),

        integration_record.not_ready = say("Next: go to Results and save the tables.", "integration_results"),
        integration_record.ready = say("Next: press Save the results and write the report."),
        integration_record.done = say("The integration is finished. The report is in {folder}."),
        integration_record.refused = say("Next: free {file}, then save again."),

        integration_coregulation.not_ready = say("Next: run the differential analysis of {omic_name}."),
        integration_coregulation.ready = say("Next: choose the comparison, then press Apply."),
        integration_coregulation.done = say("Look at the table, or choose another comparison."),
        integration_coregulation.refused = say("Next: run the differential analysis of {omic_name}.")
    )
}

#' What a `{name}` says when the page does not give it. No button has a default.
#' @noRd
omicNextStepDefaults <- function(omic, page) {
    files <- switch(omic, proteomics = "search results file and FASTA file", transcriptomics = "count table",
        "peak table")
    list(files = files, file = if (page == "setup_import") "the right file" else "the file",
        samples = "every sample", box = "the marked box", omic_name = "the omic", action = "do what is missing",
        sample = "the marked sample", folder = "the project folder", step = "this step", started = "just now",
        remedy = "correct what the message names", da = omicPageNames(omic)[["differential"]])
}

#' Fills `{name}` in one pass, so that braces inside a filled-in value (a file name) are left as they are.
#' @noRd
omicFillText <- function(text, values) {
    found <- gregexpr("\\{[a-z_]+\\}", text)
    regmatches(text, found) <- list(vapply(regmatches(text, found)[[1L]], \(token) {
        value <- values[[substr(token, 2L, nchar(token) - 1L)]]
        if (is.null(value)) {
            cli::cli_abort("The next line needs {token}.", class = "omic_page_frame_input")
        }
        paste(as.character(value), collapse = ", ")
    }, character(1)))
    text
}

#' The tabs, routes and quality-control tabs of an omic, built once: the whole configuration takes a quarter of a second.
#' @noRd
omicPageConfig <- function(omic) {
    omicPageCache[[omic]] %||% (omicPageCache[[omic]] <- omicGuiConfig(omic)[c("shell", "qc")])
}
omicPageCache <- new.env(parent = emptyenv())

#' The quality-control sub-steps of a route, in the order of their tabs.
#' @noRd
omicQcSubStepTitles <- function(omic, route = NULL) {
    config <- omicPageConfig(omic)
    route <- route %||% config$shell$routes[[1L]]
    unlist(lapply(omicQcRouteGroups(config$qc, route), \(group) lapply(group$tabs, `[[`, "title")), use.names = FALSE)
}

#' The table's entry for a quality-control page: which sentence, and which sub-step it speaks of.
#' @noRd
omicQcNextStep <- function(omic, route, state, facts) {
    titles <- omicQcSubStepTitles(omic, route)
    at <- match(facts$step %||% titles[[1L]], titles)
    if (is.na(at)) cli::cli_abort("{.val {facts$step}} is not a quality-control step.", class = "omic_page_frame_input")
    wide <- omic %in% c("lipidomics", "metabolomics")
    finish <- titles[[length(titles)]]
    key <- paste0("quality_control.", state)
    target <- at
    if (state == "ready" && wide && at == 1L) key <- "quality_control.ready.first_wide"
    if (state == "ready" && omic == "transcriptomics" && at <= 2L && !isTRUE(facts$searched)) key <- "quality_control.ready.trx"
    # Finalise QC has no settings to check, and neither has RNA's Expression Filter once no duplicate is left to look for
    bare <- at == length(titles) || (omic == "transcriptomics" && at == 2L && isTRUE(facts$searched))
    if (state == "ready" && omic != "proteomics" && bare) key <- "quality_control.ready.finish"
    if (state == "ready" && isTRUE(facts$variant %in% c("detect", "found", "engine"))) {
        key <- paste0("quality_control.ready.", facts$variant)
    }
    if (state == "refused" && identical(facts$variant, "failed")) key <- "quality_control.refused.failed"
    if (state == "refused" && identical(facts$variant, "removal")) key <- "quality_control.refused.removal"
    if (state == "refused" && identical(facts$variant, "empty")) key <- "quality_control.refused.empty"
    if (state == "done") {
        if (at == length(titles)) {
            key <- "quality_control.done.last"
        } else if (omic == "transcriptomics" && at > 1L) {
            key <- "quality_control.done.trx"
            target <- length(titles)
        } else {
            target <- at + 1L
        }
    }
    if (state == "refused" && identical(facts$variant, "again")) {
        # A second press on the last step has no next step on this page: it leads on to the normalisation.
        key <- if (at == length(titles)) "quality_control.done.last" else "quality_control.refused.again"
        target <- min(at + 1L, length(titles))
    }
    list(key = key, values = list(n = target, name = titles[[target]], finish = finish),
        step = if (state %in% c("ready", "done", "refused")) titles[[target]],
        # `from`: the open tab, where the sentence speaks of another step
        elsewhere = target != match(facts$from %||% titles[[at]], titles))
}

#' The entry of the text table for a page and state, before the step list has its say.
#' @noRd
omicNextStepKey <- function(omic, route, page, state, facts) {
    key <- paste0(page, ".", state)
    variant <- facts$variant
    limpa <- identical(route, "DIA_LIMPA")
    if (key == "normalization.ready" && limpa) variant <- if (isTRUE(facts$ruv)) "limpa" else "limpa_no_ruv"
    if (key %in% c("normalization.ready", "normalization.done", "normalization.refused", "normalization.filter") &&
        omic == "transcriptomics") variant <- "trx"
    if (key == "normalization.refused" && identical(variant, "empty") && !isTRUE(!is.na(facts$threshold))) {
        variant <- "empty_none"
    }
    if (key == "setup_import.ready" && omic == "proteomics") variant <- "proteomics"
    if (key == "differential.done" && omic == "proteomics") variant <- "proteomics"
    if (key == "differential.not_ready" && identical(variant, "outdated") && isFALSE(facts$normalised)) variant <- "run"
    if (key == "differential.not_ready" && is.null(variant) &&
        (omic == "transcriptomics" || isFALSE(facts$normalised))) variant <- "run"
    paste(c(key, variant), collapse = ".")
}

#' What the saved state says before the page's own state: the export the RNA integration file needs, a correlation
#' filter or RUV step still owed, a filter that left no sample, or no comparison. NULL when none of these holds.
#' @noRd
omicOwedKey <- function(omic, route, page, facts) {
    ruv <- isTRUE(facts$ruv_open)
    filter <- isTRUE(facts$filter_open)
    after <- page %in% c("differential", "enrichment_analysis")
    if (page == "session_summary" && isTRUE(facts$ruviii_needed) && !identical(facts$state, "not_ready")) {
        return(paste0("session_summary.ruviii", if (identical(facts$state, "done")) ".done"))
    }
    if (page == "normalization" && filter && !identical(facts$state, "refused")) return("normalization.filter")
    if (page == "normalization" && ruv && !filter) {
        # A run refused with no variant failed for another cause than RUV: the page's own line says it.
        if (!identical(route, "DIA_LIMPA")) {
            return(if (!identical(facts$state, "refused") || !is.null(facts$variant)) "normalization.refused.ruv")
        }
        return(if (isTRUE(facts$ruv_failed)) "normalization.refused.ruv_limpa" else "normalization.ruv")
    }
    if (after && isTRUE(facts$no_samples)) return("differential.not_ready.samples")
    if (page == "enrichment_analysis" && filter) {
        limpa_ruv <- identical(route, "DIA_LIMPA") && ruv
        return(paste0("enrichment_analysis.not_ready.", if (limpa_ruv) "filter_ruv" else "filter"))
    }
    if (page == "differential" && filter) return("differential.not_ready")
    # Only DIA with limpa has a Compute button; elsewhere a stopped run is run again.
    if (after && ruv) return(paste0(page, ".not_ready.", if (identical(route, "DIA_LIMPA")) "ruv" else "run"))
    # A proteomics analysis made before 29 Dec 2026 without saved comparisons stays done: its results are not called wrong.
    if (page == "differential" && !(omic == "proteomics" && identical(facts$state, "done")) &&
            isTRUE(facts$comparisons == 0)) {
        return("differential.not_ready.contrasts")
    }
    NULL
}

#' The facts a page must give beside `page` and `state`, so that a forgotten one cannot pick a wrong sentence.
#' @noRd
omicRequiredFacts <- function(omic, page, facts) {
    if (identical(omic, "integration") || page %in% c("home", "applet") || identical(facts$state, "running")) return(NULL)
    shown <- !identical(facts$state, "not_ready")
    c("tab_status", "ruv", "ruv_failed", "ruv_open", "filter_open", "normalised", "no_samples", "comparisons", "outdated",
        if (page == "quality_control" && shown) "step",
        if (page == "session_summary" && identical(omic, "transcriptomics") && shown) "ruviii_needed",
        if (page == "normalization" && identical(facts$variant, "empty")) "threshold")
}

#' Aborts on a missing or misspelt fact.
#' @noRd
omicCheckFacts <- function(omic, facts) {
    page <- facts$page
    if (is.null(page) || is.null(facts$state)) {
        cli::cli_abort("The next line needs the page and its state.", class = "omic_page_frame_input")
    }
    known <- c("page", "state", "button", "variant", "step", "normalised", "threshold", "ruviii_needed", "without_da",
        "tab_status", "ruv", "ruv_failed", "ruv_open", "filter_open", "no_samples", "comparisons", "comparisons_changed", "outdated", "table_changed", "norm_open",
        names(omicNextStepDefaults(omic, page)), "of", "n", "name", "finish", "from", "found", "searched")
    unknown <- setdiff(names(facts), known)
    if (length(unknown)) cli::cli_abort("Unknown fact: {unknown}.", class = "omic_page_frame_input")
    missed <- setdiff(omicRequiredFacts(omic, page, facts), names(facts))
    if (length(missed)) cli::cli_abort("Missing fact for {page}: {missed}.", class = "omic_page_frame_input")
    invisible(facts)
}

#' The step the work stands at: the first to do, or out of date; an optional one that is out of date does not count.
#' @noRd
omicWorkStep <- function(omic, states) {
    utils::head(states$key[states$state == "now" |
        (states$state == "outdated" & !states$key %in% omicPageOptional(omic))], 1L)
}

#' The next line: what the user does now, and where.
#' @param omic `proteomics`, `lipidomics`, `metabolomics`, `transcriptomics` or `integration`.
#' @param route The proteomics route, or NULL.
#' @param facts `omicSavedFacts()` (all of it on a workflow page) plus what the page knows: `page` (a status key,
#'   `home` or `applet`), `state` (`not_ready`, `ready`, `running`, `done`, `refused`; `incomplete` on Design; `filter`,
#'   `ruv` on Normalisation; `collect`, `report` on Summary), and as needed `button` (the page's own button, required
#'   where the sentence names it), `variant` (the last part of a key of the text table), `step` (the open quality-control
#'   tab), `threshold` (the highest that keeps samples, NA for none), `ruviii_needed`, `without_da` (the user goes on to
#'   the report without differential results) and any `{name}` of the text table. A missing or misspelt fact aborts.
#' @return A list: `text`; `bar` (running only); `page` (status key of the page to act on); `tab` (its tab value);
#'   `step` (the quality-control tab); `button` (the label of the "go to" button, or NULL when the action is here).
#' @noRd
omicNextStep <- function(omic, route = NULL, facts) {
    omicCheckFacts(omic, facts)
    page <- facts$page
    state <- facts$state
    isDa <- \(key) key %in% c("differential_expression", "differential_analysis")
    key_page <- if (isDa(page)) "differential" else page
    texts <- omicNextStepTexts()
    values <- omicNextStepDefaults(omic, key_page)
    values$of <- if (isTRUE(facts$ruv) && identical(route, "DIA_LIMPA")) 3L else 2L
    if (key_page == "session_summary") values$n <- 2L
    values[names(facts)] <- facts
    tabs <- if (!page %in% c("home", "applet")) omicPageTabs(omic)
    status_keys <- vapply(tabs, `[[`, character(1), "status_key")
    pageName <- \(key) omicPageNames(omic)[[if (isDa(key)) "differential" else key]]
    keyOf <- \(go) if (identical(go, "differential")) status_keys[isDa(status_keys)][[1L]] else go
    step <- NULL
    elsewhere <- FALSE
    # a finished page whose result is out of date is not finished
    if (isDa(page) && state %in% c("done", "ready") && page %in% facts$outdated) {
        state <- "ready"
        facts$variant <- "outdated"
        facts$state <- state
    }
    if (state == "done" && page %in% facts$outdated) {
        if (page == "enrichment_analysis") {
            state <- "ready"
            facts$variant <- "stale"
        }
        if (page == "session_summary") facts$variant <- "stale"
        facts$state <- state
    }
    owed <- if (state != "running") omicOwedKey(omic, route, key_page, facts)
    if (state == "running") {
        key <- "running"
    } else if (!is.null(owed)) {
        key <- owed
    } else if (key_page == "quality_control" && state != "not_ready") {
        qc <- omicQcNextStep(omic, route, state, facts)
        key <- qc$key
        step <- qc$step
        elsewhere <- (state %in% c("done", "refused") || !is.null(facts$from)) && qc$elsewhere
        values[names(qc$values)] <- qc$values
    } else {
        key <- omicNextStepKey(omic, route, key_page, state, facts)
    }
    entry <- texts[[key]]
    if (is.null(entry)) cli::cli_abort("No next line for {.val {key}}.", class = "omic_page_frame_input")
    go <- keyOf(entry$go)
    to <- NULL

    # The step list and the next line name the same step.
    if (state != "running" && !is.null(facts$tab_status) && page %in% status_keys) {
        states <- omicFactStates(omic, facts)
        work <- omicWorkStep(omic, states)
        at <- match(page, status_keys)
        # an optional step that is out of date never holds the report back
        held <- length(work) && !(page == "session_summary" && work %in% omicPageOptional(omic))
        if (held && work != page) {
            later <- at > match(work, status_keys)
            own <- identical(go, work) || (page == "normalization" && isTRUE(facts$norm_open)) ||
                (page == "session_summary" &&
                (isTRUE(facts$without_da) || identical(facts$variant, "closed"))) ||
                # the Record tab's button saves the results itself; after a changed sample table the model comes first
                (page == "integration_record" && work == "integration_results" && state == "ready" &&
                    !isTRUE(facts$table_changed))
            # An earlier page keeps what it says of its own inputs and of a refused press.
            keeps <- state %in% c("ready", "incomplete") ||
                (state == "not_ready" && isTRUE(facts$variant %in% c("organism", "table", "pathways"))) ||
                (state == "refused" && !identical(facts$variant, "again"))
            if (later && !own) {
                if (page == "session_summary" && isDa(work)) {
                    entry <- texts$session_summary.not_ready
                    go <- work
                } else {
                    to <- "early"
                }
            } else if (!later && !own && !keeps && !(page %in% omicPageOptional(omic) && state == "done")) {
                to <- "later"
            }
        } else if (length(work) && state == "not_ready" && is.null(owed) && !is.null(go) && go != page) {
            # The step list says the work is here and nothing is owed: the page's sentence for ready.
            facts$state <- "ready"
            return(omicNextStep(omic, route, facts))
        } else if (!length(work) && "session_summary" %in% status_keys && page != "session_summary" &&
            state %in% c("done", "not_ready")) {
            entry <- texts$session_summary.done
            go <- "session_summary"
        }
        if (!is.null(to)) {
            # the integration pages can all be opened, so none "opens after" another step
            entry <- texts[[if (omic == "integration" && to == "early") "early.open" else to]]
            go <- work
            values$page <- pageName(work)
        }
    }

    text <- omicFillText(entry$text, values)
    if (page == "session_summary" && "enrichment_analysis" %in% facts$outdated) {
        text <- paste(text, "Enrichment is out of date; it is optional.")
    }
    button <- if (!is.null(go) && go != page) {
        # The verb of the sentence, so that the two never differ.
        paste(if (grepl("[Gg]o to ", text)) "Go to" else "Open", pageName(go))
    } else if (elsewhere && is.null(to)) {
        sprintf("Open step %d: %s", values$n, step)
    }
    target <- go %||% page
    list(text = text, bar = if (state == "running") omicFillText(texts$running.bar$text, values), page = target,
        tab = if (target %in% status_keys) tabs[[match(target, status_keys)]]$value, step = step, button = button)
}

#' The tabs of an omic's or the integration shell.
#' @noRd
omicPageTabs <- function(omic) {
    if (identical(omic, "integration")) integrationGuiConfig()$shell$tabs else omicPageConfig(omic)$shell$tabs
}

#' The steps that may be left out (`mod_integration.R` names integration's two itself).
#' @noRd
omicPageOptional <- function(omic) {
    if (identical(omic, "integration")) return(c("integration_enrichment", "integration_coregulation"))
    omicPageConfig(omic)$shell$chain_rules$optional
}

# ------------------------------------------------------------------------------------------------
# The page frame, the action bar and the result card.
# ------------------------------------------------------------------------------------------------

#' The words of the steps inside a page (quality control), for the page script to write into their tabs. Draw it, from
#' a `uiOutput` if the states change, inside the `div.omic-substeps` that holds the tabset.
#' @param states A data frame or list of lists: `value` (the tab's value), `state` (a name of `omicStepWords()`) and, to
#'   number on across groups of tabs, `n`.
#' @noRd
omicSubStepsUi <- function(states) {
    states <- as.data.frame(states)
    states$word <- unname(omicStepWords()[states$state])
    shiny::tags$span(hidden = NA, `data-steps` = as.character(jsonlite::toJSON(states)))
}

#' Where the user is, and the next line with its "go to" button (`<id>-next_go`). The step states travel as the
#' `data-steps` attribute, for the page script to write into the tabs; pages are never locked.
#' @param ns The shell's namespace function.
#' @param where A list: `omic` (omic and route, in words) and, where the page has them, `experiment` and `folder`.
#' @param next_step `omicNextStep()`'s value.
#' @param states `omicStepStates()`'s value, or NULL on a page without steps.
#' @noRd
omicPageFrameUi <- function(ns, where, next_step, states = NULL) {
    shiny::div(class = "omic-frame", `data-steps` = if (!is.null(states)) as.character(jsonlite::toJSON(states)),
        pageFrameDependency(),
        shiny::div(class = "omic-where",
            shiny::tags$strong(where$omic),
            if (any(nzchar(where$experiment))) shiny::tags$span(paste("Experiment:", where$experiment)),
            if (any(nzchar(where$folder))) shiny::tags$span(class = "omic-saved",
                shiny::tags$span("Saved in:"),
                shiny::tags$span(class = "omic-path", where$folder),
                shiny::tags$button(type = "button", class = "omic-copy", "Copy path"))),
        omicNextLineUi(ns, next_step))
}

#' The next line and its "go to" button (`<id>-next_go`), or NULL.
#' @noRd
omicNextLineUi <- function(ns, next_step) {
    if (!is.null(next_step)) testid(shiny::div(class = "omic-next",
        shiny::tags$p(shiny::tags$strong(next_step$text)),
        if (!is.null(next_step$button)) shiny::actionButton(ns("next_go"), next_step$button)), "omic-next")
}

#' The sentence beside a button that says why it is off; the page script greys the button from it. An action bar holds
#' one for each of its buttons; a button outside a bar needs its own, or nothing shows the reason and a button drawn
#' later stays on.
#' @param id The button's full id.
#' @noRd
omicActionWhyUi <- function(id) {
    shiny::tagAppendAttributes(shiny::textOutput(paste0(id, "_why"), inline = TRUE), `data-omic-why` = id)
}

#' Keeps a `_why` sentence current on a tab that is not shown: the page script greys the button from that text, so a
#' text left as it was before the tab was left would hold the button off although the server has turned it on.
#' @param output The module's output.
#' @param name The output's name, after its renderer is set.
#' @noRd
omicKeepWhyCurrent <- function(output, name) {
    # a failure is logged and not passed on: the page still works, only a hidden tab's button may stay off
    tryCatch(shiny::outputOptions(output, name, suspendWhenHidden = FALSE), error = function(e) {
        logger::log_warn(logger::skip_formatter(paste("The sentence", name, "cannot be kept current:", conditionMessage(e))))
    })
    invisible(NULL)
}

#' The action bar around a page's own buttons. The buttons are passed as they are (ids and test ids unchanged); a
#' button drawn by the server is passed as its `uiOutput` with the attribute `data-button` = the button's full id.
#' Only `main` is filled; `main = NULL` leaves every button outlined. Beside them: `<id>-<bar>_status`
#' (`omicBarStatusUi()`) and, for each button, the sentence of `registerOmicAction()`.
#' @param ns The page's namespace function.
#' @param main The button of the thing to do next, or NULL.
#' @param others A list of at most two further buttons.
#' @param filled FALSE when the next line holds the filled button.
#' @param bar The bar's name, different for each bar of one module.
#' @param slots TRUE for a page whose buttons differ by step: any number of buttons, each in a span `<button id>-slot`.
#'   The page shows the step's buttons (`shinyjs::toggle`, at most one filled and two outlined) and moves the filled
#'   style (`shinyjs::toggleClass(slot, "omic-main", ...)`); the reason of a hidden button is NULL.
#' @param notice A warning output for the bar's message area, or NULL. A refusal is shown above it, the rest below.
#' @noRd
omicActionBarUi <- function(ns, main = NULL, others = list(), filled = TRUE, bar = "bar", slots = FALSE, notice = NULL) {
    if (!slots && length(others) > (if (is.null(main)) 3L else 2L)) {
        cli::cli_abort("An action bar holds at most three buttons.", class = "omic_page_frame_input")
    }
    buttons <- c(if (!is.null(main)) list(main), others)
    ids <- vapply(buttons, \(button) {
        button$attribs$`data-button` %||% button$attribs$id %||%
            cli::cli_abort("A button of an action bar needs an id.", class = "omic_page_frame_input")
    }, character(1))
    testid(shiny::div(class = "omic-bar", role = "group", `aria-label` = "Actions of this step",
        pageFrameDependency(),
        if (slots) {
            lapply(seq_along(buttons), \(i) shiny::tags$span(id = paste0(ids[[i]], "-slot"),
                class = if (i == 1L && !is.null(main) && filled) "omic-main", buttons[[i]]))
        } else {
            shiny::tagList(if (!is.null(main)) shiny::tags$span(class = if (filled) "omic-main", main), others)
        },
        shiny::div(class = "omic-status", role = "status",
            shiny::uiOutput(ns(paste0(bar, "_status")), inline = TRUE),
            lapply(ids, omicActionWhyUi), notice)), "omic-action-bar")
}

#' The bar's one word and the sentence on what the app did.
#' @param state `not_ready`, `ready`, `running`, `done`, `refused`, `undone` or `attention` (amber: no usable result,
#'   or out of date).
#' @param word The page's own word, e.g. "Out of date".
#' @param off The sentence of the step's button (`registerOmicAction()`) while it is off, else NULL. With it the bar
#'   neither says "Ready" nor asks for a press: the sentence beside it gives the reason and the way forward.
#' @noRd
omicBarStatusUi <- function(state, text = NULL, word = NULL, off = NULL) {
    if (!is.null(off) && state %in% c("ready", "undone", "not_ready")) {
        state <- "not_ready"
        text <- word <- NULL
    }
    usual <- c(not_ready = "Not ready", ready = "Ready", running = "Running", done = "Done", refused = "Not done",
        undone = "Undone", attention = "Look at this")[[state]]
    shiny::tagList(shiny::tags$span(class = paste("omic-tag", paste0("omic-tag-", state)), word %||% usual),
        shiny::tags$span(text))
}

#' A reason as one sentence, or NULL for none. Anything but text is an error.
#' @noRd
omicReasonText <- function(why) {
    if (is.null(why)) return(NULL)
    if (!is.character(why)) cli::cli_abort("A reason must be text.", class = "omic_page_frame_input")
    why <- trimws(why[!is.na(why)])
    why <- why[nzchar(why)]
    if (length(why)) paste(why, collapse = " ")
}

#' A reason that follows a full stop starts with a capital, unless it starts with a name written without one.
#' @noRd
omicSentenceStart <- function(text) {
    if (grepl("^(limpa|fastlimpadpc|iq|edgeR|clusterProfiler|mixOmics|g:Profiler|gprofiler2)\\b", text)) return(text)
    paste0(toupper(substring(text, 1L, 1L)), substring(text, 2L))
}

#' One reason gives both the grey state of a button and the sentence that says why, so the two cannot differ. The page
#' script greys a button that appears later (drawn by the server) from the same sentence. The button belongs in an
#' `omicActionBarUi()` of the module, or has `omicActionWhyUi()` beside it; this is its only owner.
#' @param session The page's module session.
#' @param button The button's input id in the module.
#' @param reason `function()` read reactively: NULL when the button works, else why it does not, as sentences.
#' @param label The button's words, which begin the sentence.
#' @param output The module's `output`.
#' @param toggle `shinyjs::toggleState`'s contract.
#' @return The reactive sentence (NULL while the button works).
#' @noRd
registerOmicAction <- function(session, button, reason, label, output, toggle = shinyjs::toggleState) {
    sentence <- shiny::reactive({
        # A `req()` inside the reason means "cannot tell": the button stays on and its handler still checks. An error
        # turns it off and is logged: it must not end the session.
        why <- tryCatch(omicReasonText(reason()), shiny.silent.error = \(condition) NULL, error = \(condition) {
            logger::log_error(logger::skip_formatter(
                paste("Whether", label, "can run could not be checked:", conditionMessage(condition))))
            "It could not be checked whether this step can run. The log says why."
        })
        if (!is.null(why)) sprintf("%s is off. %s", label, omicSentenceStart(why))
    })
    output[[paste0(button, "_why")]] <- shiny::renderText(sentence())
    omicKeepWhyCurrent(output, paste0(button, "_why"))
    shiny::observe({
        # Read so that the state is sent again once the button is drawn: a message sent before that is lost.
        session$input[[button]]
        off <- !is.null(sentence())
        shiny::withReactiveDomain(session, toggle(id = button, condition = !off))
    })
    sentence
}

#' The result card.
#' @param state `none` (before a run), `running`, `done`, `refused`, `undone` or `attention` (amber: no usable result,
#'   or out of date).
#' @param headline What was done or not done, with the numbers.
#' @param settings One line naming the settings used.
#' @param body Tables and figures; for `refused`, why, what to do and whether anything changed.
#' @param details Shown closed: times, files, today's text output.
#' @noRd
omicResultCard <- function(state = c("none", "running", "done", "refused", "attention", "undone"), headline = NULL,
                           settings = NULL, body = NULL, details = NULL) {
    state <- match.arg(state)
    headline <- headline %||% switch(state, none = "No result yet", running = "Running",
        cli::cli_abort("A {state} card needs a headline.", class = "omic_page_frame_input"))
    testid(shiny::div(class = paste("omic-card", paste0("omic-card-", state)),
        shiny::tags$h3(headline),
        if (!is.null(settings)) shiny::tags$p(settings),
        body,
        if (!is.null(details)) shiny::tags$details(shiny::tags$summary("Details"), details)), "omic-result-card")
}

# ------------------------------------------------------------------------------------------------
# The number box.
# ------------------------------------------------------------------------------------------------

#' Whether a number lies within limits, forgiving the last digits of a computed one.
#' @noRd
omicWithin <- function(number, at_least = NULL, at_most = NULL) {
    slack <- function(limit) 1e-9 * max(1, abs(limit))
    given <- function(limit) length(limit) == 1L && !is.na(limit)
    (!given(at_least) || number >= at_least - slack(at_least)) && (!given(at_most) || number <= at_most + slack(at_most))
}

#' A number as a sentence writes it.
#' @noRd
omicNumberWords <- function(x) format(x, scientific = FALSE, big.mark = ",", trim = TRUE, digits = 15)

#' Why a number box's entry cannot be used. Refuses only what the analysis itself refuses: give the limits it
#' enforces here, and the usual range to `omicNumberHint()`.
#' @param value The input's value.
#' @param at_least,at_most Limits the analysis enforces, ends included; NULL or NA for none.
#' @param above A limit the value must exceed.
#' @param whole TRUE when only whole numbers are allowed.
#' @param empty_ok TRUE when an empty box means automatic.
#' @return NULL, or the sentence; the button is then off.
#' @noRd
omicNumberProblem <- function(value, at_least = NULL, at_most = NULL, above = NULL, whole = FALSE, empty_ok = FALSE) {
    empty <- !length(value) || is.na(value[[1L]]) || !nzchar(trimws(value[[1L]]))
    if (empty && empty_ok) return(NULL)
    given <- function(limit) length(limit) == 1L && !is.na(limit)
    number <- if (length(value) == 1L) suppressWarnings(as.numeric(value)) else NA_real_
    if (is.finite(number) && omicWithin(number, at_least, at_most) && (!given(above) || number > above) &&
        (!whole || abs(number - round(number)) < 1e-9)) {
        return(NULL)
    }
    words <- omicNumberWords
    range <- if (given(at_least) && given(at_most)) {
        sprintf(" from %s to %s", words(at_least), words(at_most))
    } else {
        limits <- c(if (given(above)) sprintf("above %s", words(above)),
            if (given(at_least)) sprintf("of at least %s", words(at_least)),
            if (given(at_most)) sprintf("%s %s", if (given(above)) "at most" else "of at most", words(at_most)))
        if (length(limits)) paste0(" ", paste(limits, collapse = " and ")) else ""
    }
    entered <- if (empty) "nothing" else if (is.finite(number)) words(number) else as.character(value[[1L]])
    sprintf("Enter a %snumber%s. You entered: %s.", if (whole) "whole " else "", range, entered)
}

#' The line under a number box: the usual range and value, and that an entry outside the range is used all the same.
#' @param value The input's value.
#' @param min,max The usual range (the box's own limits); NULL or NA for none.
#' @param usual The usual value.
#' @param empty_means_auto TRUE when an empty box means automatic.
#' @return NULL, or the sentence.
#' @noRd
omicNumberHint <- function(value, min = NULL, max = NULL, usual = NULL, empty_means_auto = FALSE) {
    given <- function(limit) length(limit) == 1L && !is.na(limit)
    words <- omicNumberWords
    range <- if (given(min) && given(max)) sprintf("Usual range %s to %s.", words(min), words(max)) else
        if (given(min)) sprintf("Usually at least %s.", words(min)) else
        if (given(max)) sprintf("Usually at most %s.", words(max))
    number <- if (length(value) == 1L) suppressWarnings(as.numeric(value)) else NA_real_
    hint <- c(range, if (given(usual)) sprintf("Usual value %s.", words(usual)),
        if (empty_means_auto) "Empty means automatic.",
        if (is.finite(number) && !omicWithin(number, min, max)) {
            sprintf("Your value %s is outside the usual range; it is used as entered.", words(number))
        })
    if (length(hint)) paste(hint, collapse = " ")
}

# ------------------------------------------------------------------------------------------------
# The page script and the style rules.
# ------------------------------------------------------------------------------------------------

#' The page script and the style rules of the shared parts, added to the page once.
#' @noRd
pageFrameDependency <- function() {
    htmltools::singleton(shiny::tags$head(shiny::tags$style(shiny::HTML(pageFrameCss())),
        shiny::tags$script(shiny::HTML(pageFrameScript()))))
}

#' What only the browser can do: grey a button that appears after its sentence, copy the project path, move the focus
#' to the heading of the page a "go to" button opens, and keep a second Enter from starting whatever took the place of
#' a pressed button.
#' @noRd
pageFrameScript <- function() {
    "
  (function() {
    if (window.omicPageScript) return;
    window.omicPageScript = true;
    var held = null, going = null;
    // The tabs under a page's frame are its step list: each gets its number and the word of its state.
    function steps() {
      var moves = {peptide_checkpoint_panel: 'setup_import-optional_extra',
        peptide_checkpoint_save_panel: 'quality_control-more_extra'};
      Object.keys(moves).forEach(function(id) {
        var part = document.querySelector('[id$=' + id + ']'), slot = document.querySelector('[id$=' + moves[id] + ']');
        if (part && slot && part.parentNode !== slot) slot.appendChild(part);
      });
      document.querySelectorAll('[data-steps]').forEach(function(frame) {
        var states = JSON.parse(frame.getAttribute('data-steps'));
        var inner = frame.closest('.omic-substeps');
        var holder = inner || frame.closest('.tab-pane') || document;
        var list = Array.from(holder.querySelectorAll('ul.nav')).filter(function(ul) {
          return states.every(function(s) { return ul.querySelector(':scope > li > a[data-value=' + JSON.stringify(s.value) + ']'); });
        })[0];
        if (!list) return;
        if (!inner && !list.classList.contains('omic-steps')) list.classList.add('omic-steps');
        states.forEach(function(s, i) {
          var a = list.querySelector(':scope > li > a[data-value=' + JSON.stringify(s.value) + ']');
          var word = a.querySelector('.omic-step-word'), number = a.querySelector('.omic-step-n');
          if (!number) {
            number = document.createElement('span'); number.className = 'omic-step-n';
            a.insertBefore(number, a.firstChild);
          }
          if (!word) {
            word = document.createElement('span'); word.className = 'omic-step-word';
            a.appendChild(word);
          }
          if (number.textContent !== String(s.n || i + 1)) number.textContent = String(s.n || i + 1);
          if (word.textContent !== s.word) word.textContent = s.word;
          if (a.getAttribute('data-omic-state') !== s.state) a.setAttribute('data-omic-state', s.state);
        });
      });
    }
    function shown(el) { return !!el && el.isConnected && el.offsetParent !== null && !el.disabled; }
    function focus(el) { if (el) { if (!el.matches('button')) el.setAttribute('tabindex', '-1'); el.focus(); } }
    function headings(pane) {
      var all = Array.from(pane ? pane.querySelectorAll('h1, h2, h3, h4') : []);
      return all.filter(function(x) { return x.offsetParent !== null; });
    }
    function grey() {
      document.querySelectorAll('[data-omic-why]').forEach(function(why) {
        var button = document.getElementById(why.getAttribute('data-omic-why'));
        if (!button) return;
        if (why.textContent.trim()) {
          if (!button.disabled) button.disabled = true;
          if (!button.classList.contains('disabled')) button.classList.add('disabled');
          if (!button.hasAttribute('data-omic-off')) button.setAttribute('data-omic-off', '');
        } else if (button.hasAttribute('data-omic-off')) {
          button.removeAttribute('data-omic-off');
          button.disabled = false;
          button.classList.remove('disabled');
        }
      });
    }
    function land(late) {
      if (!going || !going.pane) return;
      var heading = headings(going.pane)[0] || (late ? going.pane : null);
      if (!heading) return;
      going = null;
      heading.setAttribute('data-omic-heading', '');
      focus(heading);
    }
    function keep() {
      if (!held || going) return;
      var el = held.el, was = held, active = document.activeElement;
      if (shown(el) && el.textContent === held.text) return;
      held = null;
      if (active && active !== document.body && active !== el) return;
      if (el.hasAttribute('data-omic-heading')) {
        var same = headings(was.pane).filter(function(x) { return x.textContent === was.text; })[0];
        if (same) { same.setAttribute('data-omic-heading', ''); focus(same); }
        return;
      }
      // Never onto a button that runs a step: the go button, which only opens a page, or else the bar's sentence.
      var next = Array.from(document.querySelectorAll('.omic-next button')).filter(shown)[0];
      focus(next || (was.bar && was.bar.querySelector('.omic-status')));
    }
    document.addEventListener('focusin', function(e) {
      var el = e.target;
      held = el.matches('.omic-bar button, .omic-next button, [data-omic-heading]')
        ? {el: el, text: el.textContent, bar: el.closest('.omic-bar'), pane: el.closest('.tab-pane')} : null;
    });
    document.addEventListener('mousedown', function(e) { if (held && e.target !== held.el) held = null; });
    document.addEventListener('click', function(e) {
      if (e.target.closest('.omic-next button')) {
        var wanted = going = {pane: null};
        held = null;
        // No tab opened (it is already open, or the server did not switch): forget it.
        setTimeout(function() { if (going === wanted && !wanted.pane) going = null; }, 3000);
      }
      var copy = e.target.closest('.omic-copy');
      if (!copy) return;
      var path = copy.parentElement.querySelector('.omic-path');
      function done() { copy.textContent = 'Copied'; setTimeout(function() { copy.textContent = 'Copy path'; }, 3000); }
      function select() {
        var range = document.createRange(), selection = window.getSelection();
        range.selectNodeContents(path);
        selection.removeAllRanges();
        selection.addRange(range);
        copy.textContent = 'Selected: press Ctrl+C';
      }
      if (navigator.clipboard && navigator.clipboard.writeText) {
        navigator.clipboard.writeText(path.textContent).then(done, select);
      } else {
        select();
      }
    }, true);
    if (window.jQuery) {
      window.jQuery(document).on('shown.bs.tab', function(e) {
        if (!going) return;
        var pane = document.querySelector(e.target.getAttribute('href'));
        going.pane = pane;
        setTimeout(function() { land(false); }, 50);
        setTimeout(function() { land(true); going = null; }, 1500);
      });
    }
    new MutationObserver(function() { steps(); grey(); land(false); keep(); }).observe(document.documentElement,
      {subtree: true, childList: true, characterData: true, attributes: true, attributeFilter: ['disabled', 'class', 'style']});
  })();
  "
}

#' The rules of the shared page parts, in both themes, with the colours of `appAccessibilityCss()`. The `.btn.btn`
#' selectors outrank that file's button colours, which would otherwise put white text on an outlined button.
#' @noRd
pageFrameCss <- function() {
    "
  .omic-where { display: flex; flex-wrap: wrap; gap: 2px 20px; align-items: center; margin-bottom: 8px; }
  .omic-path { overflow-wrap: anywhere; margin: 0 6px; }
  /* AdminLTE's .wrapper scrolls its own overflow, which stops the bar from sticking. All pages of the app share that
     one wrapper, so this applies to the whole app once any page in the document holds a bar: the window scrolls, and
     sideways overflow is still cut off. */
  .wrapper:has(.omic-bar) { height: auto; min-height: 100%; overflow-x: clip; overflow-y: visible; }
  .omic-card summary { display: list-item; cursor: pointer; text-decoration: underline; color: #23527c; }
  body.dark-mode .omic-card summary { color: #7fc4ff; }
  /* A card's amber or red advisory has its own ground: its summary takes the advisory's ink. */
  body div.omic-card div.alert summary { color: inherit; }
  /* Quality-control steps in rows of equal widths: up to 5 in one row, then 3, 4, 5 or 6 to a row. */
  .omic-substeps > .tabbable > .nav { display: grid; grid-auto-flow: column; grid-auto-columns: minmax(0, 1fr); gap: 4px; }
  .omic-substeps > .tabbable > .nav::before, .omic-substeps > .tabbable > .nav::after { display: none; }
  .omic-substeps > .tabbable > .nav > li { float: none; margin: 0; }
  .omic-substeps > .tabbable > .nav:has(> li:nth-child(6)) {
    grid-auto-flow: row; grid-template-columns: repeat(3, minmax(0, 1fr)); }
  .omic-substeps > .tabbable > .nav:has(> li:nth-child(7)) { grid-template-columns: repeat(4, minmax(0, 1fr)); }
  .omic-substeps > .tabbable > .nav:has(> li:nth-child(9)) { grid-template-columns: repeat(5, minmax(0, 1fr)); }
  .omic-substeps > .tabbable > .nav:has(> li:nth-child(11)) { grid-template-columns: repeat(6, minmax(0, 1fr)); }
  @media (max-width: 860px) {
    .omic-substeps > .tabbable > .nav, .omic-substeps > .tabbable > .nav:has(> li) { display: flex; overflow-x: auto; }
    .omic-substeps > .tabbable > .nav > li { flex: 0 0 170px; }
  }
  .omic-copy { background: transparent; color: inherit; border: 1px solid #767e88; border-radius: 3px; padding: 1px 8px; }
  .omic-next { display: flex; flex-wrap: wrap; gap: 6px 12px; align-items: center; margin: 8px 0 12px; padding: 8px 12px;
    border-left: 5px solid #1f6fa8; background: #fff; }
  .omic-next p { margin: 0; flex: 1 1 320px; }
  .omic-bar { position: sticky; top: 0; z-index: 1000; display: flex; flex-wrap: wrap; gap: 8px 10px; align-items: center;
    background: #fff; border: 1px solid #767e88; border-radius: 4px; padding: 8px 12px; margin: 10px 0 14px; }
  @media (max-height: 520px) { .omic-bar { position: static; } }
  /* In a narrow window a bar holding a warning is tall: it scrolls away instead of covering the settings. */
  @media (max-width: 600px) { .omic-bar:has(.ruv-design-warning) { position: static; } }
  .omic-bar .btn.btn { background: transparent; color: inherit !important; border: 1px solid #767e88; white-space: normal; }
  .omic-bar .omic-main .btn.btn, .omic-next .btn.btn { background: #1f6fa8; border-color: #1f6fa8; color: #fff !important;
    font-weight: 700; }
  .omic-bar .btn.btn:disabled, .omic-bar .btn.btn.disabled, .omic-bar .omic-main .btn.btn:disabled,
  .omic-bar .omic-main .btn.btn.disabled { background: #e3e6ea; color: #4a5057 !important; border: 1px dashed #767e88;
    font-weight: 400; opacity: 1; }
  .omic-status { flex: 1 1 100%; }
  /* Running, while R computes in the application's own process and cannot redraw: the press guard marks an accepted
     press of Run (.msr-pressed) and takes the mark off when the server has answered (done, refused, failed or a lost
     connection), so these words go with it and the server's own page shows again. */
  .tab-pane:has([id$=run_da_analysis].msr-pressed) .omic-next { visibility: hidden; }
  .tab-pane:has([id$=run_da_analysis].msr-pressed) [id$=da_card] > *,
  .tab-pane:has([id$=run_da_analysis].msr-pressed) [id$=bar_status] > * { display: none; }
  .tab-pane:has([id$=run_da_analysis].msr-pressed) [id$=da_card]::before {
    content: 'Running. The results appear here when it has finished.'; display: block; font-size: 20px; }
  .tab-pane:has([id$=run_da_analysis].msr-pressed) [id$=bar_status]::before {
    content: 'Running. Other buttons are paused until it has finished.'; font-weight: 700; }
  .tab-pane:has([id$=run_da_analysis].msr-pressed) .nav li.active > a .omic-step-word { font-size: 0; }
  .tab-pane:has([id$=run_da_analysis].msr-pressed) .nav li.active > a .omic-step-word::after {
    content: 'Running'; font-size: 12px; }
  /* after a finished run the next line holds the filled button */
  .omic-bar:has(.omic-tag-done) .omic-main .btn.btn { background: transparent; color: inherit !important;
    border-color: #767e88; font-weight: 400; }
  /* The step list: one numbered row, each step with its word. */
  .nav.omic-steps { display: flex; flex-wrap: wrap; gap: 4px; }
  .nav.omic-steps > li { float: none; flex: 1 1 100px; margin: 0; }
  .nav.omic-steps > li > a { height: 100%; border: 1px solid #767e88; }
  /* One row where the words fit (six or seven steps at 1024 wide); in a narrower window even rows, never one step
     alone: six as three and three, seven as four and three. */
  @media (max-width: 1200px) { .nav.omic-steps > li > a { padding-left: 8px; padding-right: 8px; } }
  @media (max-width: 900px) { .nav.omic-steps > li { flex-basis: calc(33.3% - 4px); } }
  @media (max-width: 1010px) { .nav.omic-steps:has(> li:nth-child(7)) > li { flex-basis: calc(25% - 4px); } }
  .omic-step-n { display: inline-block; min-width: 1.6em; font-weight: 700; }
  .omic-step-word { display: block; font-size: 12px; margin-top: 2px; }
  .omic-substeps .nav > li > a { height: 100%; border: 1px solid #767e88; }
  .nav a[data-omic-state=now] .omic-step-word { font-weight: 700; text-decoration: underline; }
  .omic-status > * { margin-right: 8px; }
  /* A warning in the message area: its own line, a refusal above it, the rest below. */
  .omic-status:has(> [id$=ruv_association_warning]) { display: flex; flex-wrap: wrap; align-items: center; }
  .omic-status > [id$=ruv_association_warning] { order: -1; flex: 1 1 100%; }
  .omic-status > [id$=ruv_association_warning]:empty { display: none; }
  .omic-status > [id$=bar_status]:has(.omic-tag-refused) { order: -2; flex: 1 1 100%; }
  .omic-status .ruv-design-warning p { margin: 0; }
  .omic-tag { display: inline-block; border-radius: 3px; padding: 1px 8px; font-weight: 700; color: #fff; }
  .omic-tag-not_ready { background: #8a5a00; }
  .omic-tag-ready { background: #1f6fa8; }
  .omic-tag-running { background: #17657d; }
  .omic-tag-done { background: #1e7b45; }
  .omic-tag-refused { background: #b33a2b; }
  .omic-tag-undone { background: #555c66; }
  .omic-tag-attention { background: #8a5a00; }
  .omic-card { border: 1px solid #767e88; border-left-width: 6px; border-radius: 4px; padding: 12px 14px; min-width: 0;
    overflow-x: auto; }
  .omic-card-done { border-left-color: #1e7b45; }
  .omic-card-refused { border-left-color: #b33a2b; }
  .omic-card-running { border-left-color: #17657d; }
  .omic-card-attention { border-left-color: #c98a1b; }
  .omic-card-undone { border-left-color: #555c66; }
  body.dark-mode .omic-next, body.dark-mode .omic-bar { background: #16213e; color: #e4e4e4; }
  body.dark-mode .omic-bar .btn.btn:disabled, body.dark-mode .omic-bar .btn.btn.disabled,
  body.dark-mode .omic-bar .omic-main .btn.btn:disabled, body.dark-mode .omic-bar .omic-main .btn.btn.disabled {
    background: #2d3a57; color: #c9d3e0 !important; }
  "
}
