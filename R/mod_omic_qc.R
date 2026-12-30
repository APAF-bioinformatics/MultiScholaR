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

# KIT-104 W5: the shared QC shell (kit-101 design 4.6), the frame of every omic's QC tab. It renders
# the well panel, the title and the tabset of `config$qc` (the lipid orchestrator's markup,
# mod_lipid_qc.R at d8f6dde4; proteomics' named groups, mod_prot_qc.R), starts the sub-tabs once
# (on the design's trigger, or when the state's class is the binding's with `auto_init`) and
# completes the tab on `complete_state`. The sub-tabs and group plugins are looked up by name in
# the plugin registry (`omicQcComponents()`) when they are called, so a test's namespace mock
# replaces them. The four shared sub-tabs are in mod_omic_qc_tabs.R; their computation is the
# core's (func_omics_qc_shared.R, `runWorkflowOmicsQcAction`). Recorded divergences from
# conventions/R-shiny.md: the wellPanel layout and the in-process or managed actions in place of
# ExtendedTask are kept, under the existing-code scope rule of conventions/R.md.

# ------------------------------------------------------------------------------------------------
# The click guard and the shared revert.
# ------------------------------------------------------------------------------------------------

#' Whether a QC sub-tab's button holds a click made after its server started (KIT-101 F-17, F-24).
#'
#' The QC sub-module servers start at the design; a click made before then is already in the input when the server
#' starts, and its observer's first run would run it. Called when the server starts, this records the click value then
#' present; the returned function is FALSE for that value only, so a later click runs as before (`ignoreInit` would also
#' drop a first click made in the same flush as the start). Only a live input can hold an earlier click.
#' @param input The sub-module's input.
#' @param id The button's input id.
#' @return A function of no arguments: TRUE when the button's value is not the one present at the start.
#' @noRd
qcClickAfterStart <- function(input, id) {
    at_start <- if (shiny::is.reactivevalues(input)) shiny::isolate(input[[id]])
    function() !identical(input[[id]], at_start)
}

#' VAL-1261: an omic's feature filter is applied once. When the current history already holds its state, a further press
#' is refused before anything is computed or saved: it would filter the filtered table. Revert, or a new import, takes the
#' state out of the history. A normalised table is left to its own refusal (KIT-194).
#' @param session The session (the notice is shown in it).
#' @param binding The omic's declaration binding.
#' @param manager The state owner.
#' @param state_name The state the filter commits.
#' @return TRUE when the press is refused.
#' @noRd
omicQcFilterAlreadyDone <- function(binding, manager, state_name) {
    history <- tryCatch(manager$getHistory(), error = function(error) NULL)
    at <- match(state_name, history)
    if (is.na(at)) return(FALSE)
    normalised <- tryCatch({
        assertOmicQcHeadNotNormalised(binding, manager)
        FALSE
    }, error = function(error) TRUE)
    if (normalised) return(FALSE)
    shiny::showNotification(omicQcAlreadyDoneText(length(history) - at + 1L), id = "qc_filter_done", type = "warning",
        duration = NULL)
    TRUE
}

#' What to do to run an applied filter again (VAL-1261): the same words at the press and in the action bar.
#' @param presses How many presses of Revert take the filter out of the history.
#' @noRd
omicQcAlreadyDoneText <- function(presses) {
    revert <- if (presses == 1L) "press 'Revert' first" else
        sprintf("press 'Revert' %d times first (this also undoes the later steps)", presses)
    paste0("The filter is already done. To use other settings, ", revert, ", then set them and press 'Apply Filter' again.")
}

#' Said by Revert when only the saved design is left.
#' @noRd
omicQcNothingToUndoText <- function() {
    "There is no quality control step left to undo. The data are as they were when the design was saved."
}

#' A QC sub-tab's Revert button: the state before the head selected without materialising it (KIT-075), the sub-tab's
#' results text saying so and its display cleared. A click made before the server started is not run (F-24). The
#' lipid intensity and duplicate reverts (mod_lipid_qc_intensity_server_helpers.R:85-124,
#' mod_lipid_qc_duplicates_server_helpers.R:488-550 at d8f6dde4) and the one trx borrows were this.
#' @param input,output The sub-tab's input and output.
#' @param button The Revert button's input id.
#' @param workflow_data The workflow bus.
#' @param results_output The output id of the sub-tab's results text.
#' @param clear Function of no arguments clearing the sub-tab's display.
#' @param log_label The log line's start ("Reverted lipid intensity filter to").
#' @param button_text The button's label while there is something to undo.
#' @return `input`, invisibly.
#' @noRd
registerOmicQcRevertObserver <- function(input, output, button, workflow_data, results_output, clear, log_label,
                                       button_text = "Revert") {
    # G1-34: the proteomics Undo (question, floor at the saved design, off with nothing to undo).
    # G3-02: the button names the step it undoes; the finalise's keeps the guard's own "Undo last step (<step>)".
    label <- if (identical(button_text, "Revert")) omicQcRevertLabel else TRUE
    if (identical(button_text, "Revert")) omicQcRevertWhy(output, button, workflow_data)
    installQcUndoGuard(input, button, workflow_data, label_button = label, accept = qcClickAfterStart(input, button),
        nothing_text = omicQcNothingToUndoText(), undo = function() {
        tryCatch({
            history <- workflow_data$state_manager$getHistory()
            if (length(history) <= 1) stop("No previous state to revert to.")
            previous <- history[[length(history) - 1]]
            # The rule of `qcUndoPlan`, for a press without a session (a unit test of the wiring).
            if (qcUndoBelowFloor(previous)) {
                shiny::showNotification(omicQcNothingToUndoText(), id = "qc_nothing_to_undo", type = "warning")
                return(invisible(NULL))
            }
            selectWorkflowStateReference(workflow_data$state_manager, previous)
            shiny::removeNotification("qc_filter_done")
            title <- qcUndoStepTitle(previous)
            output[[results_output]] <- shiny::renderText(paste("Undone. The table is now at:",
                if (is.na(title)) previous else title))
            clear()
            logger::log_info(paste(log_label, previous))
            shiny::showNotification("Undone.", type = "message")
        }, error = function(e) {
            message <- paste("Error reverting:", e$message)
            logger::log_error(message)
            shiny::showNotification(message, type = "error")
        })
    })
    invisible(input)
}

# ------------------------------------------------------------------------------------------------
# The page layout (lipidomics, metabolomics, transcriptomics): the numbered step list, the next line's facts and the
# parts the sub-tabs' action bars share. ALL WORDING IS A PROPOSAL.
# ------------------------------------------------------------------------------------------------

#' The bar's sentence of a Revert button: why it is off, when there is no step to undo (the guard turns it off); else
#' empty. It has a value from the start, so that it keeps no turning circle.
#' @noRd
omicQcRevertWhy <- function(output, button, workflow_data, session = shiny::getDefaultReactiveDomain()) {
    why <- function() {
        none <- tryCatch(identical(qcUndoLabel(workflow_data$state_manager), "Nothing to undo on this tab"),
            error = function(e) FALSE)
        if (none) "Revert is off. There is no step to undo yet." else ""
    }
    state <- if (is.null(session)) function() "" else shiny::reactivePoll(1000, session, why, why)
    output[[paste0(button, "_why")]] <- shiny::renderText(state())
    omicKeepWhyCurrent(output, paste0(button, "_why"))
}

#' "Revert (<step>)" from the Undo guard's "Undo last step (<step>)".
#' @noRd
omicQcRevertLabel <- function(label) {
    step <- regmatches(label, regexec("^Undo last step \\((.*)\\)$", label))[[1L]]
    if (length(step) == 2L) sprintf("Revert (%s)", step[[2L]]) else "Revert"
}

#' The saved history of the omic's state owner, read again every second and at every head change. One per session
#' and omic.
#' @noRd
omicQcHistory <- function(session, workflow_data, omic_type) {
    read <- function() {
        manager <- shiny::isolate(workflow_data$state_manager)
        tryCatch(as.character(unlist(manager$getHistory())), error = function(e) character(0))
    }
    key <- paste0("qc_history_", omic_type)
    if (is.null(session$userData[[key]])) {
        seen <- shiny::reactivePoll(1000, session, function() paste(read(), collapse = " "), read)
        session$userData[[key]] <- shiny::reactive({
            workflow_data$state_update_trigger
            workflow_data$tab_status
            seen()
            read()
        })
    }
    session$userData[[key]]
}

#' A value the sub-tabs and the page share: what failed last (`failed`) or what the duplicate search found
#' (`duplicates`). One per session, omic and name.
#' @noRd
omicQcShared <- function(session, omic_type, name) {
    key <- paste0("qc_", name, "_", omic_type)
    if (is.null(session$userData[[key]])) session$userData[[key]] <- shiny::reactiveVal(NULL)
    session$userData[[key]]
}

#' Remembers that a step failed, on the table it failed on, so that the card and the next line say so until the table
#' changes or the step is pressed again. Returns a function of the message (NULL clears).
#' @noRd
omicQcFailureRecorder <- function(session, workflow_data, omic_type, title) {
    failed <- omicQcShared(session, omic_type, "failed")
    function(message) {
        history <- tryCatch(as.character(unlist(shiny::isolate(workflow_data$state_manager)$getHistory())),
            error = function(e) character(0))
        # a queued step may be refused after the module has ended: nobody reads the card then, and the step's own
        # refusal notice, which follows this call, must still be given
        tryCatch(failed(if (!is.null(message)) list(title = title, message = message, history = history)),
            error = function(e) logger::log_debug("QC failure not kept, the session has ended: {conditionMessage(e)}"))
    }
}

#' The failure of `title` on the present history, or NULL.
#' @noRd
omicQcFailureOf <- function(failed, title, history) {
    if (identical(failed$title, title) && identical(failed$history, history)) failed$message
}

#' Whether the finish stands: it is in the history and no undo of a later step has set quality control back since
#' (`markStepsUndone()`), which the Finalise press then answers.
#' @noRd
omicQcFinishHolds <- function(workflow_data, history, prefix) {
    paste0(prefix, "_qc_complete") %in% history && !identical(workflow_data$tab_status[["quality_control"]], "pending")
}

#' What a duplicate search found that still holds: "4 IDs occur more than once.", or NULL (no search, none found, or
#' the table has changed since).
#' @param searched The search as `omicQcShared(..., "duplicates")` keeps it. @param history The history now.
#' @noRd
omicQcDuplicatesFound <- function(searched, history) {
    n <- searched$total
    if (length(n) == 1L && n > 0L && identical(searched$history, history)) {
        sprintf("%d %s more than once.", as.integer(n), if (n == 1L) "ID occurs" else "IDs occur")
    }
}

#' Keeps that `title`'s filter left nothing, on the history it then has, for the card, the step list and the next line.
#' @noRd
omicQcRecordEmpty <- function(session, workflow_data, omic_type, title) {
    omicQcShared(session, omic_type, "empty")(list(title = title,
        history = tryCatch(as.character(unlist(shiny::isolate(workflow_data$state_manager)$getHistory())),
            error = function(e) NULL)))
}

#' The title of the filter that left nothing, while the history is the one it left, or NULL.
#' @noRd
omicQcEmptyOf <- function(empty, history) {
    if (identical(empty$history, history)) empty$title
}

#' The bar's word and sentence, and the card, of a filter that left nothing.
#' @noRd
omicQcEmptyBar <- function(title) {
    omicBarStatusUi("attention", sprintf("Press Revert (%s), then change the settings.", title), "Nothing left")
}

#' @noRd
omicQcEmptyHead <- function(title, noun) {
    omicQcCardHead(sprintf("%s removed every %s", title, noun),
        sprintf("No result to carry on with. Press Revert (%s), change the settings, then press Apply Filter again.", title))
}

#' The quality-control tabs of an omic with what each saves and what its main button is called.
#' @return A data frame: `title`, `component`, `state` (the state name its step saves, or NA), `button`, `filter`
#'   (TRUE for the recommended steps).
#' @noRd
omicQcPageSteps <- function(config) {
    prefix <- config$binding$binding$prefix
    trx <- identical(config$binding$binding$omic_type, "transcriptomics")
    tabs <- unlist(lapply(config$qc$groups, `[[`, "tabs"), recursive = FALSE)
    component <- vapply(tabs, `[[`, "", "component")
    saved <- c(omic_qc_intensity = "_intensity_filtered", omic_qc_duplicates = "_duplicates_resolved",
        trx_qc_filter = "_expression_filtered", omic_qc_samples = "_samples_removed", omic_qc_finalize = "_qc_complete")
    button <- c(omic_qc_intensity = "Apply Filter", omic_qc_duplicates = "Resolve Duplicates",
        omic_qc_itsd = "Analyse Internal Standards", trx_qc_filter = "Apply Filter", omic_qc_samples = "Check Samples",
        trx_qc_compare = "Show Figures", omic_qc_finalize = "Finalise QC")
    recommended <- if (trx) "trx_qc_filter" else c("omic_qc_intensity", "omic_qc_duplicates")
    data.frame(title = vapply(tabs, `[[`, "", "title"), component = component,
        state = unname(ifelse(component %in% names(saved), paste0(prefix, saved[component]), NA)),
        button = unname(button[component]), filter = component %in% recommended)
}

#' Each quality-control step's state from the history: `done`, `now`, `optional`, `not_done` (passed over),
#' `skipped` (left out of a finished quality control), `not_recorded` (finished by a session whose history does not say)
#' or `needed` (the finalise). Exactly one step is `now` until the
#' quality control is finished.
#' @param steps `omicQcPageSteps()`. @param history State names. @param finished Whether quality control is finished.
#' @param nothing Components whose search found nothing to do.
#' @param first A component that is to be done before anything else, or NULL.
#' @return `steps` with `status`, and the attribute `now` (row number, or NA).
#' @noRd
omicQcStepList <- function(steps, history, finished = FALSE, nothing = character(), first = NULL) {
    done <- !is.na(steps$state) & steps$state %in% history
    last <- nrow(steps)
    # a session marked finished without the finish in its history does not tell which steps were left out
    recorded <- done[[last]]
    finished <- finished || done[[last]]
    done[[last]] <- finished
    wanted <- steps$filter & !steps$component %in% nothing
    status <- ifelse(done, "done", "optional")
    now <- NA_integer_
    applied <- max(0L, which(done & steps$filter))
    if (finished) {
        status[wanted & !done] <- if (recorded) "skipped" else "not_recorded"
    } else {
        open <- which(wanted & !done & seq_len(last) > applied)
        now <- if (length(open)) open[[1L]] else last
        # RNA's duplicate genes are looked for before the Expression Filter, until a search finds none
        duplicates <- match("omic_qc_duplicates", steps$component)
        if ("trx_qc_filter" %in% steps$component && !is.na(duplicates) && applied == 0L && !done[[duplicates]] &&
            !"omic_qc_duplicates" %in% nothing) now <- duplicates
        if (length(first)) now <- match(first, steps$component)
        status[wanted & !done & seq_len(last) < applied] <- "not_done"
        status[[last]] <- "needed"
        status[[now]] <- "now"
        if (length(first)) done[[now]] <- FALSE
    }
    steps$status <- status
    attr(steps, "now") <- now
    steps
}

#' What the next line is told about the quality-control page: the page's state and the sub-step its sentence starts
#' from, chosen so that the sentence names the step the list marks "Do this now".
#' @param list `omicQcStepList()`. @param open The open tab's title. @param running Whether a step of this page runs.
#' @param box The label of a number box that holds an entry the filter refuses, or NULL.
#' @param failed Whether the open tab's step failed on the present table.
#' @param remove The words of the removal button now.
#' @param empty The filter that left nothing (`omicQcEmptyOf()`), or NULL.
#' @param found `omicQcDuplicatesFound()`. @param none Whether a search that still holds found no duplicate.
#' @noRd
omicQcPageValue <- function(list, open, has_data, running = FALSE, box = NULL, failed = FALSE, found = NULL,
    none = FALSE, empty = NULL, remove = "Remove Selected Samples") {
    at <- match(open %||% list$title[[1L]], list$title, nomatch = 1L)
    now <- attr(list, "now")
    value <- function(state, step, ...) c(base::list(state = state, button = list$button[[step]]),
        if (state != "not_ready") base::list(step = list$title[[step]]), base::list(...))
    if (!has_data) return(value("not_ready", at))
    if (running) return(value("running", at))
    component <- list$component[[at]]
    named <- function(value, button) {
        value$button <- button
        value
    }
    if (!is.null(empty)) {
        return(named(value("refused", match(empty, list$title), variant = "empty", from = list$title[[at]]),
            sprintf("Revert (%s)", empty)))
    }
    # a refused removal is mended by another choice of samples, so its sentence names Remove, not Check Samples
    if (failed && component == "omic_qc_samples") return(named(value("refused", at, variant = "removal"), remove))
    if (failed) return(value("refused", at, variant = "failed"))
    if (is.na(now)) return(value("done", nrow(list)))
    # What the app knows about duplicate IDs: on their own tab, the search or the resolution is named until it is done.
    filtered <- any(list$component == "trx_qc_filter" & list$status == "done")
    duplicates <- match("omic_qc_duplicates", list$component)
    if (!is.na(duplicates) && list$status[[duplicates]] != "done" && (!filtered || !is.null(found)) && !none &&
        list$component[[now]] != "omic_qc_finalize" &&
        (component == "omic_qc_duplicates" ||
            (now == duplicates && (!is.null(found) || any(list$component == "trx_qc_filter"))))) {
        button <- if (is.null(found)) "Detect Duplicates" else "Resolve Duplicates"
        return(c(base::list(state = "ready", button = button, step = list$title[[duplicates]],
            variant = if (is.null(found)) "detect" else "found", from = list$title[[at]]),
            if (!is.null(found)) base::list(found = found)))
    }
    # A step that only shows something, has nothing to do, or is applied leads on to the step the list marks.
    if (list$status[[at]] == "done" || component %in% c("omic_qc_itsd", "omic_qc_samples", "trx_qc_compare",
        "omic_qc_duplicates")) {
        # the step the list marks is elsewhere: the next line has a button that goes there
        return(if (now == 1L) value("ready", 1L, from = list$title[[at]]) else value("done", now - 1L))
    }
    if (component == "omic_qc_intensity" && !is.null(box)) return(value("refused", at, box = box))
    # RNA's sentence about duplicate genes stands only while the app does not know whether there are any
    known <- !is.na(duplicates) && (none || list$status[[duplicates]] == "done")
    if (known && any(list$component == "trx_qc_filter")) return(value("ready", at, searched = TRUE))
    value("ready", at)
}

#' Why a button of the quality-control page must wait for a running step, or NULL.
#' @param session The sub-tab's session. @param own A pattern of the button's own operations.
#' @param prefix The omic's state prefix (for its finalise).
#' @noRd
omicQcBusyReason <- function(session, own = NULL, prefix) {
    if (omicQcFinalising(session, prefix)) return("The Finalise QC step is still running.")
    running <- workflowSessionRunningStep(session)
    if (is.null(running) || workflowManagedQuietStale(running$operation %||% "")) return(NULL)
    if (!is.null(own) && grepl(own, running$operation %||% "")) return("This step is already running.")
    sprintf("The %s is still running.", workflowStepName(running))
}

#' Why no quality-control step can run on the head state: there is none, or it is normalised (KIT-194). NULL when one
#' can.
#' @noRd
omicQcHeadReason <- function(workflow_data, config) {
    workflow_data$state_update_trigger
    workflow_data$tab_status
    meta <- tryCatch(config$binding$read_metadata(workflow_data$state_manager), error = function(e) NULL)
    if (is.null(meta)) return("The design is not saved yet.")
    tryCatch({
        assertOmicQcHeadNotNormalised(config$binding$binding, workflow_data$state_manager)
        NULL
    }, error = function(e) if (inherits(e, "omic_qc_input_normalised")) conditionMessage(e))
}

#' The bar's word and sentence of one sub-tab: running, refused, done, not ready or ready.
#' @param title The step's name. @param running Whether this step runs. @param done Whether the history holds it.
#' @param ready_text What the bar says before the run.
#' @param off The step's button sentence while it is off (`omicBarStatusUi()`).
#' @noRd
omicQcBarStatus <- function(title, running, done, ready_text, has_data = TRUE, failed = FALSE, off = NULL) {
    if (running) return(omicBarStatusUi("running", sprintf(
        "Running %s. Started %s. Other buttons are paused until it has finished.", title, format(Sys.time(), "%H:%M"))))
    if (!has_data) return(omicBarStatusUi("not_ready"))
    if (failed) return(omicBarStatusUi("refused", "The reason is below."))
    if (done) return(omicBarStatusUi("done", "The result is below."))
    omicBarStatusUi("ready", ready_text, off = off)
}

#' The head of a sub-tab's result card: a headline and the lines under it.
#' @noRd
omicQcCardHead <- function(headline, lines = NULL) {
    shiny::tagList(shiny::tags$h3(headline), lapply(Filter(nzchar, lines), shiny::tags$p))
}

#' The card head of a step that failed.
#' @noRd
omicQcFailedHead <- function(title, message) {
    omicQcCardHead(sprintf("%s was not done", title), c(message, "The table was not changed."))
}

#' A sub-tab's result card: the head drawn by the server (`<id>-card`), the figures and tables, and today's text
#' output closed under "Details". The card is layout, so a new state never builds the figures again.
#' @noRd
omicQcCardUi <- function(ns, ..., details = NULL) {
    testid(shiny::div(class = "omic-card", shiny::uiOutput(ns("card")), ...,
        if (!is.null(details)) shiny::tags$details(shiny::tags$summary("Details"), details)), "omic-result-card")
}

#' The first line of a filter's result: how many features stayed and went, per assay where there are several, and
#' the samples.
#' @param stats `Assay`, `Original`, `Filtered`, `Removed`. @param noun The feature in words.
#' @param samples The number of samples of the run, or NULL when not known.
#' @noRd
omicQcKeptLine <- function(title, stats, noun, samples = NULL) {
    count <- function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)
    line <- sprintf("%s done: %s of %s %ss kept, %s removed", title, count(sum(stats$Filtered)),
        count(sum(stats$Original)), noun, count(sum(stats$Removed)))
    if (nrow(stats) > 1L) line <- paste0(line, " (", paste(sprintf("%s: %s of %s kept, %s removed", stats$Assay,
        vapply(stats$Filtered, count, ""), vapply(stats$Original, count, ""), vapply(stats$Removed, count, "")),
        collapse = "; "), ")")
    paste0(line, if (length(samples)) sprintf(", %d samples", samples), ".")
}

# ------------------------------------------------------------------------------------------------
# The plugin registry.
# ------------------------------------------------------------------------------------------------

#' The QC plugin registry: each component a qc group or tab names (`config$qc$groups`), with its module pair (`ui`,
#' `server`: function names, looked up when called) and how the shell calls it (`call`):
#' - `shared`: the four shared sub-tabs, `ui(id, config)` and `server(id, workflow_data, omic_type, experiment_label,
#'   config)`;
#' - `plugin`: trx's expression filter, `ui(id)` and `server(id, workflow_data, omic_type, experiment_label)`;
#' - `group`: proteomics' group plugins, `ui(id, <route_arg> = route)` and `server(id, workflow_data,
#'   experiment_paths, omic_type, experiment_label)` (mod_prot_qc.R:140-141, :176-182);
#' - `subtab`: proteomics' 17 sub-tabs, which their group plugin starts.
#' @return A named list by component id.
#' @noRd
omicQcComponents <- function() {
    pair <- function(stem, call, route_arg = NULL) {
        list(ui = paste0("mod_", stem, "_ui"), server = paste0("mod_", stem, "_server"), call = call,
            route_arg = route_arg)
    }
    shared <- c("omic_qc_intensity", "omic_qc_duplicates", "omic_qc_itsd", "omic_qc_samples", "omic_qc_finalize")
    components <- c(stats::setNames(lapply(shared, pair, "shared"), shared),
        list(trx_qc_filter = pair("trx_qc_filter", "plugin"), trx_qc_compare = pair("trx_qc_compare", "plugin"),
            prot_qc_peptide = pair("prot_qc_peptide", "group", "workflowType"),
            prot_qc_protein = pair("prot_qc_protein", "group", "workflow_type")))
    stems <- unique(unlist(lapply(omicGuiProteomicsQc()$groups, function(group) {
        vapply(group$tabs, `[[`, "", "component")
    })))
    c(components, stats::setNames(lapply(stems, pair, "subtab"), stems))
}

#' One registry entry by component id.
#' @noRd
omicQcComponent <- function(id) {
    components <- omicQcComponents()
    if (!is.character(id) || length(id) != 1L || !id %in% names(components)) {
        cli::cli_abort("{.val {id}} is not a QC component.", class = "omic_gui_config_invalid")
    }
    components[[id]]
}

# ------------------------------------------------------------------------------------------------
# The tabset and the start.
# ------------------------------------------------------------------------------------------------

#' The groups of `qc` shown on `route`, each with its tabs on that route; a group with none is not shown (proteomics'
#' peptide group on TMT and LFQ, mod_prot_qc.R:98-133).
#' @noRd
omicQcRouteGroups <- function(qc, route) {
    groups <- lapply(qc$groups, function(group) {
        group$tabs <- Filter(function(tab) route %in% tab$routes, group$tabs)
        group
    })
    Filter(function(group) length(group$tabs) > 0L, groups)
}

#' Whether the duplicate IDs have been resolved.
#' @noRd
omicQcDuplicatesDone <- function(history, prefix) paste0(prefix, "_duplicates_resolved") %in% history

#' What the bar of RNA's Expression Filter tab says before the filter is run: the same as the next line, which asks for
#' the duplicate genes first until a search found none or they are resolved.
#' @noRd
omicTrxFilterReadyText <- function(found, history) {
    none <- identical(found$total, 0L) && identical(utils::head(history, length(found$history)), found$history)
    if (none || omicQcDuplicatesDone(history, "trx")) return("Recommended. Press Apply Filter.")
    "Recommended. Resolve duplicate genes (only if an ID occurs twice), then apply the Expression Filter."
}

#' The line above the quality-control tabs (G4-11): what has to be done.
#' @noRd
omicQcGuide <- function(omic_type) {
    switch(omic_type,
        proteomics = "Work from left to right. Apply or skip each step; a step you leave out is named at the end.",
        lipidomics = , metabolomics = paste("Work from left to right. Only the last tab, Finalise QC, is required; the others",
            "are recommended checks."),
        transcriptomics = paste("1 Duplicate Genes (if a gene ID occurs twice). 2 Expression Filter (recommended).",
            "3 Sample Quality and 4 Before and After: optional checks. 5 Finalise QC: press it to continue."),
        "")
}

#' Which of the omic's steps the history holds (G4-11).
#' @noRd
omicQcStepStatus <- function(history, omic_type, route = NULL, skipped = character()) {
    titles <- qcStepTitles(omic_type, route)
    if (!length(titles)) return("")
    missing <- qcStepsNotApplied(history, omic_type, route, skipped)
    done <- setdiff(unname(titles), missing)
    # a step that was skipped, by the user or because there was nothing for it to do, is not "not done"
    left <- unname(titles[intersect(names(titles), skipped)])
    missing <- setdiff(missing, left)
    paste0("Done: ", if (length(done)) paste(done, collapse = ", ") else "none", ".",
        if (length(left)) paste0(" Skipped: ", paste(left, collapse = ", "), "."), " Not done: ",
        if (length(missing)) paste(missing, collapse = ", ") else "none", ".")
}

#' A mark on each tab whose step is done (G4-11), as a style rule: the tabs themselves are not redrawn. The mark is the
#' word "done" after the tab's title.
#' @param history,omic_type,route,skipped As `omicQcStepStatus()`.
#' @param scope The id of the element that holds the tabs, so that another omic's tabs of the same name stay unmarked.
#' @return A `<style>` tag, or NULL when no step is done.
#' @noRd
omicQcDoneMarks <- function(history, omic_type, scope, route = NULL, skipped = character()) {
    done <- setdiff(unname(qcStepTitles(omic_type, route)), qcStepsNotApplied(history, omic_type, route, skipped))
    if (!length(done)) return(NULL)
    selectors <- paste(sprintf('#%s a[data-value="%s"]::after', scope, done), collapse = ", ")
    shiny::tags$style(shiny::HTML(paste0(selectors, ' { content: " (done)"; font-size: 85%; opacity: 0.8; }')))
}

# While R computes in the application's own process the page cannot redraw, so "Running" is set from the browser, as
# Differential abundance sets it: the press guard marks an accepted press (.msr-pressed) and takes the mark off when the
# server has answered. "Finish anyway" stands in a question that closes at once, so its press marks the Finalise tab.
#' The style and script that say "Running" on a sub-tab of the quality-control page from the accepted press on.
#' @noRd
omicQcRunningUi <- function() {
    pressed <- paste(sprintf("[id$=-%s].msr-pressed", c("apply_filter", "resolve_duplicates", "remove_samples",
        "finalize_qc")), collapse = ", ")
    pane <- sprintf(".omic-substeps .tab-pane:is(:has(%s), .omic-qc-pressed)", pressed)
    shiny::tagList(
        shiny::tags$style(shiny::HTML(paste(c(
            sprintf(".tab-pane:has(.omic-substeps :is(%s, .omic-qc-pressed)) .omic-next { visibility: hidden; }", pressed),
            sprintf("%1$s [id$=-card] > *, %1$s [id$=-bar_status] > * { display: none; }", pane),
            sprintf(paste("%s [id$=-card]::before { content: 'Running. The results appear here when it has finished.';",
                "display: block; font-size: 20px; }"), pane),
            sprintf(paste("%s [id$=-bar_status]::before { content: 'Running. Other buttons are paused until it has",
                "finished.'; font-weight: 700; }"), pane),
            sprintf(".omic-substeps > .tabbable:is(:has(%s), :has(.omic-qc-pressed)) .nav .active .omic-step-word { font-size: 0; }",
                pressed),
            sprintf(paste(".omic-substeps > .tabbable:is(:has(%s), :has(.omic-qc-pressed)) .nav .active .omic-step-word::after",
                "{ content: 'Running'; font-size: 12px; }"), pressed)), collapse = "\n"))),
        shiny::tags$script(shiny::HTML(paste(
            "$(document).on('click', '[id$=-finalize_without_filter]', function() {",
            "  var button = document.getElementById(this.id.replace(/finalize_without_filter$/, 'finalize_qc'));",
            "  var pane = button && button.closest('.tab-pane');",
            "  if (!pane) return;",
            "  pane.classList.add('omic-qc-pressed');",
            # an idle of earlier work can follow the press at once, so the mark goes only when the page has been quiet
            "  var worked = false, quiet = 0, timer = setInterval(function() {",
            "    if (document.documentElement.classList.contains('shiny-busy')) { worked = true; quiet = 0; return; }",
            "    quiet += 100;",
            "    if ((worked && quiet >= 1000) || quiet >= 3000) {",
            "      clearInterval(timer); pane.classList.remove('omic-qc-pressed');",
            "    }",
            "  }, 100);",
            "});", sep = "\n"))))
}

#' The QC tabset on `route`: the flat tabs of an unnamed group (lipid, metab, trx; mod_lipid_qc.R:119-125), or one
#' `tabPanel(<group title>, <group plugin UI>)` per named group (proteomics, mod_prot_qc.R:121-142).
#' @param ns The shell's namespace function.
#' @param config The omic's GUI configuration.
#' @param route The route shown.
#' @noRd
omicQcTabsetUi <- function(ns, config, route) {
    qc <- config$qc
    tabset_id <- if (length(qc$tabset_id) > 1L) qc$tabset_id[[route]] else qc$tabset_id
    panels <- lapply(omicQcRouteGroups(qc, route), function(group) {
        if (is.null(group$id)) {
            return(lapply(group$tabs, function(tab) {
                component <- omicQcComponent(tab$component)
                ui <- omicGuiFunction(component$ui)
                if (identical(component$call, "shared")) ui(ns(tab$id), config) else ui(ns(tab$id))
            }))
        }
        component <- omicQcComponent(group$component)
        ui <- omicGuiFunction(component$ui)
        list(shiny::tabPanel(group$title, do.call(ui, c(list(ns(group$id)),
            stats::setNames(list(route), component$route_arg)))))
    })
    tabset <- do.call(shiny::tabsetPanel, c(list(id = ns(tabset_id)), unlist(panels, recursive = FALSE)))
    # the flat steps stand as one numbered row of equal widths; a group plugin (proteomics) lays out its own
    if (is.null(qc$groups[[1L]]$id)) {
        shiny::div(class = "omic-substeps", omicQcRunningUi(), shiny::uiOutput(ns("qc_steps")), tabset)
    } else tabset
}

#' The step list of the sub-tabs, what the shell's next line reads about this page, and the next line's "Open step"
#' button.
#' @noRd
registerOmicQcPage <- function(output, session, workflow_data, config) {
    omic <- config$shell$omic_type
    prefix <- config$binding$binding$prefix
    steps <- omicQcPageSteps(config)
    history <- omicQcHistory(session, workflow_data, omic)
    failed <- omicQcShared(session, omic, "failed")
    searched <- omicQcShared(session, omic, "duplicates")
    empty <- omicQcShared(session, omic, "empty")
    listing <- shiny::reactive({
        found <- searched()
        # a search that found none holds while the history has only grown since
        none <- identical(found$total, 0L) && identical(utils::head(history(), length(found$history)), found$history)
        saved <- history()
        if (!omicQcFinishHolds(workflow_data, saved, prefix)) saved <- setdiff(saved, paste0(prefix, "_qc_complete"))
        # RNA resolves duplicate genes before the Expression Filter, so duplicates found are the step to do
        first <- if (!is.null(omicQcDuplicatesFound(found, history())) && "trx_qc_filter" %in% steps$component &&
            !any(endsWith(history(), "_expression_filtered"))) "omic_qc_duplicates"
        # a finish that stood and was set back by an undo of a later step is what is left to do
        if (paste0(prefix, "_qc_complete") %in% history() && !paste0(prefix, "_qc_complete") %in% saved) {
            first <- "omic_qc_finalize"
        }
        # a filter that left nothing is still the step to do
        gone <- omicQcEmptyOf(empty(), history())
        if (!is.null(gone)) first <- steps$component[[match(gone, steps$title)]]
        omicQcStepList(steps, saved, identical(workflow_data$tab_status[["quality_control"]], "complete"),
            if (none) "omic_qc_duplicates", first)
    })
    # a new import starts with nothing failed and nothing searched, though its saved steps have the same names
    shiny::observeEvent(workflow_data$analysis_restart, {
        failed(NULL)
        searched(NULL)
        empty(NULL)
    }, ignoreInit = TRUE)
    output$qc_steps <- shiny::renderUI(omicSubStepsUi(data.frame(value = listing()$title, state = listing()$status)))
    page <- shiny::reactive({
        list <- listing()
        has_data <- tryCatch(!is.null(config$binding$read_metadata(workflow_data$state_manager)), error = function(e) FALSE)
        step <- workflowSessionRunningStep(session)
        operation <- step$operation %||% ""
        running <- omicQcFinalising(session, prefix) ||
            (grepl("filter|duplicate|sample", operation) && !grepl("correlation", operation) &&
                !workflowManagedQuietStale(operation))
        open <- session$input[[config$qc$tabset_id]] %||% steps$title[[1L]]
        box <- if (has_data && "omic_qc_intensity" %in% steps$component) {
            omicQcIntensityBoxProblem(workflow_data, config, session$input[["intensity-min_values_per_group"]],
                session$input[["intensity-min_groups"]])$box
        }
        found <- searched()
        none <- identical(found$total, 0L) && identical(utils::head(history(), length(found$history)), found$history)
        chosen <- length(session$input[["samples-samples_to_remove"]])
        omicQcPageValue(list, open, has_data, running, box, !is.null(omicQcFailureOf(failed(), open, history())),
            omicQcDuplicatesFound(found, history()), none, omicQcEmptyOf(empty(), history()), omicQcRemoveLabel(chosen))
    })
    shiny::observe(setOmicPageState(workflow_data, "quality_control", page()))
    shiny::observeEvent(workflow_data$omic_page_go, {
        step <- workflow_data$omic_page_go$step
        if (length(step) == 1L && step %in% steps$title) {
            shiny::updateTabsetPanel(session, config$qc$tabset_id, selected = step)
        }
    })
    invisible(page)
}

#' Start the QC tab's sub-tab servers (or group plugins) shown on `route`, in the configuration's order: the shared
#' sub-tabs and trx's filter under their tab ids (mod_lipid_qc.R:57-85), proteomics' groups under their group ids
#' (mod_prot_qc.R:163-201). The shell calls this once.
#' @param workflow_data,experiment_paths,omic_type,experiment_label The QC tab's arguments.
#' @param config The omic's GUI configuration.
#' @param route The route the tab runs on.
#' @return NULL, invisibly.
#' @noRd
startOmicQcSubtabs <- function(workflow_data, experiment_paths, omic_type, experiment_label, config, route) {
    for (group in omicQcRouteGroups(config$qc, route)) {
        if (!is.null(group$id)) {
            server <- omicGuiFunction(omicQcComponent(group$component)$server)
            server(group$id, workflow_data, experiment_paths, omic_type, experiment_label)
            next
        }
        for (tab in group$tabs) {
            component <- omicQcComponent(tab$component)
            server <- omicGuiFunction(component$server)
            if (identical(component$call, "shared")) {
                server(tab$id, workflow_data, omic_type, experiment_label, config)
            } else {
                server(tab$id, workflow_data, omic_type, experiment_label)
            }
        }
    }
    invisible(NULL)
}

# ------------------------------------------------------------------------------------------------
# The shell.
# ------------------------------------------------------------------------------------------------

#' The QC tab's UI: the well panel with the title and the slot the server renders the tabset into (mod_lipid_qc.R
#' :38-51, mod_prot_qc.R:37-50).
#' @param id Module id (the QC tab's).
#' @param config An omic GUI configuration (`omicGuiConfig()`).
#' @noRd
mod_omic_qc_ui <- function(id, config) {
    validateOmicGuiConfig(config)
    ns <- shiny::NS(id)
    shiny::tagList(shiny::fluidRow(shiny::column(12, shiny::wellPanel(
        shiny::h3(config$qc$title),
        shiny::uiOutput(ns("dynamic_qc_tabs"))))))
}

#' The QC tab's server: the tabset once the tab is ready, the sub-tabs started once, and the completion.
#' @param id Module id.
#' @param workflow_data The workflow bus.
#' @param experiment_paths The experiment's project paths (proteomics' groups take them).
#' @param omic_type,experiment_label The tab's omic and label, passed to the sub-tabs.
#' @param qc_trigger The design's QC trigger (a reactive), TRUE once the design is saved.
#' @param config An omic GUI configuration (`omicGuiConfig()`).
#' @noRd
mod_omic_qc_server <- function(id, workflow_data, experiment_paths, omic_type, experiment_label, qc_trigger = NULL,
    config) {
    validateOmicGuiConfig(config)
    shiny::moduleServer(id, function(input, output, session) {
        # The route the tab shows; proteomics' tests read it by this name (test-perf107-audit.R).
        qc_workflow_type <- shiny::reactiveVal(NULL)
        registerOmicQcShell(output, session, workflow_data, experiment_paths, omic_type, experiment_label, qc_trigger,
            config, qc_workflow_type, start = function(route) {
                startOmicQcSubtabs(workflow_data, experiment_paths, omic_type, experiment_label, config, route)
            })
    })
}

#' The shell's server inside its module session, in the orchestrators' order (mod_lipid_qc.R:87-161,
#' mod_prot_qc.R:69-218).
#' - Ready: with one route, when the binding's `read_metadata` answers (else the design alert); with several
#'   (proteomics), when the route is known (`route`, set at priority 100 from the owner on the trigger and the state
#'   update, mod_prot_qc.R:81-88).
#' - Start once: on `qc_trigger() == TRUE`, or with `auto_init` when the metadata's class is the binding's.
#' - Completion: with a `complete_state` on the route, when that state exists (mod_prot_qc.R:204-216).
#' @param route The shell's `qc_workflow_type` reactiveVal.
#' @param start `function(route)`, the sub-tabs' start.
#' @noRd
registerOmicQcShell <- function(output, session, workflow_data, experiment_paths, omic_type, experiment_label,
    qc_trigger, config, route, start) {
    ns <- session$ns
    qc <- config$qc
    read_metadata <- config$binding$read_metadata
    class <- config$binding$binding$class
    routes <- config$shell$routes
    by_route <- length(routes) > 1L
    started <- shiny::reactiveVal(FALSE)

    if (by_route) {
        # State-owner adoption does not change the scientific workflow type: the tabset's DOM is kept when only the
        # owner changes. The native WorkflowState changes its field in place during the design; the trigger notifies.
        shiny::observe({
            if (is.function(qc_trigger)) qc_trigger()
            workflow_data$state_update_trigger
            route(workflow_data$state_manager$workflow_type)
        }, priority = 100)
    } else {
        route(routes[[1L]])
    }

    # KIT-075: the state's metadata answers whether there is data; no object is read.
    has_data <- function() tryCatch(
        !is.null(workflow_data$state_manager) && !is.null(read_metadata(workflow_data$state_manager)),
        error = function(e) FALSE)
    # The owner stays the same object while the design puts data into it, so a page that was opened before then is told
    # when the data appear. It is drawn again only from "no data", so that later steps do not rebuild the sub-tabs.
    waiting <- new.env(parent = emptyenv())
    appeared <- shiny::reactiveVal(0L)
    if (!by_route) shiny::observe({
        workflow_data$state_update_trigger
        workflow_data$tab_status
        if (is.function(qc_trigger)) qc_trigger()
        if (isTRUE(waiting$for_data) && has_data()) {
            waiting$for_data <- FALSE
            appeared(shiny::isolate(appeared()) + 1L)
        }
    })

    output$dynamic_qc_tabs <- shiny::renderUI({
        if (by_route) {
            # UX A44: the steps depend on the route chosen at import and have nothing behind them before the design
            # is saved (the sub-tabs start then), so until then the tab says what to do.
            if (!started()) {
                return(shiny::div(class = "alert alert-info", shiny::icon("info-circle"),
                    " Quality control opens after you import your data and save the design. The steps shown here depend on the route chosen at import."))
            }
            shiny::req(route())
        } else {
            appeared()
            there <- has_data()
            waiting$for_data <- !there
            if (!there) {
                return(shiny::div(class = "alert alert-info", shiny::icon("info-circle"),
                    " Please complete the 'Design' step first. QC tabs will appear here once data is available."))
            }
        }
        shiny::tagList(shiny::tags$p(omicQcGuide(config$shell$omic_type)),
            shiny::uiOutput(ns("qc_step_status")), omicQcTabsetUi(ns, config, route()))
    })

    # G4-11: which steps are done. The sub-tabs commit steps on their own, so the history is looked at on a timer and
    # the line is drawn again only when it changed.
    step_history <- function() tryCatch(as.character(unlist(shiny::isolate(workflow_data$state_manager)$getHistory())),
        error = function(e) NULL)
    history_seen <- shiny::reactivePoll(3000, session, function() paste(step_history(), collapse = " "), step_history)
    output$qc_step_status <- shiny::renderUI({
        history <- history_seen()
        if (is.null(history)) return(NULL)
        on_route <- if (by_route) route() else NULL
        skipped <- qcSkippedSteps(shiny::isolate(workflow_data$state_manager))
        # the step list's words replace the "(done)" marks on the pages that have it
        shiny::tagList(if (by_route) omicQcDoneMarks(history, config$shell$omic_type, ns("dynamic_qc_tabs"), on_route, skipped),
            shiny::helpText(omicQcStepStatus(history, config$shell$omic_type, on_route, skipped)))
    })
    if (!by_route) registerOmicQcPage(output, session, workflow_data, config)

    start_once <- function() {
        if (shiny::isolate(started())) return(invisible(NULL))
        on_route <- if (by_route) shiny::isolate(workflow_data$state_manager$workflow_type) else routes[[1L]]
        logger::log_info(paste(config$shell$label, "QC: starting the sub-modules on", on_route %||% "no route"))
        start(on_route)
        started(TRUE)
    }

    # The design's trigger starts the sub-modules once.
    shiny::observeEvent(qc_trigger(), {
        shiny::req(qc_trigger() == TRUE)
        start_once()
    }, ignoreNULL = TRUE, once = TRUE)

    # Or the state: once its class is the binding's (BUG-10: the flag is read in isolation, so this runs once per
    # state-manager appearance).
    if (isTRUE(qc$auto_init)) {
        shiny::observe({
            shiny::req(workflow_data$state_manager)
            current <- tryCatch(read_metadata(workflow_data$state_manager), error = function(e) NULL)
            if (!is.null(current) && identical(current$class, class) && !shiny::isolate(started())) start_once()
        })
    }

    # The completion: the route's final state reached (proteomics, `completeProtQcWorkflowStatus`).
    if (length(qc$complete_state) > 0L) {
        shiny::observeEvent({
            state <- unname(qc$complete_state[route() %||% ""])
            if (length(state) != 1L || is.na(state)) {
                NULL
            } else if (inherits(workflow_data$state_manager, "DIAStateAdapter")) {
                workflow_data$state_update_trigger
                # KIT-247 (F2): the active history only, so a design saved again that set QC aside is not re-completed.
                if (state %in% diaStateHistory(workflow_data$state_manager)) TRUE else NULL
            } else {
                workflow_data$state_manager$states[[state]]
            }
        }, {
            logger::log_info("Final QC state reached. Quality Control module is ready.")
            completeProtQcWorkflowStatus(workflow_data)
        })
    }

    invisible(NULL)
}
