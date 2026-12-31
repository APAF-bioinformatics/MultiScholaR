# KIT-078: the lipidomics and metabolomics tabs on the managed worker. One runner per omic per session drives a tab's
# actions in order over `installWorkflowManagedStep`, the proteomics modules' state machine. Under a managed application
# (`workflowSessionApplication`) a tab asks for the runner and dispatches its declarations; with no runner (non-Linux, no
# managed application, a test) the same tab runs the same declarations in process through their wrappers.

#' Install the omic's runner on a managed session. An unmanaged session gets none.
#' @param session The omic's module session.
#' @param workflow_data The omic's bus.
#' @param omic_type `lipidomics` or `metabolomics`.
#' @param experiment_label,experiment_paths The publication context of every action.
#' @return The runner (also kept on the session for `workflowOmicsManagedActions`), or NULL.
#' @noRd
installWorkflowOmicsActions <- function(session, workflow_data, omic_type, experiment_label, experiment_paths) {
    if (is.null(workflowSessionApplication(session))) return(NULL)
    runner <- new.env(parent = emptyenv())
    run <- new.env(parent = emptyenv())
    start <- function() {
        action <- run$actions[[run$index]]
        if (is.function(action$before)) action$before()
        # KIT-111 D3: an action that names its input (a re-run's source) passes it; the others call as before.
        if (is.null(action$input)) step$apply(action$parameters, action$operation, action$context) else
            step$apply(action$parameters, action$operation, action$context, action$input)
    }
    begin <- function(actions, done, failed, dropped = NULL) {
        run$actions <- actions
        run$index <- 1L
        run$done <- done
        run$failed <- failed
        run$dropped <- dropped
        run$retried <- FALSE
        start()
    }
    delivered <- function() {
        run$index <- run$index + 1L
        if (run$index <= length(run$actions)) return(start())
        # A step that saves has run since one was dropped, so that notice is no longer true.
        if (isTRUE(run$dropped_told) && !is_picture(list(actions = run$actions))) {
            run$dropped_told <- FALSE
            shiny::removeNotification("workflow_step_dropped")
        }
        done <- run$done
        run$actions <- NULL
        if (is.function(done)) done()
        # A tab's own sequence (`done` starting the next) comes before a click that waited.
        advance()
    }
    # GUI audit A111-01: actions given as a function are resolved when they start, not when they are queued, so a click
    # that waited reads what the action before it left (in process the click is handled after that run).
    resolve <- function(actions) if (is.function(actions)) actions() else actions
    is_picture <- function(waiting) isTRUE(attr(waiting$actions, "workflow_picture"))
    # The queue is a plain list, so a saving step that starts to wait is announced to what reads the running step.
    enqueue <- function(waiting) {
        run$queued <- c(run$queued, waiting)
        changed <- session$userData$workflow_steps_changed
        if (!is_picture(waiting[[1L]]) && is.function(changed)) changed(shiny::isolate(changed()) + 1L)
    }
    advance <- function() {
        queued <- run$queued
        if (!length(queued) || !is.null(shiny::isolate(step$active()))) return(invisible(NULL))
        run$queued <- queued[-1L]
        actions <- tryCatch(resolve(queued[[1L]]$actions), error = function(error) error)
        if (!inherits(actions, "error")) return(begin(actions, queued[[1L]]$done, queued[[1L]]$failed, queued[[1L]]$dropped))
        # What can no longer start is told as its own failure; the next that waited has its turn.
        if (is.function(queued[[1L]]$failed)) queued[[1L]]$failed(actions)
        advance()
    }
    step <- installWorkflowManagedStep(session, NULL, workflow_data, NULL,
        publication = list(experiment_label = experiment_label, experiment_paths = experiment_paths, omic_type = omic_type),
        ui = list(notification = paste0(omic_type, "_action_working"), label = paste(omic_type, "step"), delivered = delivered,
            failed = function(error) {
                # VAL-1184 D3: diagnostics that went stale (the table did not change) are asked for once more; a second
                # stale result in a row is the quiet failure.
                if (inherits(error, "workflow_managed_stale_diagnostics") && !isTRUE(run$retried)) {
                    run$retried <- TRUE
                    return(start())
                }
                queued <- run$queued
                run$queued <- NULL
                runner$unwritable <- !is.null(workflowPathFailureSentence(conditionMessage(error)))
                # Its own notice: a refusal is taken away once no step runs, and this is said when the step has just ended.
                if (any(!vapply(queued, is_picture, logical(1)))) {
                    run$dropped_told <- TRUE
                    shiny::showNotification(workflowDroppedText(runner$unwritable), id = "workflow_step_dropped", type = "warning", duration = NULL)
                }
                if (is.function(run$failed)) run$failed(error)
                # KIT-082: what was waiting is dropped and told, so that a display does not wait for ever. The failure is not
                # theirs, so a display asks again (`dropped`).
                for (waiting in queued) {
                    if (is.function(waiting$dropped)) waiting$dropped() else if (is.function(waiting$failed)) waiting$failed(error)
                }
            }),
        deliver = function(result) shiny::isolate(run$actions[[run$index]]$deliver(result)),
        read_result = readManagedOmicsResult)
    runner$step <- step
    #' Run a tab's actions in order: `done()` after the last, `failed(error)` if one fails (the step has reported it).
    #' `dropped()`, when given, replaces `failed` if another action's failure drops these before they start. `actions` may
    #' be a function giving the list, called when the actions start.
    runner$run <- function(actions, done = NULL, failed = NULL, dropped = NULL) {
        waiting <- list(list(actions = actions, done = done, failed = failed, dropped = dropped))
        if (runner$retrying()) {
            # A publication that failed is retried from the action it stopped at; its science is never recomputed. The same
            # actions are that retry, and the first request's callbacks finish it. Anything else waits its turn.
            operations <- function(list) vapply(list, function(action) action$operation, character(1))
            resolved <- resolve(actions)
            if (length(resolved) && !identical(operations(resolved), operations(run$actions))) enqueue(waiting)
            return(start())
        }
        # The tab's button can be pressed while another tab's action runs (the pre-normalisation figures, opening the tab).
        if (!is.null(shiny::isolate(step$active()))) {
            enqueue(waiting)
            return(invisible(NULL))
        }
        begin(resolve(actions), done, failed, dropped)
    }
    step$queued_saves <- function() any(!vapply(run$queued, is_picture, logical(1)))
    #' Stop the running action at the user's request: its worker is stopped, nothing of it is kept, and what waited is dropped.
    runner$cancel <- function() {
        omicNormRunEnds(runner)
        run$queued <- NULL
        run$actions <- NULL
        run$done <- NULL
        step$cancel("cancelled")
    }
    #' A failed publication waiting for its retry.
    runner$retrying <- function() !is.null(shiny::isolate(step$pending())) && length(run$actions) > 0L
    runner$progress <- function(message) {
        # A retry runs under the first request's progress, which its callbacks close.
        if (runner$retrying()) return(list(set = function(...) invisible(NULL), inc = function(...) invisible(NULL), close = function(...) invisible(NULL)))
        progress <- shiny::Progress$new(session, min = 0, max = 1)
        progress$set(message = message, value = 0)
        progress
    }
    runner$displays <- shiny::reactiveValues()
    runner$requested <- character()
    runner$failures <- list()
    # The Normalisation run's flag: set where a run's sequence starts, cleared where it finishes or is cancelled, and in any
    # case once no action is active (a failure, a refused start, a replaced project), so that no path leaves it set.
    runner$sequence <- shiny::reactiveVal(FALSE)
    shiny::observe(if (runner$sequence() && is.null(step$active())) runner$sequence(FALSE))
    session$userData$workflow_omics_actions[[omic_type]] <- runner
    runner
}

#' A Normalisation run's sequence starts or ends on the omic's runner (NULL, in process: nothing to mark).
#' @noRd
omicNormRunBegins <- function(runner) if (is.function(runner$sequence)) runner$sequence(TRUE)

#' @noRd
omicNormRunEnds <- function(runner) if (is.function(runner$sequence)) runner$sequence(FALSE)

#' One display from the worker, asked for once per key by the render that shows it (KIT-082). The render reads the entry, so
#' it runs again when the action delivers it.
#' @param runner The omic's runner.
#' @param key What identifies this display.
#' @param operation,parameters The registered operation.
#' @param read `function(result)` giving what the render keeps.
#' @return The entry, or NULL while the worker has not delivered it. A failure gives `list(message =)`.
#' @noRd
workflowOmicsDisplay <- function(runner, key, operation, parameters, read = function(result) result$display) {
    # A failed or dropped request brings the render back through this.
    runner$displays[[".asked"]]
    entry <- runner$displays[[key]]
    if (!is.null(entry)) return(entry)
    # A failure is shown once: the next time the render runs it asks again, as an in-process render would compute again.
    failure <- runner$failures[[key]]
    if (!is.null(failure)) {
        runner$failures[[key]] <- NULL
        return(list(message = failure))
    }
    # The render comes back when the retry clears it.
    if (!is.null(runner$step$pending())) {
        return(list(message = if (isTRUE(runner$unwritable)) paste("An earlier step's files could not be written: the project",
            "folder's path is too long for Windows, so pressing that step's button again will not help.") else
            "An earlier step's files could not be written. Press that step's button again; this display follows."))
    }
    if (key %in% runner$requested) return(NULL)
    runner$requested <- c(runner$requested, key)
    again <- function() shiny::isolate({
        runner$requested <- setdiff(runner$requested, key)
        runner$displays[[".asked"]] <- (runner$displays[[".asked"]] %||% 0L) + 1L
    })
    shiny::isolate(runner$run(workflowPictureActions(list(omicsManagedProduct(operation, parameters,
        function(result) runner$displays[[key]] <- read(result)))),
        failed = function(error) {
            runner$failures[[key]] <- conditionMessage(error)
            again()
        }, dropped = again))
    NULL
}

#' The final-QC PCA from the worker.
#' @return `list(plot =)`, NULL while it is being drawn, or `list(message =)` on a failure.
#' @noRd
workflowOmicsFinalPca <- function(binding, runner, manager, state, color, shape) {
    key <- paste0("final-pca-", digest::digest(list(state, color, shape), algo = "sha256"))
    workflowOmicsDisplay(runner, key, paste0(binding$prefix, "_final_pca"), list(state = state, grouping_variable = color, shape_variable = shape),
        function(result) if (is.null(result$display$plot)) result$display else list(plot = resolveWorkflowStateValue(manager$.context, result$display$plot)))
}

#' A volcano widget generator for a managed session: the tab's Glimma output builder keeps its messages, and this gives it the
#' worker's page in place of the widget.
#' @return A function with the generator's arguments.
#' @noRd
workflowOmicsVolcanoPageFactory <- function(binding, runner, manager) {
    function(da_results_list, selected_contrast, selected_assay, da_q_val_thresh) {
        key <- paste0("volcano-", digest::digest(list(manager$.context$snapshot$da_results$entity_id, selected_contrast, selected_assay, as.numeric(da_q_val_thresh)), algo = "sha256"))
        entry <- workflowOmicsDisplay(runner, key, paste0(binding$prefix, "_volcano_page"),
            list(contrast = selected_contrast, assay = selected_assay, qvalue = as.numeric(da_q_val_thresh)),
            # `list(page = NULL)` would read as an absent entry.
            function(result) if (is.null(result$display$page) && is.null(result$display$message)) list(unavailable = TRUE) else result$display)
        if (is.null(entry)) return(shiny::div(class = "alert alert-info", style = "margin: 20px;", "Preparing the interactive plot..."))
        if (!is.null(entry$message)) stop(entry$message, call. = FALSE)
        if (isTRUE(entry$unavailable)) return(NULL)
        shiny::tags$iframe(srcdoc = daVolcanoPageDocument(rawToChar(hydrateSavedWorkflowEntity(manager$.context$store, entry$page)$bytes)),
            style = "width:100%;height:820px;border:0;", title = paste("Interactive volcano", selected_contrast))
    }
}

#' The texts said while a managed step holds the application (DRAFT wording for the owner): a press would be refused.
#' @noRd
workflowBusyTexts <- function() list(
    figures = paste("The Normalisation tab is still making its figures. This can take a minute or more. You can run the",
        "differential analysis when they have finished."),
    da = "The differential analysis is already running. Its result will appear on this page.",
    step = "Another step is still running. You can run the differential analysis when it has finished.",
    press = "Another step is still running, so nothing was done. Press the button again when it has finished.",
    same = "This step is already running. Its result will appear when it has finished.")

#' The managed step running on this session, of any tab and any omic, or NULL. Every step registers itself
#' (`installWorkflowManagedStep`); read in a reactive context, the caller follows each step's start and end.
#' @return `list(label, operation)` or NULL.
#' @noRd
workflowSessionRunningStep <- function(session) {
    data <- if (!is.null(session) && is.environment(session$userData)) session$userData
    if (is.null(data$workflow_steps_changed)) return(NULL)
    data$workflow_steps_changed()
    quiet <- NULL
    for (step in data$workflow_steps) {
        action <- step$active()
        if (is.null(action)) next
        running <- list(label = step$label, operation = action$operation)
        if (!workflowManagedQuietStale(running$operation %||% "")) return(running)
        # A step that saves and waits behind a picture holds the application as if it were running.
        if (is.function(step$queued_saves) && step$queued_saves()) return(list(label = step$label, operation = "queued"))
        quiet <- quiet %||% running
    }
    quiet
}

#' The server's half of the greyed buttons (`registerOmicCommitButtonState`): a press that would change the data, the
#' project or the session while a managed step runs, made before the page greyed the button or on a button that is not
#' greyed, is told so and must change nothing. A `workflowManagedQuietStale` step does not refuse it.
#' A step that saves and is queued behind a quiet one refuses too (`workflowSessionRunningStep`).
#' @param session The session.
#' @param any_step Whether a quiet step refuses too (loading a session replaces what every step reads).
#' @param own A pattern of the pressed button's own operations: its second press is told that it is already running.
#' @return TRUE when the press is refused.
#' @noRd
workflowPressRefused <- function(session = shiny::getDefaultReactiveDomain(), any_step = FALSE, own = NULL) {
    running <- shiny::isolate(workflowSessionRunningStep(session))
    if (is.null(running) || (!any_step && workflowManagedQuietStale(running$operation %||% ""))) return(FALSE)
    text <- if (!is.null(own) && grepl(own, running$operation %||% "")) workflowBusyTexts()$same else
        workflowPressRefusalText(workflowStepName(running))
    workflowShowRefusal(text)
    TRUE
}

#' The name of the running step for a message: an omic's runner has one label for all its steps, so the operation names it.
#' @noRd
workflowStepName <- function(running) {
    label <- running$label
    operation <- as.character(running$operation %||% "")
    if (!length(label) || !grepl("^(proteomics|lipidomics|metabolomics|transcriptomics|integration) step$", label)) return(label)
    names <- c("figures|composite_figure|final_pca|diagnostics|metrics" = "figure drawing", "(^|[_-])da([_-]|$)" = "differential analysis",
        "pearson|correlation" = "correlation filter", "ruv_covariates" = "RUV-III covariates step",
        "_export" = "export", "normali[sz]|log2|itsd|tmm" = "normalisation", "ruv" = "RUV step",
        "duplicate" = "duplicate removal", "filter" = "filter")
    found <- names[vapply(names(names), grepl, logical(1), x = operation)]
    if (!length(found)) return(label)
    sub("step$", found[[1L]], label)
}

#' The refusal of a press, naming the step waited for by its label.
#' @noRd
workflowPressRefusalText <- function(label) {
    if (!length(label) || !nzchar(label[[1L]])) return(workflowBusyTexts()$press)
    sprintf("The %s is still running, so nothing was done. Press the button again when it has finished.", label[[1L]])
}

#' A refusal stays on screen until it is closed, and a repeated one replaces it.
#' @noRd
workflowShowRefusal <- function(text) {
    workflowNoteRefusal(shiny::getDefaultReactiveDomain())
    shiny::showNotification(text, id = "workflow_press_refused", type = "warning", duration = NULL)
}

#' Remembers that a refusal is on screen, so that only then is one taken away.
#' @noRd
workflowNoteRefusal <- function(session) {
    if (!is.null(session) && is.environment(session$userData)) session$userData$workflow_refusal_shown <- TRUE
}

#' Said when a queued step is dropped because the one before it failed.
#' @noRd
workflowDroppedText <- function(unwritable = FALSE) {
    paste("A step that was waiting did not run, because the step before it did not finish.", if (unwritable)
        "The project folder's path is too long for Windows, so pressing its button again will not help." else
        "Press its button again.")
}

#' Marks actions that only draw: they save nothing, so their wait in the queue refuses no press.
#' @noRd
workflowPictureActions <- function(actions) structure(actions, workflow_picture = TRUE)

#' Why the differential analysis cannot be run while `running` (`workflowSessionRunningStep`) holds the application.
#' @noRd
workflowDaBusyText <- function(running) {
    if (is.null(running)) return(NULL)
    texts <- workflowBusyTexts()
    operation <- as.character(running$operation %||% "")
    if (identical(running$label, "DA publication") || grepl("(^|[_-])(da|DA)([_-]|$)", operation)) return(texts$da)
    if (identical(operation, "normalization-qc-figures") || workflowManagedQuietStale(operation)) return(texts$figures)
    texts$step
}

#' The omic's runner on the current session, or NULL when the tab runs in process.
#' @noRd
workflowOmicsManagedActions <- function(omic_type) {
    session <- shiny::getDefaultReactiveDomain()
    if (is.null(session)) return(NULL)
    session$userData$workflow_omics_actions[[omic_type]]
}

#' A state-producing tab step as a managed action: the declaration's parameters and the module's commit.
#' @param step `omics*Step`.
#' @param config The state's configuration.
#' @param deliver `function(result)` with `readManagedOmicsResult`'s value, in the owner's scope.
#' @param before Optional function run just before the action is dispatched.
#' @noRd
omicsManagedCommit <- function(step, config, deliver, before = NULL) {
    list(operation = step$operation, parameters = step$parameters, before = before, deliver = deliver,
        context = list(state_name = step$state_name, config = config, description = step$description))
}

#' A managed action that commits nothing: a product-only declaration, the figures, the DA export.
#' @noRd
omicsManagedProduct <- function(operation, parameters, deliver, before = NULL) {
    list(operation = operation, parameters = parameters, before = before, deliver = deliver, context = NULL)
}

#' Run one of the binding's publication operations in process on the head and copy what it staged to the experiment's
#' directories (what `publishWorkflowOmicsResult` does for the worker). KIT-110 D5: `runTrxPublicationInProcess`
#' (mod_trx_norm.R at d5244ffe), resolved through `binding$publications` (`c(<name after the prefix>, <handler>)` each).
#' @param binding The omic's binding.
#' @param manager The session's state owner.
#' @param operation The registered name (`<prefix>_<name>`: `trx_qc_figures`, ...).
#' @param parameters The operation's parameters.
#' @param experiment_paths The experiment's directories, by role.
#' @return The operation's display.
#' @noRd
runWorkflowOmicsPublicationInProcess <- function(binding, manager, operation, parameters, experiment_paths) {
    entry <- Filter(function(p) identical(paste0(binding$prefix, "_", p[[1L]]), operation), binding$publications)
    if (!length(entry)) cli::cli_abort("unknown {binding$omic_type} publication {.val {operation}}", class = "workflow_operation_parameters")
    directory <- tempfile(paste0(binding$prefix, "-publication-"))
    dir.create(directory, recursive = TRUE)
    on.exit(unlink(path.expand(as.character(directory)), recursive = TRUE, expand = FALSE), add = TRUE)
    request <- list(operation = operation, directory = directory, parameters = parameters,
        input_references = list(state = getWorkflowStateReference(manager)))
    done <- withWorkflowStateScope(manager, function() get(entry[[1L]][[2L]], mode = "function")(manager, request, NULL))
    staged <- file.path(directory, "omics-publication")
    for (role in list.dirs(staged, full.names = FALSE, recursive = FALSE)) {
        target <- experiment_paths[[role]]
        if (is.null(target)) next
        dir.create(target, recursive = TRUE, showWarnings = FALSE)
        # KIT-052: a copy that fails (a path over 259 characters, Windows long paths disabled) is named, not lost.
        copyWorkflowFolder(file.path(staged, role), target, "the publication's files could not be copied into the project")
        if (identical(role, "gene_qc_dir")) trxRemoveOtherDisplayTable(file.path(staged, role), target)
    }
    done$display
}

#' The filtering metrics a managed step's worker saved, for the figures the tab draws (`updateLipidFiltering`,
#' `updateMetaboliteFiltering`).
#' @return The metrics, or NULL when the worker could not compute them.
#' @noRd
readWorkflowOmicsFilteringMetrics <- function(manager, result) {
    reference <- result$display$filtering_metrics
    if (is.null(reference)) return(NULL)
    resolveWorkflowStateValue(manager$.context, reference)
}

#' A QC step that commits a state and draws the filtering-progress figure (KIT-104 D6; the intensity filter and the
#' duplicate resolution, mod_lipid_qc_intensity_server_helpers.R:241-260 and mod_lipid_qc_duplicates_server_helpers.R
#' :256-268 at b423b764, the same in metab; those files were deleted by KIT-104 W5). On a runner: the managed commit, and the figure from the worker's metrics. In process:
#' the reference step, and the figure from the committed state read for this action only. The tab holds no object.
#' @param binding The omic's declaration binding.
#' @param workflowData The omic's bus (`state_manager`, `config_list`).
#' @param step `omicsIntensityFilterStep` or `omicsDuplicateResolutionStep`.
#' @param deliver `function(result, figure)`: `result` is `list(value, reference)`, the declaration's value and the
#'   committed state's reference; `figure()` draws the figure, when the tab draws it.
#' @param draw `function(arguments)` drawing the figure from `list(theObject =)` or `list(theObject = NULL, metrics =)`.
#' @param failed `function(error)` for a managed action's failure (the step has reported it). In process an error is
#'   raised to the caller, as the tabs' observers handle it.
#' @noRd
runWorkflowOmicsQcAction <- function(binding, workflowData, step, deliver, draw, failed = NULL) {
    runner <- workflowOmicsManagedActions(binding$omic_type)
    if (!is.null(runner)) {
        actions <- list(omicsManagedCommit(step, workflowData$config_list, function(result) {
            deliver(list(value = result$value, reference = result$stateReference), function() {
                metrics <- readWorkflowOmicsFilteringMetrics(workflowData$state_manager, result)
                if (is.null(metrics)) stop("the worker computed no filtering metrics")
                draw(list(theObject = NULL, metrics = metrics))
            })
        }))
        # KIT-194 (A02, B01): on a session owner a press queued behind a running action is judged when it starts, on the
        # head it will read; with any other manager the guard is a no-op and the list is passed as before.
        if (inherits(workflowData$state_manager, "DIAStateAdapter")) {
            queued <- actions
            actions <- function() {
                assertOmicQcHeadNotNormalised(binding, workflowData$state_manager)
                queued
            }
        }
        runner$run(actions, failed = failed)
        return(invisible(NULL))
    }
    run <- runWorkflowOmicsReferenceStep(workflowData$state_manager, step, workflowData$config_list)
    deliver(list(value = run$value, reference = run$reference), function() {
        draw(list(theObject = readWorkflowOmicsState(binding, workflowData$state_manager, run$reference)))
    })
    invisible(NULL)
}

#' The ITSD selection's feature ids from the candidates the tab's tables showed: the table's row indices per assay, read
#' without the matrix (`itsd_candidate_ids`, kept when the tables are built).
#' @return Feature ids per assay with a selection, or NULL with none.
#' @noRd
omicsManualItsdFeatureIds <- function(selections, candidates, addLog = function(entry) invisible(entry)) {
    selected <- list()
    for (assay in names(selections)) {
        rows <- selections[[assay]]
        if (is.null(rows) || !length(rows) || is.null(candidates[[assay]])) next
        selected[[assay]] <- candidates[[assay]][rows]
        addLog(paste("Assay", assay, ":", length(selected[[assay]]), "ITSD features selected"))
    }
    if (length(selected)) selected
}

#' The log step's start line (KIT-172): the text of earlier releases above offset 0 ("Applying log2 transformation
#' (offset: 1 )"), the offset left out at plain log2.
#' @noRd
omicsLog2StartText <- function(offset) {
    if (isTRUE(offset == 0)) "Applying log2 transformation" else paste("Applying log2 transformation (offset:", offset, ")")
}

#' Counts per assay in words: "10 (LCMS_Pos) and 2 (LCMS_Neg)".
#' @noRd
omicsLog2CountWords <- function(counts) {
    parts <- sprintf("%d (%s)", as.integer(unlist(counts)), names(counts))
    if (length(parts) <= 1L) return(paste(parts, collapse = ""))
    paste(paste(parts[-length(parts)], collapse = ", "), "and", parts[[length(parts)]])
}

#' What the log step reports after it ran (KIT-172), in process and on the worker: at offset 0 (the result value holds
#' `nonpositive`) one log line with the counts per assay of values set to missing; when the between-sample method is
#' `scale` and log2 values below 0 were written, the `scale` warning as a log line and a notification of type
#' "warning". Above offset 0 nothing (the result value is that of earlier releases).
#' @param value The log2 operation's result value.
#' @param normMethod The between-sample method of the run.
#' @param addLog The tab's log.
#' @param warn `function(text)`, the notification.
#' @noRd
omicsLog2ReportResult <- function(value, normMethod, addLog, warn) {
    if (is.null(value$nonpositive)) return(invisible(FALSE))
    texts <- omicGuiLog2Texts()
    per_assay <- vapply(names(value$nonpositive), function(assay) sprintf("%s %d non-positive, %d non-finite", assay,
        as.integer(value$nonpositive[[assay]][["nonpositive"]]), as.integer(value$nonpositive[[assay]][["nonfinite"]])), "")
    addLog(sprintf(texts[["nonpositive_log"]], paste(per_assay, collapse = "; ")))
    if (identical(normMethod, "scale") && sum(unlist(value$negative_log)) > 0) {
        text <- sprintf(texts[["scale_warning"]], omicsLog2CountWords(value$negative_log))
        addLog(paste("Warning:", text))
        warn(text)
    }
    invisible(TRUE)
}

#' The internal-standard counts per assay as the saved parameters and the report say them (G1-16); NULL for a step that
#' recorded no per-assay outcome.
#' @param applied_per_assay,counts_per_assay The step's per-assay fields.
#' @noRd
omicsItsdUsedPerAssayText <- function(applied_per_assay, counts_per_assay) {
    if (!length(applied_per_assay)) return(NULL)
    paste(vapply(names(applied_per_assay), function(assay) {
        if (!isTRUE(applied_per_assay[[assay]])) return(sprintf("%s 0 (internal-standard normalisation was not applied)", assay))
        sprintf("%s %d", assay, as.integer(counts_per_assay[[assay]] %||% 0L))
    }, character(1)), collapse = "; ")
}

#' What the normalisation page says, and keeps saying, about the internal standards of the last run (G1-16; DRAFT
#' wording): one line per assay, and with method None a line per assay that had no standard.
#' @param itsd The step's `itsd` result element. @param norm_method The run's between-sample method.
#' @noRd
omicsItsdPageLines <- function(itsd, norm_method) {
    assays <- names(itsd$applied_per_assay)
    applied <- vapply(assays, function(assay) isTRUE(itsd$applied_per_assay[[assay]]), logical(1))
    lines <- vapply(assays, function(assay) {
        if (!applied[[assay]]) {
            return(sprintf("%s: 0 internal standards used. Internal-standard normalisation was not applied to this assay.", assay))
        }
        count <- as.integer(itsd$counts_per_assay[[assay]] %||% 0L)
        rows <- itsd$rows_used[[assay]]
        words <- if (length(rows$identifier)) omicsItsdRowWords(rows, itsd$id_column)
        if (count == 1L) {
            return(sprintf(paste("%s: every sample was scaled to a single internal standard%s, which was then removed from",
                "the data."), assay, if (length(words)) paste0(", ", words[[1L]]) else ""))
        }
        sprintf("%s: %d internal standards used, then removed from the data%s.", assay, count,
            if (length(words)) paste0(": ", paste(words, collapse = "; ")) else "")
    }, character(1))
    if (identical(norm_method, "none") && any(!applied)) {
        lines <- c(lines, sprintf(paste("%s had no internal standard, so with None its samples are not made comparable.",
            "Choose Cyclic Loess or Quantile, or tick its standards in 'ITSD Selection', then run again."), assays[!applied]))
    }
    unname(lines)
}

#' What the ITSD step reports after it ran (KIT-242, VAL-242 OD-2 (b), OD-3 (d)), in process and on the worker: one log
#' line with the count of standards used per assay (0 shown), and, for an assay not normalised to standards or a sample
#' without standard signal, a log line each and one notification of type "warning". A result made before KIT-242 holds
#' no per-assay outcome and reports nothing. The texts are drafts (VAL-41).
#' @param value The ITSD operation's result value.
#' @param addLog The tab's log.
#' @param warn `function(text)`, the notification.
#' @noRd
omicsItsdReportResult <- function(value, addLog, warn) {
    itsd <- value$itsd
    if (is.null(itsd$applied_per_assay)) return(invisible(FALSE))
    assays <- names(itsd$applied_per_assay)
    counts <- vapply(assays, function(assay) as.integer(itsd$counts_per_assay[[assay]] %||% 0L), integer(1))
    addLog(paste("Internal standards used per assay:", paste(sprintf("%s %d", assays, counts), collapse = "; ")))
    # KIT-260 (VAL-241 OD-2 (b)): per assay that used standards, the rows used, annotation and identifier, with their count.
    for (assay in names(itsd$rows_used)) {
        words <- omicsItsdRowWords(itsd$rows_used[[assay]], itsd$id_column)
        addLog(sprintf(omicGuiItsdTexts()[["used_log"]], assay, length(words), paste(words, collapse = "; ")))
    }
    reason_text <- function(reason) switch(reason,
        no_standard_matched = sprintf("no internal standard matched the pattern '%s' in column '%s'", itsd$pattern %||% "",
            paste(itsd$columns %||% character(), collapse = "', '")),
        no_pattern_column = "the import named no annotation column in which to look for internal standards",
        no_standard_selected = "no internal standard was selected for it in the ITSD selection table",
        no_import_pattern = "the import gave no pattern to recognise internal standards by",
        reason)
    notes <- c(
        vapply(names(itsd$not_applied_reason_per_assay), function(assay) sprintf(paste("Internal-standard normalisation was not",
            "applied to assay %s: %s."), assay, reason_text(itsd$not_applied_reason_per_assay[[assay]])), character(1)),
        vapply(names(itsd$samples_without_standard_per_assay), function(assay) sprintf(paste("Assay %s: samples %s have no",
            "internal-standard signal; their values in %s are set missing, in this assay only."), assay,
            paste(itsd$samples_without_standard_per_assay[[assay]], collapse = ", "), assay), character(1)))
    for (note in notes) addLog(paste("Warning:", note))
    if (length(notes)) warn(paste(notes, collapse = " "))
    invisible(TRUE)
}

#' What between-sample normalisation reports after it ran (KIT-242, VAL-242 OD-1 (c)): a log line per assay that was
#' normalised without a sample with no value there, a line for samples removed from the design (no value in any assay),
#' and one notification of type "warning". A result made under the earlier rule reports nothing. Drafts (VAL-41).
#' @param value The between-sample operation's result value.
#' @param addLog The tab's log.
#' @param warn `function(text)`, the notification.
#' @noRd
omicsBetweenSampleReportResult <- function(value, addLog, warn) {
    per <- value$per_assay
    if (is.null(per)) return(invisible(FALSE))
    notes <- vapply(names(per$samples_excluded), function(assay) sprintf(paste("Assay %s was normalised without samples %s,",
        "which have no value in %s; they are left empty in %s only."), assay, paste(per$samples_excluded[[assay]], collapse = ", "),
        assay, assay), character(1))
    if (length(per$samples_removed)) notes <- c(notes, sprintf("Samples %s have no value in any assay and were removed from the design.",
        paste(per$samples_removed, collapse = ", ")))
    for (note in notes) addLog(paste("Warning:", note))
    if (length(notes)) warn(paste(notes, collapse = " "))
    invisible(TRUE)
}

#' The normalisation tab's pipeline on the worker (`runWorkflowOmicsInProcessNormalisation` runs it in process): the QC figures, ITSD, log2, between-sample normalisation, the figures, RUV-III and its figures, the
#' composite, one managed action each under one progress display. `normData` holds each step's state reference as in process.
#' @param binding The omic's binding.
#' @param runner The omic's runner.
#' @param manager The session owner.
#' @param settings `apply_itsd`, `itsd_aggregation`, `itsd_feature_ids`, `log_offset`, `norm_method`, `ruv_mode`,
#'   `ruv_parameters` (the nine by their declared names), `grouping_variable`, `shape_variable`, `assay_names`, `qc_dir`.
#' @param normData The tab's reactive values.
#' @param config The states' configuration.
#' @param addLog The tab's log.
#' @param finish Function run after the last action: the composite figure and the tab's completion.
#' @param failed `function(error)`, the tab's handling of a failure.
#' @noRd
runWorkflowOmicsManagedNormalisation <- function(binding, runner, manager, settings, normData, config, addLog, finish, failed,
    on_stopped = NULL, on_delivered = NULL) {
    prefix <- binding$prefix
    # KIT-305: set where the RUV result is delivered; a failure after it is not a RUV failure.
    ruv_delivered <- FALSE
    ruv_applied <- NULL
    normData$ruv_run_stopped <- FALSE
    progress <- runner$progress("Running normalisation pipeline...")
    total <- 6
    advance <- function(detail) progress$inc(1 / total, detail = detail)
    figures <- function(stage, done, before = NULL) omicsManagedProduct(paste0(prefix, "_qc_figures"),
        list(stage = stage, grouping_variable = settings$grouping_variable, shape_variable = settings$shape_variable),
        function(result) addLog(done), before)
    ruv <- !identical(settings$ruv_mode, "skip")
    # KIT-312: a Skip run is refused before any step when the quality filters kept a supplied list's controls.
    refusal <- if (!ruv) tryCatch(omicsAssertNoProtectedListWithoutRuv(readWorkflowOmicsMetadata(binding, manager)$slots$args, settings),
        error = function(error) error)
    if (inherits(refusal, "error")) {
        progress$close()
        failed(refusal)
        return(invisible(FALSE))
    }
    actions <- list(figures("post_filter", "Pre-normalisation QC plots generated", function() {
        advance("Capturing pre-normalisation state...")
        addLog("Post-filtering state captured")
    }))
    if (isTRUE(settings$apply_itsd)) {
        actions <- c(actions, list(omicsManagedCommit(omicsItsdNormalisationStep(binding, settings$itsd_aggregation, settings$itsd_feature_ids), config,
            function(result) {
                normData$post_itsd_obj <- result$stateReference
                normData$itsd_outcome <- list(itsd = result$value$itsd, method = settings$norm_method)
                addLog("ITSD normalisation complete")
                # KIT-242: standards used per assay, and any assay or sample not normalised to standards; KIT-260: the rows
                # used, named per assay in the log, and their counts in one notification.
                omicsItsdReportResult(result$value, addLog, function(text) shiny::showNotification(text, type = "warning"))
                notice <- omicsItsdRowsNotice(result$value)
                if (!is.null(notice)) shiny::showNotification(notice, type = "message")
            }, function() {
                advance("Applying ITSD normalisation...")
                addLog(paste("Applying ITSD normalisation (aggregation:", settings$itsd_aggregation, ")"))
            })))
    }
    actions <- c(actions, list(
        omicsManagedCommit(omicsLog2Step(binding, settings$log_offset), config, function(result) {
            normData$post_log2_obj <- result$stateReference
            addLog("Log2 transformation complete")
            # KIT-172: the counts of the log step, and the `scale` warning (the managed function has no `notify`).
            omicsLog2ReportResult(result$value, settings$norm_method, addLog,
                function(text) shiny::showNotification(text, type = "warning"))
        }, function() {
            if (!isTRUE(settings$apply_itsd)) {
                advance("Applying ITSD normalisation...")
                addLog("ITSD normalisation skipped")
            }
            advance("Applying log2 transformation...")
            addLog(omicsLog2StartText(settings$log_offset))
        }),
        omicsManagedCommit(omicsBetweenSampleNormalisationStep(binding, settings$norm_method), config, function(result) {
            normData$post_norm_obj <- result$stateReference
            addLog("Between-sample normalisation complete")
            # KIT-242: an assay normalised without a sample with no value there, and samples removed from the design.
            omicsBetweenSampleReportResult(result$value, addLog, function(text) shiny::showNotification(text, type = "warning"))
            normData$normalization_complete <- TRUE
        }, function() {
            advance("Applying between-sample normalisation...")
            if (!identical(settings$norm_method, "none")) addLog(paste("Applying between-sample normalisation (method:", settings$norm_method, ")"))
        }),
        figures("post_norm", "Post-normalisation QC plots generated")))
    if (ruv) {
        actions <- c(actions, list(omicsManagedCommit(omicsRuvStep(binding, settings$ruv_parameters), config, function(result) {
            # KIT-305: the RUV result is delivered; a failure from here on is not a RUV stop, and an earlier stop's marker is stale.
            ruv_delivered <<- TRUE
            ruv_applied <<- result$value$ruv_applied
            if (is.function(on_delivered)) on_delivered()
            # KIT-129 fourth pass item 3: what a new design's run did, for the RUV design section (nothing with the gate off).
            omicNormSetRuvDesignResult(normData, omicsRuvDesignResult(result$value))
            # A new design's product has no sweep (KIT-129 integration item 1).
            if (!is.null(result$value$optimisation))
                normData$ruv_optimization_results <- omicsRuvAnnotateResults(
                    hydrateSavedWorkflowEntity(manager$.context$store, result$value$optimisation)$value, result$value)
            # KIT-190 I01: the cap's notice and the Manual warning reach the tab.
            omicsRuvReportNotices(result$value, addLog, function(text) shiny::showNotification(text, type = "warning"))
            addLog(paste("RUV finished. Unwanted factors removed per assay:",
                paste(names(result$value$best_k), "=", unlist(result$value$best_k), collapse = ", ")))
            normData$ruv_corrected_obj <- result$stateReference
            normData$ruv_complete <- TRUE
            addLog(omicsRuvAppliedText(result$value))
        }, function() {
            advance("Running RUV-III batch correction...")
            addLog(paste("Running RUV-III (mode:", settings$ruv_mode, ")"))
        }), figures("ruv_corrected", "RUV QC plots generated", function() advance("Generating RUV QC plots..."))))
    }
    warn_composite <- function(message) {
        addLog(paste("Warning: Could not generate composite QC figure:", message))
        logger::log_warn(paste("Composite QC generation failed:", message))
    }
    runner$run(actions, done = function() {
        if (!ruv) {
            addLog("RUV-III skipped")
            normData$ruv_corrected_obj <- normData$post_norm_obj
            normData$ruv_complete <- TRUE
        }
        close_and_finish <- function() {
            progress$close()
            finish()
        }
        if (is.null(settings$assay_names)) return(close_and_finish())
        addLog("Generating composite QC figure...")
        # The states are committed; the figure's failure warns, as it does in process.
        runner$run(list(omicsManagedProduct(paste0(prefix, "_composite_figure"), list(assay_names = settings$assay_names,
            ruv_mode = omicsRuvShownMode(settings$ruv_mode, ruv_applied)),
            function(result) {
                if (isTRUE(result$display$saved)) addLog(sprintf("Composite QC figure saved to: %s", file.path(settings$qc_dir, "composite_QC_figure")))
                else if (!is.null(result$display$message)) warn_composite(result$display$message)
            })), done = close_and_finish, failed = function(error) {
                warn_composite(conditionMessage(error))
                close_and_finish()
            })
    }, failed = function(error) {
        progress$close()
        failed(error)
        omicsRuvRunStopped(normData, settings, addLog, error, ruv_delivered,
            function(text) shiny::showNotification(text, type = "error", duration = NULL), on_stopped)
    })
    invisible(TRUE)
}

#' KIT-305 (VAL-494; DRAFT wording, VAL-41): the sentence shown when a run that asked for RUV stopped. The advice on the
#' controls is given only when the failure is the correction's own.
#' @param ruv_cause Whether the failure is the RUV correction's.
#' @noRd
omicsRuvStoppedText <- function(ruv_cause = TRUE) {
    if (!isTRUE(ruv_cause)) {
        return(paste("The normalisation is not finished: a step of the run failed (the error is shown above), so the next steps",
            "stay unavailable. Run the normalisation again."))
    }
    paste("The normalisation is not finished: the correction for unwanted variation (RUV) could not be applied, so the data have",
        "not been corrected. Choose fewer unwanted factors, a larger set of control features, or another RUV option (Skip RUV runs",
        "the normalisation without correction), then run the normalisation again. The next steps stay unavailable until it has run.")
}

#' KIT-305 (VAL-494): a run that asked for RUV and failed before its RUV result was delivered is not a completed
#' normalisation. The tab's completion flags, set by the run before its RUV step, are cleared, the tab's normalisation
#' status goes back to pending (`on_stopped`), and the sentence is logged and shown. A run that did not ask for RUV (mode
#' `skip`, or the design `none`), or whose RUV result was delivered, keeps its flags.
#' @param error The failure.
#' @param delivered Whether the run delivered its RUV result.
#' @param notify `function(text)`.
#' @param on_stopped NULL or `function()`.
#' @return TRUE when the run was stopped here, else FALSE (invisibly).
#' @noRd
omicsRuvRunStopped <- function(normData, settings, addLog, error, delivered, notify, on_stopped = NULL) {
    if (isTRUE(delivered) || isTRUE(settings$ruv_mode %in% c("skip", "none"))) return(invisible(FALSE))
    normData$normalization_complete <- FALSE
    normData$ruv_complete <- FALSE
    normData$ruv_run_stopped <- TRUE
    ruv_cause <- inherits(error, c("omics_ruv_insufficient_controls", "omics_ruv_failed")) ||
        grepl("RUV-III", conditionMessage(error), fixed = TRUE)
    # KIT-313 (DRAFT wording, VAL-41): a step that stopped because the estimated factors follow the groups says so, with the
    # value and the bound of the error.
    # The page gives the RUV sentence only where the RUV step itself failed.
    normData$ruv_run_cause <- ruv_cause || inherits(error, "ruv_factors_follow_groups")
    text <- if (inherits(error, "ruv_factors_follow_groups")) {
        paste0("The normalisation is not finished: ", conditionMessage(error), ". Choose another RUV option (Skip RUV runs the ",
            "normalisation without correction), then run the normalisation again. The next steps stay unavailable until it has run.")
    } else omicsRuvStoppedText(ruv_cause)
    addLog(text)
    notify(text)
    if (is.function(on_stopped)) on_stopped()
    invisible(TRUE)
}

#' KIT-312 (VAL-553): a run that skips RUV hands the normalised state to the DA as it is, so controls the quality filters
#' kept for a supplied list would be tested. The legacy route's rule applies: a protected list with no RUV step is refused
#' (`assertRuvProtectedListMatches`, the class and hint of the RUV step's refusal). A run without a list passes.
#' @param args The head state's `args`. @param settings The run's settings (`ruv_mode`).
#' @noRd
omicsAssertNoProtectedListWithoutRuv <- function(args, settings) {
    if (identical(settings$ruv_mode, "skip")) assertRuvProtectedListMatches(args[[QC_PROTECTED_ARGS_KEY]], NULL)
    invisible(NULL)
}

#' The normalisation tab's pipeline in process (KIT-105 W2), the twin of `runWorkflowOmicsManagedNormalisation`, from
#' `handleLipidNormRunNormalization` and metab's `runMetabNormNormalizationPipelineShell`, which ran the same sequence: the
#' QC figures of the state read for this action, ITSD, log2 and between-sample normalisation through the
#' `runWorkflowOmicsReference*` wrappers, the figures of the committed state, RUV-III and its figures, then the composite.
#' `normData` holds each step's state reference (KIT-075). The tab logs the start and holds the progress display; this
#' core calls no Shiny UI function (D9).
#' @param binding The omic's binding.
#' @param manager The session owner.
#' @param settings The managed twin's settings, with `experiment_paths` (the QC figures' paths). `itsd_feature_ids` is not
#'   read: the manual ITSD selection is resolved here from `normData$itsd_selections` and the shown tables' feature ids
#'   (`normData$itsd_candidate_ids`), as the managed twin's caller resolves it (P-19; it was rebuilt from the head, D8).
#' @param normData The tab's reactive values.
#' @param config The states' configuration.
#' @param addLog The tab's log.
#' @param advance `function(detail)`, one step of the progress display.
#' @param notify `function(message, type)`, the tab's notification of a failure.
#' @param finish Function run after the composite: the tab's completion.
#' @param itsd_table `function(assay_data, id_col, annotation_cols)`, the ITSD selection table (`norm$itsd_table`). No
#'   longer read (P-19); kept for the callers' signature.
#' @return TRUE, or FALSE after a failure (logged and notified), invisibly.
#' @noRd
runWorkflowOmicsInProcessNormalisation <- function(binding, manager, settings, normData, config, addLog, advance, notify, finish,
    itsd_table, on_stopped = NULL, on_delivered = NULL) {
    # KIT-305: set once the RUV result is delivered; a failure after it is not a RUV failure.
    ruv_delivered <- FALSE
    ruv_applied <- NULL
    normData$ruv_run_stopped <- FALSE
    figures <- function(object, stage, done) {
        binding$qc_plots(theObject = object, experiment_paths = settings$experiment_paths, stage = stage,
            grouping_variable = settings$grouping_variable, shape_variable = settings$shape_variable)
        addLog(done)
    }
    tryCatch({
        current <- readWorkflowOmicsState(binding, manager)
        shiny::req(current)
        # KIT-312: the same refusal as the managed route, before any step runs.
        omicsAssertNoProtectedListWithoutRuv(current@args, settings)
        advance("Capturing pre-normalisation state...")
        normData$post_filter_obj <- getWorkflowStateReference(manager)
        addLog("Post-filtering state captured")
        figures(current, "post_filter", "Pre-normalisation QC plots generated")
        advance("Applying ITSD normalisation...")
        if (isTRUE(settings$apply_itsd)) {
            addLog(paste("Applying ITSD normalisation (aggregation:", settings$itsd_aggregation, ")"))
            # P-19: the ticked rows index the table the tab showed, so they are resolved from its feature ids, as the
            # managed twin resolves them; the head may have moved since (a second Run, a QC refilter).
            feature_ids <- omicsManualItsdFeatureIds(normData$itsd_selections, normData$itsd_candidate_ids, addLog)
            current <- NULL
            itsd_run <- runWorkflowOmicsReferenceItsdNormalisation(binding, manager, settings$itsd_aggregation, feature_ids, config)
            normData$post_itsd_obj <- itsd_run$reference
            normData$itsd_outcome <- list(itsd = itsd_run$value$itsd, method = settings$norm_method)
            addLog("ITSD normalisation complete")
            # KIT-242: standards used per assay, and any assay or sample not normalised to standards; KIT-260: the rows used,
            # named per assay in the log, and their counts in one notification.
            omicsItsdReportResult(itsd_run$value, addLog, function(text) notify(text, type = "warning"))
            notice <- omicsItsdRowsNotice(itsd_run$value)
            if (!is.null(notice)) notify(notice, type = "message")
            itsd_run <- NULL
        } else {
            addLog("ITSD normalisation skipped")
        }
        current <- NULL
        advance("Applying log2 transformation...")
        addLog(omicsLog2StartText(settings$log_offset))
        logged <- runWorkflowOmicsReferenceLog2(binding, manager, settings$log_offset, config)
        normData$post_log2_obj <- logged$reference
        addLog("Log2 transformation complete")
        # KIT-172: the counts of the log step, and the `scale` warning through the tab's notification.
        omicsLog2ReportResult(logged$value, settings$norm_method, addLog, function(text) notify(text, type = "warning"))
        logged <- NULL
        advance("Applying between-sample normalisation...")
        if (settings$norm_method != "none") addLog(paste("Applying between-sample normalisation (method:", settings$norm_method, ")"))
        between_run <- runWorkflowOmicsReferenceBetweenSampleNormalisation(binding, manager, settings$norm_method, config)
        normData$post_norm_obj <- between_run$reference
        addLog("Between-sample normalisation complete")
        # KIT-242: an assay normalised without a sample with no value there, and samples removed from the design.
        omicsBetweenSampleReportResult(between_run$value, addLog, function(text) notify(text, type = "warning"))
        between_run <- NULL
        normData$normalization_complete <- TRUE
        figures(readWorkflowOmicsState(binding, manager, normData$post_norm_obj), "post_norm", "Post-normalisation QC plots generated")
        if (!identical(settings$ruv_mode, "skip")) {
            # KIT-445 item 1: the progress line is announced only when RUV runs (a Skip run printed it as if it did).
            advance("Running RUV-III batch correction...")
            addLog(paste("Running RUV-III (mode:", settings$ruv_mode, ")"))
            ruv <- runWorkflowOmicsReferenceRuv(binding, manager, settings$ruv_parameters, config)
            ruv_applied <- ruv$value$ruv_applied
            # KIT-305: the RUV result is delivered; a failure from here on is not a RUV stop, and an earlier stop's marker is stale.
            ruv_delivered <- TRUE
            if (is.function(on_delivered)) on_delivered()
            omicNormSetRuvDesignResult(normData, omicsRuvDesignResult(ruv$value))
            normData$ruv_optimization_results <- omicsRuvAnnotateResults(ruv$optimisation, ruv$value)
            # KIT-190 I01: the cap's notice and the Manual warning reach the tab through its notification.
            omicsRuvReportNotices(ruv$value, addLog, function(text) notify(text, type = "warning"))
            addLog(paste("RUV finished. Unwanted factors removed per assay:",
                paste(names(ruv$value$best_k), "=", unlist(ruv$value$best_k), collapse = ", ")))
            normData$ruv_corrected_obj <- ruv$reference
            normData$ruv_complete <- TRUE
            addLog(omicsRuvAppliedText(ruv$value))
            advance("Generating RUV QC plots...")
            figures(readWorkflowOmicsState(binding, manager, normData$ruv_corrected_obj), "ruv_corrected", "RUV QC plots generated")
        } else {
            addLog("RUV-III skipped")
            normData$ruv_corrected_obj <- normData$post_norm_obj
            normData$ruv_complete <- TRUE
        }
        writeWorkflowOmicsNormComposite(settings$qc_dir, settings$assay_names, omicsRuvShownMode(settings$ruv_mode, ruv_applied),
            binding$omic_type, addLog = addLog)
        finish()
        invisible(TRUE)
    }, error = function(e) {
        message <- conditionMessage(e)
        addLog(paste("ERROR:", message))
        logger::log_error(paste("Normalization pipeline error:", message))
        notify(paste("Error:", message), type = "error")
        normData$run_reason <- cli::ansi_strip(message)
        omicsRuvRunStopped(normData, settings, addLog, e, ruv_delivered,
            function(text) notify(text, type = "error", duration = NULL), on_stopped)
        invisible(FALSE)
    })
}

#' The final-QC PCA (KIT-105 W2; lipid's `buildLipidNormFinalQcPcaPlot`, D7): one assay's plot, or the assays' plots in a
#' column. A failure is raised for the tab or the worker to present; metab's binding wraps it in metab's placeholder.
#' @param object The state to draw.
#' @param color,shape The grouping and shape variables.
#' @return A ggplot or a patchwork.
#' @noRd
omicsNormFinalQcPcaPlot <- function(object, color, shape) {
    pca_plots <- plotPca(object, grouping_variable = color, shape_variable = shape, title = "Final QC - PCA")
    if (is.list(pca_plots) && length(pca_plots) > 1) return(patchwork::wrap_plots(pca_plots, ncol = 1))
    if (is.list(pca_plots) && length(pca_plots) == 1) return(pca_plots[[1]])
    if (inherits(pca_plots, "ggplot")) return(pca_plots)
    ggplot2::ggplot() + ggplot2::theme_void()
}

#' The correlation filter on the worker: the pairs, then the selection on them (`runWorkflowOmicsReferenceCorrelation`).
#' @param deliver `function(correlations, reference)`, the tab's completion.
#' @param failed `function(error)`, the tab's handling of a failure.
#' @param start `function()` run when the actions start (KIT-254: the check and the return to the run's result), or
#'   NULL. Not run while a failed publication waits for its retry, when the runner resolves the actions only to compare
#'   them (R1-03); a press that waits is resolved again when it starts.
#' @noRd
runWorkflowOmicsManagedCorrelation <- function(binding, runner, group, threshold, config, deliver, failed, start = NULL) {
    pairs_action <- list(omicsManagedProduct(paste0(binding$prefix, "_pearson_pairs"), list(correlation_group = group), function(result) {
        runner$correlation_pairs <- result
    }))
    actions <- if (is.function(start)) function() {
        if (!(is.function(runner$retrying) && isTRUE(runner$retrying()))) start()
        pairs_action
    } else pairs_action
    runner$run(actions, done = function() {
        pairs <- runner$correlation_pairs
        runner$correlation_pairs <- NULL
        runner$run(list(omicsManagedCommit(omicsPearsonSelectionStep(binding, pairs$reference$entity_id, threshold), config,
            function(result) deliver(pairs$value, result$stateReference))), failed = failed)
    }, failed = failed)
    invisible(TRUE)
}

#' The correlation filter in process (KIT-105 W4), the twin of `runWorkflowOmicsManagedCorrelation`, from the lipid tab's
#' in-process branch (`handleLipidNormApplyCorrelationFilter`, mod_lipid_norm_workflow_helpers.R:746-748 at f8d4c5fc): the
#' pairs and the selection committed on the head (`runWorkflowOmicsReferenceCorrelation`). A failure is raised for the tab.
#' @param deliver `function(correlations, reference)`, the tab's completion.
#' @noRd
runWorkflowOmicsInProcessCorrelation <- function(binding, manager, group, threshold, config, deliver) {
    correlation <- runWorkflowOmicsReferenceCorrelation(binding, manager, group, threshold, config)
    deliver(correlation$correlations, correlation$reference)
    invisible(TRUE)
}

#' The DA on the worker: one action per contrast on the shared fits, the manifest accepted on the head, then the tables and
#' figures in one action (`runWorkflowOmicsReferenceDaAnalysis`, and the tab's export, in process).
#' @param manager The session owner.
#' @param source The state the DA runs on.
#' @param settings `formula_string`, `da_q_val_thresh`, `treat_lfc_cutoff`.
#' @param contrasts The contrasts table.
#' @param deliver `function(results, export)`: the kernel's list and the export's outcome (`list(success, message)`).
#' @param failed `function(error)` for a failure before the results exist.
#' @param invalidate `function()` clearing the tab's results: called when the new manifest is on the head but its rows could
#'   not be read, so that the tab shows no results rather than the previous run's beside this run's volcano.
#' @param experiment_paths The project's paths: KIT-243 (S4) removes the earlier files under this DA's names before its
#'   publication is requested (NULL: none removed).
#' @noRd
runWorkflowOmicsManagedDa <- function(binding, runner, manager, source, settings, contrasts, deliver, failed, invalidate = NULL,
    experiment_paths = NULL) {
    # A worker's input is the head; a tab left on an earlier state reloads it (in process the DA could run on either).
    if (!identical(source, getWorkflowStateReference(manager))) {
        stop("the session has moved on from the state this tab loaded; load the session again", call. = FALSE)
    }
    if (is.function(binding$da_test_refusal)) binding$da_test_refusal(manager, source, settings, contrasts)
    values <- list()
    actions <- lapply(omicsDaContrastSteps(binding, settings, contrasts), function(step) {
        omicsManagedProduct(step$operation, step$parameters, function(result) values[[step$contrast]] <<- result$value)
    })
    runner$run(actions, done = function() {
        # KIT-082: the worker reads the contrasts' tables, and the tab holds their rows without the per-sample columns.
        accepted <- withWorkflowStateScope(manager, function() acceptWorkflowOmicsDaManifest(binding, manager, source, settings, contrasts, values, read_results = FALSE))
        # KIT-243 (S4): a removal that fails takes the no-results branch; its marker then refuses Copy and the Report.
        removal <- tryCatch(removeWorkflowDaOwnFigures(manager, experiment_paths, binding$omic_type), error = function(error) error)
        if (inherits(removal, "error")) {
            if (is.function(invalidate)) invalidate()
            return(failed(removal))
        }
        tab <- NULL
        export <- NULL
        finish <- function(outcome) {
            results <- resolveWorkflowStateValue(manager$.context, tab)
            columns <- results$download_columns
            results$write_download <- function(file) writeWorkflowOmicsDaDownload(binding, manager, accepted$manifest, columns, file)
            deliver(results, outcome)
        }
        runner$run(list(omicsManagedProduct(paste0(binding$prefix, "_da_tab_results"), list(), function(result) tab <<- result$display$tab),
            omicsManagedProduct(paste0(binding$prefix, "_da_publication"), list(), function(result) export <<- result$display)),
            done = function() finish(export),
            # The science is accepted; with the tab's rows the tab warns about the files, as it does in process.
            failed = function(error) {
                if (!is.null(tab)) return(finish(list(success = FALSE, message = conditionMessage(error), detail = error$detail)))
                if (is.function(invalidate)) invalidate()
                noteWorkflowDaUnsaved(experiment_paths, binding$omic_type, message = error$detail %||% conditionMessage(error))
                failed(error)
            })
    }, failed = failed)
    invisible(TRUE)
}

#' The tab's report of a worker's DA export, in the words of the in-process write (`list(status, success, message)`).
#' @noRd
reportWorkflowOmicsDaExport <- function(export, notify = shiny::showNotification, logInfo = logger::log_info, logWarn = logger::log_warn,
    heatmaps = TRUE, heatmaps_missing = FALSE, analysis = "Differential abundance") {
    if (isTRUE(export$success)) {
        logInfo("   All DA results written to disk successfully")
        # M03: lipidomics and metabolomics write their heatmaps with the results; transcriptomics does not (draft wording).
        # RNA's pages call the analysis differential expression, so its notice does too (`analysis`; VAL-1254).
        notify(paste(analysis, if (isTRUE(heatmaps)) "results saved to disk (tables, volcano plots, heatmaps)" else
            "results saved to disk (tables and volcano plots)"), type = "message", duration = 5)
        if (isTRUE(heatmaps_missing)) notify("No heatmap was saved: nothing passes the threshold, or it could not be drawn. The log gives the reason.", id = "da_heatmap_missing", type = "warning", duration = NULL)
        return(list(status = "completed", success = TRUE))
    }
    message <- export$message %||% "the export reported no success"
    logWarn(paste("   Could not write DA results to disk:", message))
    notify(paste("Warning: Could not save results to disk:", message), type = "warning", duration = 8)
    c(list(status = "error", success = FALSE, message = message), if (!is.null(export$detail)) list(detail = export$detail))
}
