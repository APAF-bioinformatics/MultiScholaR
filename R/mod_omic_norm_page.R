# The Normalisation page of every omic on the shared page parts (utils_page_frame.R): the action bar, the result card,
# what each button's grey state says, what the shell's next line reads and, before Apply, what the correlation filter
# would remove. One owner per button: nothing else disables or enables these buttons. ALL WORDING IS A PROPOSAL.

# ------------------------------------------------------------------------------------------------
# The page parts.
# ------------------------------------------------------------------------------------------------

#' The words of the page's run button, as they were in the settings column.
#' @noRd
omicNormRunLabel <- function(norm) norm$panels$actions$run_label %||% "Run Normalisation Pipeline"

#' The action bar: Compute RUV-III Covariates (proteomics), Apply and Skip, Run and the session export, with the ids and
#' test ids they had before. The server shows the buttons of the step and moves the filled style.
#' @noRd
omicNormActionBar <- function(ns, norm) {
    testId <- function(tag, key) if (key %in% names(norm$testids)) testid(tag, norm$testids[[key]]) else tag
    button <- function(id, label, ...) shiny::actionButton(ns(id), label, class = "btn-default", ...)
    filter <- "correlation_filter" %in% norm$plot_tabs
    buttons <- Filter(Negate(is.null), list(
        if (!is.null(norm$server)) button("apply_ruv_covariates", "Compute RUV-III Covariates", icon = shiny::icon("play")),
        if (filter) button("apply_correlation_filter", "Apply Correlation Filter", icon = shiny::icon("play")),
        if (filter) button("skip_correlation_filter", "Skip the correlation filter (keep all samples)",
            icon = shiny::icon("forward"), style = "white-space: normal;"),
        if ("actions" %in% names(norm$panels)) testId(button("run_normalization", omicNormRunLabel(norm),
            icon = shiny::icon("play")), "run"),
        if ("export" %in% names(norm$panels)) testId(button(norm$panels$export$button,
            norm$panels$export$label %||% "Export Normalised Data", icon = shiny::icon("download")), "export")))
    if (!length(buttons)) return(NULL)
    omicActionBarUi(ns, others = buttons, slots = TRUE)
}

#' The result card above the figures: what was done, the samples the correlation filter removed, where the session file
#' is and the next step in words.
#' @noRd
omicNormResultCard <- function(ns, norm) {
    shiny::div(id = ns("result_card"), class = "omic-card", `data-testid` = "omic-result-card",
        shiny::uiOutput(ns("norm_card")),
        shiny::uiOutput(ns("correlation_removed_samples")),
        shiny::uiOutput(ns("session_saved")),
        if (is.null(norm$server)) shiny::uiOutput(ns("norm_next_step")) else shiny::uiOutput(ns("next_step")))
}

#' The correlation filter's threshold and its explanation, shown once there is a table to filter.
#' @noRd
omicNormFilterSettings <- function(ns, norm) {
    if (!"correlation_filter" %in% norm$plot_tabs) return(NULL)
    slot <- norm$correlation_slot
    shiny::div(id = ns("filter_step"), style = "display: none;",
        shiny::h4("Correlation filter"),
        # G3-10: proteomics (`slot`) words the two help texts for its route on the server.
        if (is.null(slot)) shiny::helpText(omicNormCorrelationHelp(NULL)$filter,
            "With several assays, a sample below it in one assay loses its values in that assay only.")
            else shiny::uiOutput(ns("correlation_help")),
        omicSliderWithNumber(shiny::sliderInput(ns("min_pearson_correlation_threshold"), "Min. Pearson Correlation Threshold:",
            min = 0.0, max = 1.0, value = omicNormCorrelationThresholdDefault(), step = 0.05, width = "100%")),
        if (is.null(slot)) shiny::helpText("Skip keeps every sample. Then open the differential analysis tab.")
            else shiny::uiOutput(ns("correlation_skip_help")),
        shiny::hr())
}

#' Where the session file is, kept on the page after the notification has gone.
#' @noRd
omicNormSessionSavedText <- function(path, omic) {
    sprintf(paste("Session saved: %s. To continue later, open this project and press 'Load Filtered Session' on the",
        "Differential %s tab."), path, if (identical(omic, "transcriptomics")) "expression" else "abundance")
}

# ------------------------------------------------------------------------------------------------
# What the correlation filter would remove, before Apply.
# ------------------------------------------------------------------------------------------------

#' Each sample's best correlation with another sample of its group, which is what the filter judges: a sample stays when
#' one of its pairs reaches the threshold. A sample in no pair is kept by the filter and is left out here; one whose pairs
#' have no computable correlation gets -Inf (no threshold keeps it).
#' @param pairs `pearsonCorForSamplePairs()`'s table.
#' @param sample_column The sample id column; the pairs' columns are `<name>.x` and `<name>.y`.
#' @param skip Samples whose pairs the filter does not count.
#' @return A named numeric vector.
#' @noRd
omicsBestCorrelation <- function(pairs, sample_column, skip = character()) {
    columns <- paste0(sample_column, c(".x", ".y"))
    if (is.null(pairs) || !all(c(columns, "pearson_correlation") %in% names(pairs))) return(numeric())
    x <- as.character(pairs[[columns[[1L]]]])
    y <- as.character(pairs[[columns[[2L]]]])
    counted <- !(x %in% skip | y %in% skip)
    x <- x[counted]
    y <- y[counted]
    r <- pairs$pearson_correlation[counted]
    samples <- unique(c(x, y))
    vapply(stats::setNames(samples, samples), function(sample) {
        values <- r[(x == sample | y == sample) & is.finite(r)]
        if (length(values)) max(values) else -Inf
    }, numeric(1))
}

#' The best correlations of a saved table, from the filter's own pairs: the same kernel, grouping and table as Apply.
#' Nothing is saved and nothing is recorded.
#' @param source The saved table the filter would read.
#' @param group The grouping variable of the filter.
#' @return `list(assays = list(<assay name or ""> = named numeric))`.
#' @noRd
omicsFilterPreview <- function(manager, omic, source, group) {
    if (identical(omic, "proteomics")) {
        operation <- diaPearsonPairsOperation()
        object <- readDIAExecutionComponents(manager, source, fields = operation$fields)
        pairs <- operation$kernel(object, diaPearsonPairsParameters(group), NULL)
        return(list(assays = list(omicsBestCorrelation(pairs, object@sample_id))))
    }
    binding <- omicsDeclarationBindings()[[omic]]
    object <- readWorkflowOmicsState(binding, manager, source)
    pairs <- omicsPearsonPairsOperation(binding)$kernel(object, list(correlation_group = group), NULL)
    assays <- methods::slot(object, binding$data_slot)
    # The assays are matched to the tables as `omicsCorrelationFilterWithinAssay()` matches them.
    by_name <- !is.null(names(pairs)) && all(nzchar(names(pairs))) && !is.null(names(assays))
    samples <- as.character(object@design_matrix[[object@sample_id]])
    list(assays = stats::setNames(lapply(seq_along(assays), function(i) {
        table <- if (by_name) pairs[[names(assays)[[i]]]] else if (i <= length(pairs)) pairs[[i]]
        here <- intersect(samples, colnames(assays[[i]]))
        empty <- here[!vapply(here, function(s) any(is.finite(assays[[i]][[s]])), logical(1))]
        omicsBestCorrelation(table, object@sample_id, skip = empty)
    }), names(assays) %||% rep("", length(assays))))
}

#' What a threshold would do, from `omicsFilterPreview()`'s value.
#' @return `list(removed, partly, samples, all, highest, lowest, lowest_sample, lowest_assay)`, or NULL with no pair.
#' @noRd
omicsFilterEffect <- function(preview, threshold) {
    assays <- Filter(length, preview$assays)
    if (!length(assays) || length(threshold) != 1L || is.na(threshold)) return(NULL)
    samples <- unique(unlist(lapply(assays, names), use.names = FALSE))
    below <- lapply(assays, function(best) names(best)[best < threshold])
    kept <- unlist(Map(function(best, low) setdiff(names(best), low), assays, below), use.names = FALSE)
    removed <- setdiff(samples, kept)
    every <- unlist(unname(assays))
    lowest <- which.min(every)
    labels <- names(assays) %||% rep("", length(assays))
    partly <- unlist(Map(function(low, label) {
        here <- setdiff(low, removed)
        if (length(here)) sprintf("%s (%s)", here, label)
    }, below, labels), use.names = FALSE)
    list(removed = removed, partly = as.character(partly), samples = length(samples), all = !length(kept),
        highest = max(every), lowest = every[[lowest]], lowest_sample = unlist(lapply(assays, names), use.names = FALSE)[[lowest]],
        lowest_assay = if (length(assays) > 1L) rep(labels, lengths(assays))[[lowest]] else "")
}

#' The sentences beside Apply and Skip.
#' @noRd
omicsFilterEffectText <- function(effect, threshold) {
    if (is.null(effect)) return(NULL)
    if (effect$all) {
        keeps <- floor(effect$highest * 20) / 20
        return(sprintf("At %s every sample would be removed, so Apply would change nothing. %s", format(threshold),
            if (is.finite(keeps) && keeps >= 0) sprintf("A threshold of %s or lower keeps samples.", format(keeps))
            else "No threshold keeps a sample; use Skip."))
    }
    n <- length(effect$removed)
    paste(c(
        if (!n) sprintf("At %s no sample would be removed.", format(threshold)) else sprintf(
            "At %s: %s would be removed (%d of %d).", format(threshold), paste(effect$removed, collapse = ", "), n,
            effect$samples),
        if (length(effect$partly)) sprintf("Would lose its values in one table: %s.", paste(effect$partly, collapse = ", ")),
        if (is.finite(effect$lowest)) sprintf("Lowest in your data: %s (%s%s, its best correlation within its group).",
            format(floor(effect$lowest * 1000) / 1000), effect$lowest_sample,
            if (nzchar(effect$lowest_assay)) paste0(" in ", effect$lowest_assay) else "")
        else sprintf("No correlation could be computed for %s.", effect$lowest_sample)), collapse = " ")
}

#' The preview of the table the filter would read now, or NULL while it is not there. On a managed session the worker
#' computes it as a picture (it saves nothing and no press waits for it); a failure only leaves the sentence out.
#' @noRd
registerOmicNormFilterPreview <- function(input, session, workflowData, normData, omic) {
    held <- new.env(parent = emptyenv())
    source <- shiny::reactive({
        if (!isTRUE(normData$normalization_complete) || isTRUE(normData$correlation_filtering_complete)) return(NULL)
        workflowData$state_update_trigger
        manager <- workflowData$state_manager
        if (!inherits(manager, "DIAStateAdapter")) return(NULL)
        tryCatch(if (identical(omic, "proteomics")) {
            withDIAStateScope(manager, function() diaCorrelationSource(manager, shiny::isolate(shiny::reactiveValuesToList(normData))))
        } else normData$ruv_corrected_obj %||% normData$post_norm_obj, error = function(error) NULL)
    })
    # A preview that fails is only not shown: an error let through here would end the session.
    shiny::reactive(tryCatch({
        table <- source()
        if (!isSavedWorkflowReference(table)) return(NULL)
        group <- getProtNormRuvGroupingVariable(input$ruv_grouping_variable)
        key <- paste0("filter-preview-", digest::digest(list(table$entity_id, group), algo = "sha256"))
        manager <- workflowData$state_manager
        runner <- workflowOmicsManagedActions(omic)
        value <- if (is.null(runner)) {
            held[[key]] %||% (held[[key]] <- tryCatch(withWorkflowStateScope(manager, function()
                omicsFilterPreview(manager, omic, table, group)), error = function(error) list(message = conditionMessage(error))))
        } else {
            application <- workflowSessionApplication(session)
            # Another module's action holds the application: the runner cannot queue behind it, so ask again shortly.
            if (!is.null(application$active) && is.null(shiny::isolate(runner$step$active()))) {
                shiny::invalidateLater(500, session)
                NULL
            } else workflowOmicsDisplay(runner, key, omicsFilterPreviewOperation(omic), list(state = table, group = group))
        }
        if (is.null(value$message)) value
    }, error = function(error) NULL))
}

#' The registered name of an omic's preview action.
#' @noRd
omicsFilterPreviewOperation <- function(omic) {
    paste0(if (identical(omic, "proteomics")) "normalization" else omicsDeclarationBindings()[[omic]]$prefix, "_filter_preview")
}

# ------------------------------------------------------------------------------------------------
# The server.
# ------------------------------------------------------------------------------------------------

#' The operation of a runner's active step; empty when the step does not name one.
#' @noRd
omicNormStepOperation <- function(action) if (is.list(action)) action$operation %||% "" else ""

#' An output that never gets a value keeps a turning circle, so each starts empty; the handlers replace these at their
#' press. Proteomics' own server registers after this, so what it shows from the start is kept.
#' @noRd
registerOmicNormStartValues <- function(output, proteomics) {
    output$correlation_removed_samples <- shiny::renderUI(NULL)
    if (proteomics) {
        output$final_qc_heading <- shiny::renderText("")
        output$correlation_filter_summary <- shiny::renderText("")
        output$ruv_covariates_summary <- shiny::renderText("")
    } else output$norm_method_note <- shiny::renderUI(NULL)
}

#' The page's bar, button owners, card and what the shell's next line reads. Registered after the omic's own server, so
#' that the omic's runner is installed.
#' @param norm The omic's `norm` group.
#' @noRd
registerOmicNormPage <- function(input, output, session, workflowData, normData, omic, norm,
                                 toggle = shinyjs::toggleState, show = shinyjs::toggle, mark = shinyjs::toggleClass) {
    has_filter <- "correlation_filter" %in% norm$plot_tabs
    run_label <- omicNormRunLabel(norm)
    proteomics <- identical(omic, "proteomics")
    limpa <- shiny::reactive({
        workflowData$state_update_trigger
        proteomics && identical(tryCatch(workflowData$state_manager$workflow_type, error = function(error) NULL), "DIA_LIMPA")
    })
    normalised <- shiny::reactive(isTRUE(normData$normalization_complete))
    filtered <- shiny::reactive(isTRUE(normData$correlation_filtering_complete))
    failed <- shiny::reactive(isTRUE(workflowData$ruv_run_failed))
    owed <- shiny::reactive({
        workflowData$ruv_correction_selected
        workflowData$state_update_trigger
        limpa() && normalised() && (failed() || protNormRuvPendingForDa(workflowData))
    })
    # A step of this omic that is not a picture, and a step of any tab that a saving press would have to wait for.
    own_step <- shiny::reactive({
        runner <- workflowOmicsManagedActions(omic)
        action <- if (!is.null(runner) && is.function(runner$step$active)) runner$step$active()
        if (is.null(action)) return(NULL)
        operation <- omicNormStepOperation(action)
        if (!grepl("filter[-_]preview$", operation)) operation
    })
    busy <- shiny::reactive({
        running <- workflowSessionRunningStep(session)
        if (!is.null(running) && !workflowManagedQuietStale(running$operation %||% "")) "A step is still running."
    })
    running <- shiny::reactive(!is.null(own_step()) && !workflowManagedQuietStale(own_step()) &&
        grepl("normali[sz]|_log2$|_itsd|tmm|_ruvs?$|pearson|ruv_covariates", own_step()))
    preview <- if (has_filter) registerOmicNormFilterPreview(input, session, workflowData, normData, omic) else
        shiny::reactive(NULL)
    effect <- shiny::reactive(omicsFilterEffect(preview(), input$min_pearson_correlation_threshold))
    # Apply is the filled button only with the warning before a whole group is removed.
    fill_apply <- exists("omicsCorrelationGroupModal", mode = "function")

    main <- shiny::reactive({
        if (running()) return("")
        if (!normalised() || (failed() && !limpa())) return("run_normalization")
        if (has_filter && !filtered()) return(if (fill_apply) "apply_correlation_filter" else "")
        if (owed()) return("apply_ruv_covariates")
        ""
    })
    state <- shiny::reactive({
        if (running()) return("running")
        if (failed() && (!limpa() || filtered())) return("refused")
        if (!normalised()) {
            workflowData$state_update_trigger
            return(if (identical(workflowData$tab_status$quality_control, "complete")) "ready" else "not_ready")
        }
        if (has_filter && !filtered()) return(if (isTRUE(effect()$all)) "empty" else "filter")
        if (owed()) "ruv" else "done"
    })

    buttons <- list(
        run_normalization = list(label = run_label, reason = function() {
            if (!is.null(own_step())) "A step is still running."
        }),
        # Apply, Skip and Compute are not shown before the run, and a button that is not shown gives no reason.
        apply_correlation_filter = list(label = "Apply Correlation Filter", reason = function() if (normalised()) busy()),
        skip_correlation_filter = list(label = "Skip the correlation filter", reason = function() if (normalised()) busy()),
        apply_ruv_covariates = list(label = "Compute RUV-III Covariates", reason = function() {
            if (!normalised() || !limpa()) NULL else if (!is.null(own_step())) "A step is still running." else busy()
        }))
    if (!has_filter) buttons[c("apply_correlation_filter", "skip_correlation_filter")] <- NULL
    if (!proteomics) buttons$apply_ruv_covariates <- NULL
    if (!"actions" %in% names(norm$panels)) buttons$run_normalization <- NULL
    if ("export" %in% names(norm$panels)) buttons[[norm$panels$export$button]] <- list(
        label = norm$panels$export$label %||% "Export Normalised Data",
        # Proteomics exports the correlation-filtered table; the other omics export from the normalised one.
        reason = function() {
            if (!normalised()) "Run the normalisation first."
            else if (proteomics && !filtered()) "Apply or skip the correlation filter first."
        })
    # One call per button, each with its own values: a loop's variable would be read late, when the last one holds it.
    lapply(names(buttons), function(button) {
        force(button)
        registerOmicAction(session, button, buttons[[button]]$reason, buttons[[button]]$label, output, toggle)
    })
    if ("actions" %in% names(norm$panels)) {
        registerOmicAction(session, "reset_normalization", function() {
            if (!normalised() && !isTRUE(normData$ruv_run_stopped) && is.null(normData$post_filter_obj)) {
                "Nothing to reset: the normalisation has not been run."
            }
        }, "Reset to Pre-Normalisation", output, toggle)
    }

    shiny::observe({
        # Read so that the state is sent again once the buttons are drawn: a message sent before that is lost.
        for (button in names(buttons)) input[[button]]
        on <- normalised()
        if (has_filter) {
            show(id = "apply_correlation_filter-slot", condition = on)
            show(id = "skip_correlation_filter-slot", condition = on)
            show(id = "filter_step", condition = on)
        }
        if (proteomics) show(id = "apply_ruv_covariates-slot", condition = on && limpa())
        for (button in names(buttons)) mark(id = paste0(button, "-slot"), class = "omic-main",
            condition = identical(main(), button))
        mark(id = "result_card", class = "omic-card-refused", condition = failed())
    })
    # After a finished run the button says that pressing it runs again.
    if (!identical(omic, "transcriptomics") && "actions" %in% names(norm$panels)) shiny::observe({
        shiny::updateActionButton(session, "run_normalization",
            label = paste0(run_label, if (normalised()) " again"), icon = shiny::icon("play"))
    })

    # G4-12: a finished run opens on the PCA.
    shiny::observeEvent(normData$normalization_complete, {
        if (isTRUE(normData$normalization_complete)) shiny::updateTabsetPanel(session, "norm_qc_tabs", selected = "PCA")
    }, ignoreInit = TRUE)
    undone <- shiny::reactiveVal(FALSE)
    shiny::observeEvent(input$reset_normalization, {
        undone(TRUE)
        normData$session_saved <- NULL
    })
    shiny::observeEvent(normData$normalization_complete, if (isTRUE(normData$normalization_complete)) undone(FALSE))

    # Proteomics holds each table as its own saved copy, so only the threshold tells: Skip leaves none (in the
    # application) or 0 (from the worker), Apply holds the slider's value.
    skipped <- shiny::reactive(filtered() && if (proteomics) !isTRUE(normData$correlation_threshold > 0) else
        identical(normData$correlation_filtered_obj, normData$ruv_corrected_obj %||% normData$post_norm_obj))
    steps <- shiny::reactive(if (limpa() && (owed() || isTRUE(workflowData$ruv_correction_selected))) 3L else 2L)

    output$bar_status <- shiny::renderUI({
        now <- state()
        threshold <- input$min_pearson_correlation_threshold
        switch(now,
            running = omicBarStatusUi("running", "Other buttons are paused until it has finished."),
            refused = omicBarStatusUi("refused", "The correction for unwanted variation was not applied."),
            not_ready = omicBarStatusUi("not_ready", "Quality control is not finished."),
            ready = omicBarStatusUi("ready", "Not run yet."),
            filter = omicBarStatusUi("ready", paste(c("The correlation filter is neither applied nor skipped yet.",
                omicsFilterEffectText(effect(), threshold)), collapse = " "), sprintf("Step 1 of %d done", steps())),
            empty = omicBarStatusUi("attention", omicsFilterEffectText(effect(), threshold)),
            ruv = omicBarStatusUi("ready", "The RUV factors are not computed yet.", "Step 2 of 3 done"),
            done = omicBarStatusUi("done", if (!has_filter) NULL else if (skipped())
                "Correlation filter skipped: every sample is kept." else "Correlation filter applied."))
    })

    output$norm_card <- shiny::renderUI({
        head <- function(headline, ...) shiny::tagList(shiny::tags$h3(headline), lapply(list(...), shiny::tags$p))
        if (failed()) return(head("Not done: the correction for unwanted variation (RUV) could not be applied",
            "Nothing was saved for it. Change the RUV settings or choose no removal, then run again. The reason is in the log."))
        if (!normalised()) {
            return(head(if (undone()) sprintf("Undone. Press %s to run this step again.", run_label) else "No result yet",
                sprintf("The plots appear below after the normalisation. Press %s.", run_label)))
        }
        head("Normalisation done", if (!has_filter) NULL else if (!filtered())
            "Correlation filter: neither applied nor skipped yet." else if (skipped())
            "Correlation filter: skipped, every sample kept." else "Correlation filter: applied.")
    })
    output$session_saved <- shiny::renderUI({
        if (length(normData$session_saved)) shiny::tags$p(omicNormSessionSavedText(normData$session_saved, omic))
    })

    shiny::observe({
        now <- state()
        value <- list(state = switch(now, filter = , ruv = , done = "done", empty = "refused", now), button = run_label)
        if (identical(now, "refused") && !limpa()) value$variant <- "ruv"
        if (identical(now, "empty")) {
            keeps <- floor(effect()$highest * 20) / 20
            value$variant <- "empty"
            value$threshold <- if (is.finite(keeps) && keeps >= 0) keeps else NA_real_
        }
        setOmicPageState(workflowData, "normalization", value)
    })
    invisible(NULL)
}
