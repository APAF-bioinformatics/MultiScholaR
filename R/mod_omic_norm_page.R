# The Normalisation page of every omic on the shared page parts (utils_page_frame.R): the action bar, the result card,
# what each button's grey state says and what the shell's next line reads. One owner per button: nothing else disables or enables these buttons. ALL WORDING IS A PROPOSAL.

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
            icon = shiny::icon("forward")),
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
    shiny::div(class = "omic-card", `data-testid` = "omic-result-card",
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
            min = 0.0, max = 1.0, value = 0.5, step = 0.05, width = "100%")),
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
# The server.
# ------------------------------------------------------------------------------------------------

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
        if (is.null(action)) NULL else action$operation %||% ""
    })
    busy <- shiny::reactive({
        running <- workflowSessionRunningStep(session)
        if (!is.null(running) && !workflowManagedQuietStale(running$operation %||% "")) "A step is still running."
    })
    running <- shiny::reactive(!is.null(own_step()) && !workflowManagedQuietStale(own_step()) &&
        grepl("normali[sz]|_log2$|_itsd|tmm|_ruvs?$|pearson|ruv_covariates", own_step()))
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
        if (has_filter && !filtered()) return("filter")
        if (owed()) "ruv" else "done"
    })

    buttons <- list(
        run_normalization = list(label = run_label, reason = function() {
            if (!is.null(own_step())) "A step is still running."
        }),
        apply_correlation_filter = list(label = "Apply Correlation Filter", reason = function() {
            if (!normalised()) "Run the normalisation first." else busy()
        }),
        skip_correlation_filter = list(label = "Skip the correlation filter", reason = function() {
            if (!normalised()) "Run the normalisation first." else busy()
        }),
        apply_ruv_covariates = list(label = "Compute RUV-III Covariates", reason = function() {
            if (!is.null(own_step())) "A step is still running." else busy()
        }))
    if (!has_filter) buttons[c("apply_correlation_filter", "skip_correlation_filter")] <- NULL
    if (!proteomics) buttons$apply_ruv_covariates <- NULL
    if (!"actions" %in% names(norm$panels)) buttons$run_normalization <- NULL
    if ("export" %in% names(norm$panels)) buttons[[norm$panels$export$button]] <- list(
        label = norm$panels$export$label %||% "Export Normalised Data",
        reason = function() if (!normalised()) "Run the normalisation first.")
    for (button in names(buttons)) {
        registerOmicAction(session, button, buttons[[button]]$reason, buttons[[button]]$label, output, toggle)
    }
    if ("actions" %in% names(norm$panels)) {
        registerOmicAction(session, "reset_normalization", function() {
            if (!normalised() && !isTRUE(normData$ruv_run_stopped) && is.null(normData$post_filter_obj)) {
                "Nothing to reset: the normalisation has not been run."
            }
        }, "Reset to Pre-Normalisation", output, toggle)
    }

    shiny::observe({
        on <- normalised()
        if (has_filter) {
            show(id = "apply_correlation_filter-slot", condition = on)
            show(id = "skip_correlation_filter-slot", condition = on)
            show(id = "filter_step", condition = on)
        }
        if (proteomics) show(id = "apply_ruv_covariates-slot", condition = on && limpa())
        for (button in names(buttons)) mark(id = paste0(button, "-slot"), class = "omic-main",
            condition = identical(main(), button))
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

    skipped <- shiny::reactive(filtered() &&
        identical(normData$correlation_filtered_obj, normData$ruv_corrected_obj %||% normData$post_norm_obj))
    steps <- shiny::reactive(if (limpa() && (owed() || isTRUE(workflowData$ruv_correction_selected))) 3L else 2L)

    output$bar_status <- shiny::renderUI({
        now <- state()
        switch(now,
            running = omicBarStatusUi("running", "Other buttons are paused until it has finished."),
            refused = omicBarStatusUi("refused", "The correction for unwanted variation was not applied."),
            not_ready = omicBarStatusUi("not_ready", "Quality control is not finished."),
            ready = omicBarStatusUi("ready", "Not run yet."),
            filter = omicBarStatusUi("ready", "The correlation filter is neither applied nor skipped yet.",
                sprintf("Step 1 of %d done", steps())),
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
        value <- list(state = switch(now, filter = , ruv = , done = "done", now), button = run_label)
        if (identical(now, "refused") && !limpa()) value$variant <- "ruv"
        setOmicPageState(workflowData, "normalization", value)
    })
    invisible(NULL)
}
