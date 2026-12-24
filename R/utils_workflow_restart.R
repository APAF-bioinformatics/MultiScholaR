# G1-07 (UX review 2026-12-24, D8): importing a second file into a project whose design is saved asks first, then
# starts the analysis again. Result files in the project folder are kept.

#' Whether an import would leave an analysis behind: a saved design, or any state after the empty start.
#' @param workflowData The workflow bus.
#' @return TRUE or FALSE.
#' @noRd
omicAnalysisExists <- function(workflowData) {
    manager <- shiny::isolate(workflowData$state_manager)
    history <- if (is.null(manager)) character() else
        tryCatch(diaStateHistory(manager), error = function(e) character())
    length(setdiff(history, "initial")) > 0L || !is.null(shiny::isolate(workflowData$design_matrix))
}

#' The question before a second import (CONSOLIDATED-FULL G1-07; wording for the owner).
#' @noRd
omicReimportTexts <- function() list(
    title = "Import a new file?",
    body = paste("This starts the analysis again. The design, quality control, normalisation and differential analysis",
        "of this project are removed from the app. Files already saved stay in the project folder."),
    confirm = "Import and start again",
    keep = "Keep the current analysis")

#' The state history back to its empty start, with nothing remembered from the earlier design.
#' @param manager Session owner.
#' @noRd
restartOmicStateHistory <- function(manager) {
    if (!inherits(manager, "DIAStateAdapter")) {
        manager$state_history <- manager$state_history[1L]
        manager$current_state <- "initial"
        return(invisible(manager))
    }
    context <- manager$.context
    if (!is.null(context$store$execution_owner)) cancelWorkflowAction(context$store$execution_owner, "reverted")
    withWorkflowStateScope(manager, function() {
        snapshot <- context$snapshot
        snapshot$state_history <- snapshot$state_history[1L]
        snapshot$current_state <- "initial"
        snapshot$da_results <- snapshot$enrichment_results <- snapshot$design_formula <- NULL
        snapshot$qc_sources <- list()
        publishWorkflowStateHead(context, truncateDIAStepProvenance(snapshot))
    })
    context$kit247_design_compared <- NULL
    context$pending_provenance <- NULL
    invisible(manager)
}

#' Set the open analysis aside before a new import: the state history, the workflow bus, every later tab's mark, and
#' (through `analysis_restart`, which the tabs observe) what the tabs hold and show.
#' @param workflowData The workflow bus.
#' @param config An omic GUI configuration (`omicGuiConfig()`).
#' @param session The import module's session, or NULL.
#' @noRd
restartOmicAnalysis <- function(workflowData, config, session = NULL) {
    manager <- shiny::isolate(workflowData$state_manager)
    if (!is.null(manager)) restartOmicStateHistory(manager)
    initial <- omicWorkflowInitialBus(config$shell)
    cleared <- setdiff(names(initial), c("state_manager", "tab_status"))
    for (name in cleared) workflowData[[name]] <- initial[[name]]
    for (name in c("design_matrix", "contrasts_tbl", "ruv_control_list", "ruv_correction_selected")) {
        if (!is.null(shiny::isolate(workflowData[[name]]))) workflowData[[name]] <- NULL
    }
    workflowData$ruv_run_failed <- FALSE
    status <- shiny::isolate(workflowData$tab_status)
    for (key in names(status)[-1L]) status[[key]] <- "disabled"
    workflowData$tab_status <- status
    workflowData$analysis_restart <- (shiny::isolate(workflowData$analysis_restart) %||% 0L) + 1L
    workflowData$state_update_trigger <- Sys.time()
    if (inherits(session, "session_proxy") || inherits(session, "ShinySession")) {
        # The texts, figures and tables the later tabs drew for the earlier file; each is drawn again when it has
        # something new to show. Inputs are left alone.
        panes <- vapply(config$shell$tabs[-1L], function(tab) paste0(config$shell$omic_type, "_workflow-", tab$module_id, "-"), "")
        kinds <- c(".shiny-text-output", ".shiny-plot-output", ".shiny-image-output", ".datatables")
        selector <- paste(as.vector(outer(sprintf("[id^='%s']", panes), kinds, paste0)), collapse = ",")
        tryCatch(shinyjs::runjs(sprintf("$(\"%s\").empty();", selector)),
            error = function(e) logger::log_warn(paste("Earlier outputs were not cleared:", conditionMessage(e))))
    }
    invisible(workflowData)
}

#' The import button's gate: with no analysis the import runs at once; with one, the user is asked, and only "Import and
#' start again" restarts and imports.
#' @param input,session The import module's.
#' @param workflowData The workflow bus.
#' @param config An omic GUI configuration.
#' @param observeEventFn,showModal,removeModal Shiny's, injectable.
#' @return `function(proceed)`.
#' @noRd
installReimportGuard <- function(input, session, workflowData, config, observeEventFn = shiny::observeEvent,
                                 showModal = shiny::showModal, removeModal = shiny::removeModal) {
    pending <- NULL
    observeEventFn(input$reimport_confirm, {
        removeModal()
        proceed <- pending
        pending <<- NULL
        if (is.null(proceed)) return(invisible(NULL))
        restartOmicAnalysis(workflowData, config, session)
        proceed()
    })
    function(proceed) {
        if (!omicAnalysisExists(workflowData)) return(proceed())
        pending <<- proceed
        texts <- omicReimportTexts()
        showModal(shiny::modalDialog(title = texts$title, texts$body, easyClose = FALSE, footer = shiny::tagList(
            shiny::modalButton(texts$keep),
            shiny::actionButton(session$ns("reimport_confirm"), texts$confirm, class = "btn-warning"))))
        invisible(NULL)
    }
}

#' Run `clear` when the analysis is started again (`restartOmicAnalysis`), leaving the tab marks it wrote.
#' @noRd
onOmicAnalysisRestart <- function(workflowData, clear) {
    shiny::observeEvent(workflowData$analysis_restart, {
        status <- workflowData$tab_status
        clear()
        workflowData$tab_status <- status
    }, ignoreInit = TRUE)
}
