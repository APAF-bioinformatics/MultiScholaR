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
        "of this project are removed from the app. Files already saved stay in the project folder, but the import and the",
        "later steps replace files of the same name: copy the folder first to keep them."),
    confirm = "Import and start again",
    keep = "Keep the current analysis")

#' G1-41. The files an earlier session left in the project's results folder: after "Use Existing Project" the app holds no
#' analysis, and a new import would replace them. The annotation cache is not a result.
#' @param resultsDir `<project>/results/<omic>`, or NULL.
#' @return The files, relative to `resultsDir`.
#' @noRd
omicProjectResultFiles <- function(resultsDir) {
    if (length(resultsDir) != 1L || is.na(resultsDir) || !dir.exists(resultsDir)) return(character())
    files <- list.files(resultsDir, recursive = TRUE)
    files[!startsWith(files, "cache/")]
}

#' The question before an import replaces the results an earlier session left (draft wording for the owner).
#' @noRd
omicEarlierResultsTexts <- function(resultsDir) list(
    title = "Replace the results already in this project?",
    body = sprintf(paste("This project already holds results, in %s. New data replace them: the import and the later",
        "steps replace files of the same name. Copy the project folder first to keep them."), resultsDir),
    confirm = "Import anyway",
    keep = "Cancel")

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
        context$normalisation_undone <- FALSE
        # What an earlier export or restore kept for the tabs belongs to the earlier file.
        context$native_extra_references <- context$native_metadata_reference <- NULL
        publishWorkflowStateHead(context, truncateDIAStepProvenance(snapshot))
    })
    context$kit247_design_compared <- NULL
    context$pending_provenance <- NULL
    invisible(manager)
}

#' The Quality Control sub-tab that makes each state, as its module id under the Quality Control module; NULL states
#' give every sub-tab.
#' @noRd
omicQcStateTabs <- function(states, omic_type = "") {
    tabs <- if (identical(omic_type, "proteomics")) {
        peptide <- c(qvalue_filtered = "qvalue_filter", protein_peptide_filtered = "protein_peptide_filter",
            precursor_rollup = "rollup", intensity_filtered = "intensity_filter", sample_filtered = "sample_filter",
            replicate_filtered = "replicate_filter", imputed = "imputation", log2_matrix = "log2_matrix",
            peptide_accession_cleaned = "accession_cleanup")
        protein <- c(protein_s4_created = "rollup", protein_accession_cleaned = "cleanup",
            protein_intensity_filtered = "intensity_filter", duplicates_removed = "duplicate_removal",
            protein_replicate_filtered = "replicate_filter", protein_dpc_quant = "dpc_quant",
            protein_normalised = "normalisation", peptide_count_filtered = "peptide_count")
        all <- c(stats::setNames(paste0("peptide_qc-", peptide), names(peptide)),
            stats::setNames(paste0("protein_qc-", protein), names(protein)))
        if (is.null(states)) all else all[states]
    } else {
        shared <- c(intensity_filtered = "intensity", expression_filtered = "filter", duplicates_resolved = "duplicates",
            samples_removed = "samples", qc_complete = "s4_finalize")
        if (is.null(states)) c(shared, compare = "compare") else shared[sub("^(lipid|metab|trx)_", "", states)]
    }
    tabs <- unique(unname(tabs[!is.na(tabs)]))
    # The before-and-after figures of transcriptomics show every step.
    if (length(tabs) && any(startsWith(as.character(states), "trx_"))) tabs <- c(tabs, "compare")
    tabs
}

#' G3-01, G1-07: a Quality Control sub-tab lets go of what it drew when the analysis is started again or an Undo takes
#' its step away. Figures and tables go by the reactive values behind them; the result texts are assigned empty (the next
#' run assigns them again). Nothing is removed from the browser behind Shiny's back. The tab whose Undo was pressed
#' keeps its text, which says what was undone.
#' @param tab The sub-tab as `omicQcStateTabs()` names it.
#' @param values The tab's `reactiveVal`s behind its figures and tables.
#' @param texts Output ids the tab's steps assign.
#' @noRd
dropOmicQcOnRestart <- function(workflowData, output, tab, values = list(), texts = character()) {
    session <- shiny::getDefaultReactiveDomain()
    if (is.null(session)) return(invisible(NULL))
    drop <- function(keep_text = FALSE) {
        for (value in values) value(NULL)
        if (!keep_text) for (id in texts) output[[id]] <- shiny::renderText(NULL)
    }
    shiny::observeEvent(workflowData$analysis_restart, drop(), ignoreInit = TRUE)
    shiny::observeEvent(workflowData$analysis_undone, {
        undone <- workflowData$analysis_undone
        if (tab %in% undone$qc) drop(identical(session$ns(""), undone$pressed))
    }, ignoreInit = TRUE)
    invisible(NULL)
}

#' DIA with limpa: the next step, kept beside the Run button (G3-19). NULL on the other routes and before the run.
#' @param workflowData The workflow bus.
#' @param normData The normalisation tab's values.
#' @noRd
protNormNextStepText <- function(workflowData, normData) {
    manager <- workflowData$state_manager
    if (is.null(manager) || !identical(manager$workflow_type, "DIA_LIMPA") || !isTRUE(normData$normalization_complete)) return(NULL)
    if (!isTRUE(normData$correlation_filtering_complete)) return("Next: open the 'Correlation Filtering' tab.")
    if (protNormRuvPendingForDa(workflowData)) return("Next: press 'Compute RUV-III Covariates' on the 'Correlation Filtering' tab.")
    "Next: open the Differential abundance tab."
}

#' The next-step line under "Run Normalization & RUV" (inserted, so the shared panel is as it was).
#' @noRd
registerProtNormNextStep <- function(output, session, workflowData, normData) {
    output$next_step <- shiny::renderUI({
        workflowData$ruv_correction_selected
        workflowData$state_update_trigger
        workflowData$tab_status
        text <- protNormNextStepText(workflowData, normData)
        if (!is.null(text)) shiny::tags$p(shiny::strong(text))
    })
    if (inherits(session, "session_proxy") || inherits(session, "ShinySession")) {
        session$onFlushed(function() tryCatch(shiny::insertUI(paste0("#", session$ns("run_normalization")), "afterEnd",
            shiny::uiOutput(session$ns("next_step")), immediate = TRUE, session = session),
            error = function(e) logger::log_warn(paste("The next-step line was not placed:", conditionMessage(e)))), once = TRUE)
    }
    invisible(NULL)
}

#' Bus fields an analysis adds beside `omicWorkflowInitialBus()`'s.
#' @noRd
OMIC_RESTART_DERIVED <- c("accession_cleanup_results", "da_analysis_results_list", "da_ui_params", "design_formula_saved",
    "design_renames",
    "enrichment_organism_filter", "enrichment_ui_params", "fasta_file_path", "fasta_metadata", "aa_seq_tbl_final",
    "mixed_species_analysis", "organism_distribution", "prot_design_log2_counts", "protein_counts",
    "protein_replicate_filter_in_progress", "qc_params", "reference_mapping_done", "ruv_normalised_for_da_analysis_obj",
    "ruv_optimization_result", "uniprot_annotation_removed", "uniprot_dat_cln", "uniprot_mapping", "uniparc_mapping")

#' Set the open analysis aside before a new import: the state history, the workflow bus, every later tab's mark, and
#' (through `analysis_restart`, which the tabs observe) what the tabs hold and show.
#' @param workflowData The workflow bus.
#' @param config An omic GUI configuration (`omicGuiConfig()`).
#' @noRd
restartOmicAnalysis <- function(workflowData, config, announce = TRUE) {
    manager <- shiny::isolate(workflowData$state_manager)
    if (!is.null(manager)) restartOmicStateHistory(manager)
    initial <- omicWorkflowInitialBus(config$shell)
    cleared <- setdiff(names(initial), c("state_manager", "tab_status"))
    for (name in cleared) workflowData[[name]] <- initial[[name]]
    # Audit M1: what the earlier analysis added to the bus beside its starting fields.
    for (name in c("design_matrix", "contrasts_tbl", "ruv_control_list", "ruv_correction_selected", "filtering_progress",
        OMIC_RESTART_DERIVED)) {
        if (!is.null(shiny::isolate(workflowData[[name]]))) workflowData[[name]] <- NULL
    }
    workflowData$ruv_run_failed <- FALSE
    status <- shiny::isolate(workflowData$tab_status)
    for (key in names(status)[-1L]) status[[key]] <- "disabled"
    workflowData$tab_status <- status
    if (announce) announceOmicRestart(workflowData)
    invisible(workflowData)
}

#' Tell the tabs that the analysis was started again, so that they let go of what they hold and show.
#' @noRd
announceOmicRestart <- function(workflowData) {
    workflowData$analysis_restart <- (shiny::isolate(workflowData$analysis_restart) %||% 0L) + 1L
    workflowData$state_update_trigger <- Sys.time()
    invisible(workflowData)
}

#' The import button's gate: with no analysis and no results in the project the import runs at once; otherwise the user is
#' asked, and only the confirming button imports. `proceed` is given the restart, which it calls once the new file has been read and checked, so
#' that a file that cannot be imported leaves the open analysis as it was (audit M2).
#' @param input,session The import module's.
#' @param workflowData The workflow bus.
#' @param config An omic GUI configuration.
#' @param observeEventFn,showModal,removeModal Shiny's, injectable.
#' @param announce FALSE when the importer can still refuse after the restart and announces it itself.
#' @param resultsDir The omic's results folder.
#' @return `function(proceed)`, `proceed` a `function(restart)`; `restart()` is TRUE when an analysis was set aside.
#' @noRd
installReimportGuard <- function(input, session, workflowData, config, observeEventFn = shiny::observeEvent,
                                 showModal = shiny::showModal, removeModal = shiny::removeModal, announce = TRUE,
                                 resultsDir = NULL) {
    pending <- NULL
    observeEventFn(input$reimport_confirm, {
        removeModal()
        proceed <- pending
        pending <<- NULL
        if (workflowPressRefused(session)) return(invisible(NULL))
        if (!is.null(proceed)) proceed(function() {
            # Asked about earlier files only: there is no analysis to set aside.
            if (!omicAnalysisExists(workflowData)) return(invisible(NULL))
            restartOmicAnalysis(workflowData, config, announce = announce)
            TRUE
        })
    })
    function(proceed) {
        # A press while a step runs is refused before anything is asked.
        if (workflowPressRefused(session)) return(invisible(NULL))
        open <- omicAnalysisExists(workflowData)
        if (!open && !length(omicProjectResultFiles(resultsDir))) return(proceed(function() invisible(NULL)))
        pending <<- proceed
        texts <- if (open) omicReimportTexts() else omicEarlierResultsTexts(resultsDir)
        showModal(shiny::modalDialog(title = texts$title, texts$body, easyClose = FALSE, footer = shiny::tagList(
            shiny::modalButton(texts$keep),
            shiny::actionButton(session$ns("reimport_confirm"), texts$confirm, class = "btn-warning"))))
        invisible(NULL)
    }
}

#' Run `clear` when the analysis is started again (`restartOmicAnalysis`) and, with `step`, when an Undo takes that
#' step's results away (`markStepsUndone`), leaving the tab marks they wrote.
#' @param step NULL, or the step as `markStepsUndone` names it (a tab status key).
#' @noRd
onOmicAnalysisRestart <- function(workflowData, clear, step = NULL) {
    keeping_marks <- function() {
        status <- workflowData$tab_status
        clear()
        workflowData$tab_status <- status
    }
    shiny::observeEvent(workflowData$analysis_restart, keeping_marks(), ignoreInit = TRUE)
    if (!is.null(step)) shiny::observeEvent(workflowData$analysis_undone, {
        if (step %in% workflowData$analysis_undone$steps) keeping_marks()
    }, ignoreInit = TRUE)
    # A loaded session brings no summary, copy or report: what the Summary holds is of the analysis before the load.
    if (identical(step, "session_summary")) shiny::observeEvent(list(workflowData$native_session_restored, workflowData$session_reloaded), {
        keeping_marks()
        markOmicStepNotDone(workflowData, step)
    }, ignoreInit = TRUE)
}

#' A step marked done goes back to not done. One that was not done keeps its mark.
#' @noRd
markOmicStepNotDone <- function(workflowData, step) {
    status <- shiny::isolate(workflowData$tab_status)
    if (identical(status[[step]], "complete")) {
        status[[step]] <- "pending"
        workflowData$tab_status <- status
    }
    invisible(workflowData)
}

#' The question before a saved folder of another project replaces the open project's data: asked for a folder that holds
#' saved data (not a design file alone), lies outside the open project and would replace something.
#' @param input,session The design module's.
#' @param workflowData The workflow bus.
#' @param experimentPaths The omic's project paths (`source_dir` is `<project>/scripts/<omic>`).
#' @return `function(importPath, proceed)`.
#' @noRd
installForeignDesignGuard <- function(input, session, workflowData, experimentPaths, observeEventFn = shiny::observeEvent,
                                      showModal = shiny::showModal, removeModal = shiny::removeModal) {
    pending <- NULL
    observeEventFn(input$foreign_design_confirm, {
        removeModal()
        proceed <- pending
        pending <<- NULL
        if (workflowPressRefused(session)) return(invisible(NULL))
        if (!is.null(proceed)) proceed()
    })
    function(importPath, proceed) {
        foreign <- omicDesignFolderIsForeign(workflowData, experimentPaths, importPath)
        workflowData$design_folder_foreign <- foreign
        if (!foreign) return(proceed())
        pending <<- proceed
        showModal(shiny::modalDialog(title = "Import data from another project?",
            sprintf(paste("The folder %s is not in the open project. It holds saved data, a design and settings, which",
                "replace those of the open project. Files already saved stay in the project folder, but the import and the later",
                "steps replace files of the same name: copy the folder first to keep them."), importPath),
            easyClose = FALSE, footer = shiny::tagList(shiny::modalButton("Keep the current analysis"),
                shiny::actionButton(session$ns("foreign_design_confirm"), "Import from this folder", class = "btn-warning"))))
        invisible(NULL)
    }
}

#' @noRd
omicDesignFolderIsForeign <- function(workflowData, experimentPaths, importPath) {
    source_dir <- experimentPaths$source_dir
    if (length(source_dir) != 1L || !nzchar(source_dir) || length(importPath) != 1L || !dir.exists(importPath) ||
        !any(file.exists(file.path(importPath, c("data_cln.tab", "assay_manifest.txt"))))) return(FALSE)
    if (is.null(shiny::isolate(workflowData$data_tbl)) && !omicAnalysisExists(workflowData) &&
        !length(omicProjectResultFiles(experimentPaths$results_dir))) return(FALSE)
    project <- if (identical(basename(dirname(source_dir)), "scripts")) dirname(dirname(source_dir)) else source_dir
    path <- function(x) paste0(normalizePath(x, winslash = "/", mustWork = FALSE), "/")
    !startsWith(path(importPath), path(project))
}
