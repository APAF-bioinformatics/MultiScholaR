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

# KIT-103 W4: the shared design tab (kit-103 design 4.5), the frame of every omic's design step. It
# renders the lipid design tab's markup (mod_lipid_design_ui.R at 616e1147) with the omic's texts
# from `config$design`, and serves, in the lipid server's order (mod_lipid_design_server.R and its
# helper files at 616e1147): the import-existing-design plugin, the `data_available` and
# `design_matrix_exists` outputs, the builder slot (mod_omic_design_builder.R), the commit's GUI
# side and the saved-results previews. The commit and the import are the core's
# (`commitOmicsDesign()`, `readOmicsDesignImport()`, `commitOmicsDesignImport()`,
# utils_workflow_omics_design.R); the frame keeps the modal, the notifications, the QC trigger and
# the tab status (KIT-102's split). Every id, test id, text and notification is the omic's today.
# Proteomics (KIT-103 W6) runs on the same frame with its own plugins (`protDesignServerPlugins()`,
# mod_prot_design.R): its import panel (`proteomics`), its builder UI over the `dia_long` adapter,
# and its own commit (`prot_hook`), with its UniProt progress handler in the UI. Recorded
# divergences from conventions/R-shiny.md: the wellPanel layout, the shinyFiles fallback to a text
# input in test mode, the in-process commit, and the two status outputs assigned a `reactive`
# (their client-side conditions read them; under testServer they read as an error, which the entry
# oracles record) are kept, under the existing-code scope rule of conventions/R.md.

# ------------------------------------------------------------------------------------------------
# The UI.
# ------------------------------------------------------------------------------------------------

#' A tag with the design's configured test id `key`, when the omic has one.
#' @noRd
omicsDesignTestid <- function(tag, design, key) {
    id <- unname(design$testids[key])
    if (is.na(id)) tag else testid(tag, id)
}

#' The builder slot: the shared builder, or proteomics' own builder UI (back-reference #4).
#' @noRd
omicsDesignBuilderSlotUi <- function(ns, config) {
    switch(config$design$builder_ui,
        shared = mod_omic_design_builder_ui(ns("builder"), config),
        proteomics = mod_prot_design_builder_ui(ns("builder")))
}

#' KIT-312 (section C). The supplied RUV control list's features in words, by omic.
#' @noRd
omicsDesignControlListFeatures <- function(omicType) {
    switch(omicType, proteomics = "proteins", lipidomics = "lipids", metabolomics = "metabolites",
        transcriptomics = "genes", "features")
}

#' KIT-312 (section C). The design tab's box for the supplied RUV control list (optional), above the builder: the one
#' place the list is entered. It is saved with the design (Save Design); the normalisation tab shows it read only.
#' Wording: DRAFT, the owner's (VAL-41).
#' @noRd
omicsDesignControlListUi <- function(ns, config) {
    texts <- omicGuiRuvTexts(omicsDesignControlListFeatures(config$shell$omic_type))
    shiny::wellPanel(
        shiny::textAreaInput(ns("ruv_control_list"), texts[["control_list_design"]], value = "", rows = 4, width = "100%"),
        shiny::uiOutput(ns("ruv_control_list_count")),
        shiny::p(class = "ruv-control-list-what", texts[["control_list_what"]]),
        shiny::helpText(texts[["control_list_help"]]))
}

#' What the Design tab says after an analysis was opened from a saved `.rds`, which holds no imported tables.
#' @noRd
omicsDesignRdsLoadedText <- function() {
    paste("This analysis was opened from a saved .rds file, which holds no imported tables, so the design cannot be",
        "changed here. To change it, import the data again on the Setup & Import tab.")
}

#' The design tab's UI: the heading with the import button (with an import plugin), the help, the
#' multi-assay banner (when configured), the builder and the saved-results previews while data is
#' available, else the no-data note.
#' @param id Module id (the design tab's).
#' @param config An omic GUI configuration (`omicGuiConfig()`).
#' @noRd
mod_omic_design_ui <- function(id, config) {
    validateOmicGuiConfig(config)
    ns <- shiny::NS(id)
    design <- config$design
    shiny::tagList(
        # Proteomics' commit hook reports its UniProt step's progress to this handler (KIT-103 W6).
        if (identical(design$commit, "prot_hook")) protDesignUniprotProgressScript(),
        shiny::fluidRow(shiny::column(12, shiny::wellPanel(
        shiny::fluidRow(
            shiny::column(8, shiny::h3("Design Matrix Builder")),
            if (!is.null(design$design_import)) shiny::column(4, omicsDesignTestid(
                shiny::actionButton(ns("show_import_modal"), "Import Existing Design", icon = shiny::icon("folder-open"),
                    class = "btn-info pull-right"), design, "import_existing"))),
        shiny::p(design$help),
        if (isTRUE(design$multi_assay_banner)) shiny::div(class = "alert alert-info", style = "margin-top: 10px;",
            shiny::icon("info-circle"), shiny::tags$strong(" Multi-Assay Workflow: "),
            "Design applies uniformly across all assay modes (LCMS_Pos, LCMS_Neg, GCMS, etc.). ",
            "Sample assignments and contrasts are shared."),
        shiny::conditionalPanel(condition = paste0("output['", ns("data_available"), "']"),
            # The saved design is listed after a load; an .rds brings no imported tables, and the page says so.
            shiny::conditionalPanel(condition = paste0("output['", ns("rds_design_only"), "']"),
                shiny::div(class = "alert alert-warning", shiny::icon("info-circle"), omicsDesignRdsLoadedText())),
            omicsDesignControlListUi(ns, config),
            omicsDesignBuilderSlotUi(ns, config),
            shiny::hr(),
            shiny::h3("Saved Results Preview"),
            shiny::p(design$preview_text),
            shiny::conditionalPanel(condition = paste0("output['", ns("design_matrix_exists"), "']"),
                shiny::wellPanel(
                    shiny::h4("Current Design Matrix"),
                    DT::DTOutput(ns("design_matrix_preview")),
                    shiny::br(),
                    shiny::h4("Defined Contrasts"),
                    DT::DTOutput(ns("contrasts_preview")),
                    if (isTRUE(design$preview_assays)) shiny::tagList(shiny::br(), shiny::h4("Assays Included"),
                        shiny::verbatimTextOutput(ns("assays_preview")))))),
        shiny::conditionalPanel(condition = paste0("!output['", ns("data_available"), "']"),
            shiny::div(class = "alert alert-info", shiny::icon("info-circle"),
                shiny::conditionalPanel(condition = paste0("!output['", ns("rds_loaded"), "']"), design$no_data_text),
                shiny::conditionalPanel(condition = paste0("output['", ns("rds_loaded"), "']"), omicsDesignRdsLoadedText())))))))
}

# ------------------------------------------------------------------------------------------------
# The server.
# ------------------------------------------------------------------------------------------------

#' The design tab's server, in today's order: the import plugin, the status outputs, the builder,
#' the commit of its results and the previews.
#' @param id Module id.
#' @param workflow_data The workflow bus.
#' @param experiment_paths The experiment's project paths (`source_dir`, `base_dir`).
#' @param volumes shinyFiles volumes (a function, a value, or NULL for the system's).
#' @param qc_trigger Optional QC trigger, set TRUE after a commit.
#' @param config An omic GUI configuration (`omicGuiConfig()`) with its design function fields.
#' @return The builder's results (a reactiveVal), invisibly.
#' @noRd
mod_omic_design_server <- function(id, workflow_data, experiment_paths, volumes = NULL, qc_trigger = NULL, config) {
    validateOmicGuiConfig(config)
    plugins <- omicsDesignServerPlugins(config)
    shiny::moduleServer(id, function(input, output, session) {
        registerOmicsDesignServer(input, output, session, workflow_data, experiment_paths, volumes, qc_trigger,
            config, plugins)
    })
}

#' The design tab's server inside its module session (`mod_omic_design_server`; proteomics'
#' `registerProtDesignServerShells`), in today's order.
#' @param plugins The tab's plugins (`omicsDesignServerPlugins()`).
#' @return The builder's results (a reactiveVal), invisibly.
#' @noRd
registerOmicsDesignServer <- function(input, output, session, workflow_data, experiment_paths, volumes, qc_trigger,
                                      config, plugins = omicsDesignServerPlugins(config)) {
    # KIT-368: set only by a committed import of a design (never by a builder Save), kept off the workflow bus.
    design_imported <- shiny::reactiveVal(NULL)
    # A design save that the closing of the app cut off is undone when the project is next opened.
    shiny::observe({
        recovered <- recoverOmicsDesignSet(experiment_paths$source_dir)
        if (isTRUE(recovered) || !is.null(attr(recovered, "unfinished"))) {
            shiny::showNotification(paste("The last save of the design did not finish (the app was closed while it was",
                "writing).", attr(recovered, "unfinished") %||% "The earlier design files have been put back.",
                "Save the design again."), type = "warning", duration = NULL)
        }
    })
    plugins$import(input, output, session, workflow_data, experiment_paths, volumes, qc_trigger, config, design_imported)
    # A loaded session's design is shown on this page.
    shiny::observeEvent(workflow_data$design_session_loaded, {
        signalOmicsDesignRestored(design_imported, workflow_data, workflow_data$design_session_loaded$formula)
    })

    # A loaded session's design is shown even where the imported data are not in this session.
    output$data_available <- shiny::reactive({
        (!is.null(workflow_data$data_tbl) && !is.null(workflow_data$config_list)) ||
            (!is.null(workflow_data$design_session_loaded) && !is.null(workflow_data$design_matrix))
    })
    shiny::outputOptions(output, "data_available", suspendWhenHidden = FALSE)
    output$rds_loaded <- shiny::reactive(isTRUE(workflow_data$session_norm_tab$ruv_inputs$from_rds) ||
        isTRUE(workflow_data$rds_session_loaded))
    shiny::outputOptions(output, "rds_loaded", suspendWhenHidden = FALSE)
    output$rds_design_only <- shiny::reactive(is.null(workflow_data$data_tbl) &&
        (isTRUE(workflow_data$session_norm_tab$ruv_inputs$from_rds) || isTRUE(workflow_data$rds_session_loaded)))
    shiny::outputOptions(output, "rds_design_only", suspendWhenHidden = FALSE)
    output$design_matrix_exists <- shiny::reactive({
        !is.null(workflow_data$design_matrix)
    })
    shiny::outputOptions(output, "design_matrix_exists", suspendWhenHidden = FALSE)

    # "Undo changes since the last save" in the builder reads the saved design from here.
    session$userData[[paste0("omics_design_saved_", config$shell$omic_type)]] <- function() {
        omicsDesignSavedState(workflow_data)
    }
    builder_results <- plugins$builder(workflow_data, config, design_imported)
    # G3-10: the builder's sentence on technical replicates, for the project's route (only proteomics' builder shows it).
    if (identical(config$shell$omic_type, "proteomics")) output[["builder-technical_use_note"]] <- shiny::renderUI({
        workflow_data$state_update_trigger
        workflow_data$processing_log
        shiny::helpText(protDesignTechnicalUseText(tryCatch(workflow_data$state_manager$workflow_type, error = function(e) NULL)))
    })
    # A later import that was refused or cancelled put the earlier one back: the builder takes its design again. Under a
    # state owner the builder keeps its own page for the same table, with what is assigned and not yet saved, so the
    # saved design is not put over it.
    shiny::observeEvent(workflow_data$import_restored, {
        if (!is.null(workflow_data$design_matrix) && !inherits(workflow_data$state_manager, "DIAStateAdapter")) {
            signalOmicsDesignImported(design_imported, workflow_data, readOmicsDesignGroupOrder(experiment_paths$source_dir))
        }
    }, ignoreInit = TRUE)
    registerOmicsDesignControlList(input, output, session, workflow_data, config)
    plugins$commit(omicsDesignResultsWithControlList(builder_results, input), workflow_data, experiment_paths, session,
        qc_trigger, config)
    plugins$previews(output, workflow_data, config)
    invisible(builder_results)
}

#' KIT-312 (section C). The builder's saved result with the box's list as it stands when the result is saved
#' (`ruv_control_list`, the distinct identifiers; empty when the box is empty). The commit reads it from the result.
#' @noRd
omicsDesignResultsWithControlList <- function(builderResults, input) {
    withList <- shiny::reactive({
        results <- builderResults()
        if (is.null(results)) return(NULL)
        results$ruv_control_list <- omicNormParseControlList(shiny::isolate(input$ruv_control_list))
        results
    })
    # proteomics' holder names the saved table by a reference the commit's trigger reads without resolving it (KIT-082)
    attr(withList, "dia_reference") <- attr(builderResults, "dia_reference", exact = TRUE)
    withList
}

#' KIT-312 (section C). The box's count line (VAL-526's), and the box shows the list the bus holds when the bus changes
#' (a saved design, a reopened session).
#' @noRd
registerOmicsDesignControlList <- function(input, output, session, workflow_data, config) {
    texts <- omicGuiRuvTexts(omicsDesignControlListFeatures(config$shell$omic_type))
    output$ruv_control_list_count <- shiny::renderUI(omicNormControlListCountTag(input$ruv_control_list, texts))
    shiny::observe(shiny::updateTextAreaInput(session, "ruv_control_list",
        value = paste(workflow_data$ruv_control_list, collapse = "\n")))
    invisible(NULL)
}

#' The saved design as "Undo changes since the last save" reads it, with its rename record and the current mapping.
#' @noRd
omicsDesignSavedState <- function(workflow_data) {
    shiny::isolate(list(design_matrix = workflow_data$design_matrix, contrasts_tbl = workflow_data$contrasts_tbl,
        config_list = workflow_data$config_list, record = workflow_data$design_renames,
        mapping = workflow_data$column_mapping, data = workflow_data$data_cln))
}

#' The saved design the builder starts from: its runs as the current data names them (M3). NULL, and said, when the
#' saved names cannot be matched to the samples.
#' @noRd
omicsDesignPrefillDesign <- function(workflow_data, notify = shiny::showNotification) {
    design <- workflow_data$design_matrix
    shown <- omicsDesignSavedOnTables(design, workflow_data$design_renames, workflow_data$column_mapping)
    if (is.null(shown) && !is.null(design)) {
        notify(paste("The saved design was not filled in:",
            omicsDesignNoRecordText(isTRUE(workflow_data$design_renames$unreadable)),
            "Assign the groups again."),
            id = "design_not_filled", type = "warning", duration = NULL)
    }
    shown
}

#' The design tab's plugins by its configuration: the import plugin (`design_import$plugin`), the
#' builder (`data_adapter`), the commit's observer (`commit`) and the previews. Proteomics'
#' (`proteomics`, `dia_long`, `prot_hook`) are `protDesignServerPlugins()`'.
#' @return A list of functions: `import(input, output, session, workflow_data, experiment_paths,
#'   volumes, qc_trigger, config, design_imported)`, `builder(workflow_data, config, design_imported)` (the results
#'   reactiveVal; `design_imported` is the frame's import signal, KIT-368),
#'   `commit(builder_results, workflow_data, experiment_paths, session, qc_trigger, config)` and
#'   `previews(output, workflow_data, config)`.
#' @noRd
omicsDesignServerPlugins <- function(config) {
    proteomics <- protDesignServerPlugins()
    list(
        import = omicsDesignImportPluginServer(config),
        builder = switch(config$design$data_adapter,
            wide_assay_list = function(workflow_data, config, design_imported = NULL) {
                # KIT-075: the tables are read per use and never cached (a function, not a reactive).
                mod_omic_design_builder_server("builder",
                    data_tbl = function() getWorkflowOmicsBusTables(workflow_data, "data_tbl"),
                    config_list = shiny::reactive(workflow_data$config_list),
                    column_mapping = shiny::reactive(workflow_data$column_mapping),
                    existing_design_matrix = shiny::reactive(omicsDesignPrefillDesign(workflow_data)),
                    existing_contrasts = shiny::reactive(if (!is.null(omicsDesignPrefillDesign(workflow_data,
                        function(...) NULL))) workflow_data$contrasts_tbl),
                    state_owner = function() shiny::isolate(workflow_data$state_manager), config = config,
                    design_imported = design_imported,
                    existing_group_order = function() omicsDesignRecordedGroupOrder(workflow_data))
            },
            # The DIA table's provider, read by reference (KIT-075/082).
            dia_long = proteomics$builder),
        commit = switch(config$design$commit,
            shared = function(builder_results, workflow_data, experiment_paths, session, qc_trigger, config) {
                shiny::observeEvent(builder_results(), {
                    results <- builder_results()
                    shiny::req(results)
                    # KIT-351 (D1): an error in the commit is shown and logged; it does not end the session.
                    runOmicsDesignGuardedSave(function() {
                        runOmicsDesignCommit(results, workflow_data, experiment_paths, qc_trigger, config)
                    })
                }, ignoreNULL = TRUE)
            },
            # Proteomics' own commit, on the result's reference (KIT-075/082).
            prot_hook = proteomics$commit),
        previews = registerOmicsDesignPreviewOutputs)
}

#' The saved-results previews: the design, the contrasts and (when configured) the assays.
#' @noRd
registerOmicsDesignPreviewOutputs <- function(output, workflowData, config) {
    output$design_matrix_preview <- DT::renderDT({
        shiny::req(workflowData$design_matrix)
        workflowData$design_matrix
    }, options = list(pageLength = 5, scrollX = TRUE))
    output$contrasts_preview <- DT::renderDT({
        shiny::req(workflowData$contrasts_tbl)
        workflowData$contrasts_tbl
    }, options = list(pageLength = 5, scrollX = TRUE))
    if (isTRUE(config$design$preview_assays)) {
        output$assays_preview <- shiny::renderText({
            shiny::req(workflowData$data_tbl)
            # KIT-075: read for this render.
            paste("Included assays:", paste(names(getWorkflowOmicsBusTables(workflowData, "data_tbl")), collapse = ", "))
        })
    }
    invisible(output)
}

# ------------------------------------------------------------------------------------------------
# The commit's GUI side.
# ------------------------------------------------------------------------------------------------

#' The modal shown while a design is committed.
#' @noRd
omicsDesignProcessingModal <- function() {
    shiny::modalDialog(title = "Processing Design Matrix",
        shiny::div(style = "text-align: center; padding: 20px;", shiny::icon("spinner", class = "fa-spin fa-3x"),
            shiny::br(), shiny::br(), shiny::p("Saving design matrix and preparing data...")),
        footer = NULL, easyClose = FALSE)
}

#' A failed save, as today: logged, the modal removed, then the error notification.
#' @noRd
omicsDesignSaveFailed <- function(message, cond = NULL, stored = FALSE) {
    # KIT-351 (K351-10): the one plain text is shown; the message, class and call are in the log.
    if (is.null(cond)) cond <- simpleError(message)
    logOmicsDesignSaveError(cond)
    shiny::removeModal()
    showOmicsDesignRefusal(if (!is.null(cond$files_not_restored)) omicsDesignFilesMismatchText(cond$files_not_restored)
        else if (stored) omicsDesignAfterSaveFailureText() else omicsDesignSaveFailureText(cond))
    invisible(NULL)
}

#' Commit a builder result with the GUI around it: the processing modal, the core commit
#' (`commitOmicsDesign()`), then the QC trigger, the design tab complete and the success
#' notification. A refusal (`omics_design_refused`) shows its text; a failure after the bus write
#' (`omics_design_save_failed`) shows "Error saving design matrix results: <message>". Both remove
#' the modal and leave the QC trigger and the tab status alone. Proteomics' commit (`prot_hook`) is
#' its own, as today: `runProtDesignBuilderObserverShell` (the bus, `runProtDesignBuilderSaveFlow`,
#' the UniProt post-step, the DIA reclamation).
#' @param results The builder's result.
#' @param workflowData The workflow bus.
#' @param experimentPaths The project paths (`source_dir`).
#' @param qcTrigger Optional QC trigger.
#' @param config An omic GUI configuration with its design function fields.
#' @param session The design tab's session (proteomics' UniProt progress messages).
#' @param onCommitted Optional function called after the design is committed, whether at once or after the user
#'   confirmed it over later steps (KIT-368: the import's signal). Not used by proteomics' commit.
#' @param onKept Given by an import: called with what it took over when the design and data are the ones held
#'   (`finishOmicsImportUnchanged()`). Not used by proteomics' commit.
#' @return NULL, invisibly (proteomics: its save flow's result).
#' @noRd
runOmicsDesignCommit <- function(results, workflowData, experimentPaths, qcTrigger, config,
                                 session = shiny::getDefaultReactiveDomain(), onCommitted = NULL, onKept = NULL) {
    if (identical(config$design$commit, "prot_hook")) {
        return(runProtDesignBuilderObserverShell(results, workflowData, experimentPaths, session, qcTrigger))
    }
    # KIT-247 (VAL-239, OD-1 (D)): compared before the bus is hydrated; a changed design over later steps asks first.
    manager <- workflowData$state_manager
    stateName <- config$design$state_name
    verdict <- compareOmicsDesignResult(manager, c(list(design_matrix = results$design_matrix, data = results$data_cln),
        results[intersect("ruv_control_list", names(results))]), stateName, omicsDesignCompared(manager, workflowData))
    # KIT-277 (stage 1): a formula-only change asks (not transcriptomics, whose analysis does not use it) and is carried
    # through on Save.
    formula <- if (identical(verdict, "unchanged")) omicsDesignFormulaChange(manager, workflowData, results$config_list)
    if (!is.null(formula) && refuseOmicsDesignFormula(results$design_matrix, results$config_list,
            omicsDesignRules(config$shell$omic_type)$label)) {
        return(invisible(NULL))
    }
    asks <- !is.null(formula) && !identical(config$shell$omic_type, "transcriptomics")
    runOmicsDesignResaveGate(session, verdict, length(omicsDesignLaterStates(manager, stateName)) > 0L,
        commit = function(cut) {
            done <- runOmicsDesignCommitNow(results, workflowData, experimentPaths, qcTrigger, config, cut)
            if (isTRUE(done) && is.function(onCommitted)) onCommitted()
            invisible(done)
        },
        unchanged = function() {
            written <- results
            written$data_cln <- resolveWorkflowOwnedValue(results$data_cln, manager)
            written$omic_type <- config$shell$omic_type
            write <- function(said = list(NULL, NULL)) tryCatch({
                writeOmicsDesignArtifacts(experimentPaths$source_dir, written, workflowData$column_mapping,
                    results$config_list)
                TRUE
            }, error = function(e) {
                notifyOmicsDesignNotWritten(e, said[[1L]], said[[2L]])
                FALSE
            })
            apply <- function(notify = shiny::showNotification) runOmicsDesignUnchangedSave(workflowData,
                list(contrasts_tbl = results$contrasts_tbl, config_list = results$config_list), config, formula,
                notify = notify)
            if (is.function(onKept)) {
                finishOmicsImportUnchanged(workflowData, results$contrasts_tbl, formula, config$shell$omic_type,
                    apply, onKept, write)
            } else {
                write()
                apply()
            }
            showOmicsImportedComparisonNote(results$comparison_note)
        }, limited = if (asks) list(formula = formula) else character())
    invisible(NULL)
}

#' The commit itself (KIT-247: `runOmicsDesignCommit` decides first); `cut` sets the previous design's later states
#' aside after the commit (`cutOmicsDesignHistory`, `completeOmicsDesignCut`). Returns TRUE, invisibly, once the design is
#' committed (KIT-368), NULL when the commit was refused or failed.
#' @noRd
runOmicsDesignCommitNow <- function(results, workflowData, experimentPaths, qcTrigger, config, cut = FALSE) {
    shiny::showModal(omicsDesignProcessingModal())
    committed <- tryCatch(commitOmicsDesign(workflowData, results, experimentPaths$source_dir, config),
        omics_design_refused = function(e) {
            logger::log_error(e$message)
            showOmicsDesignRefusal(omicsDesignRefusedText(e$message))
            shiny::removeModal()
            NULL
        },
        omics_design_save_failed = function(e) omicsDesignSaveFailed(e$message, e),
        # KIT-351 (D1, D2): any other error removes the modal and shows the plain text; the session stays alive.
        error = function(e) {
            if (inherits(e, c("shiny.silent.error", "validation"))) stop(e)
            omicsDesignSaveFailed(conditionMessage(e), e)
        })
    if (is.null(committed)) return(invisible(NULL))
    # From here the design is stored: a failure says so.
    tryCatch({
        rememberOmicsDesignCommit(workflowData$state_manager, workflowData$design_matrix, workflowData$data_cln,
            workflowData$config_list, workflowData$ruv_control_list)
        didCut <- isTRUE(cut) && cutOmicsDesignHistory(workflowData$state_manager, config$design$state_name)
        if (!is.null(qcTrigger)) qcTrigger(TRUE)
        status <- workflowData$tab_status
        status$design_matrix <- "complete"
        workflowData$tab_status <- status
        shiny::removeModal()
        shiny::showNotification(omicsDesignSavedMessage(results$design_matrix, results$contrasts_tbl),
            type = "message", duration = 15)
        roleNote <- omicsSavedSampleRoleNote(results$design_matrix, results$config_list, config$shell$omic_type) # VAL-1253: once it is saved
        if (!is.null(roleNote)) shiny::showNotification(roleNote, type = "warning", duration = NULL)
        if (didCut) completeOmicsDesignCut(workflowData, config$shell$omic_type, experimentPaths)
        # KIT-128: transcriptomics sums technical replicates per biological unit at this step (trxDesignObject).
        summed <- if (methods::.hasSlot(committed$object, "args")) committed$object@args$technical_replicates_summed
        if (length(summed)) {
            shiny::showNotification(sprintf("Technical replicates: %d runs summed into %d samples.",
                length(unlist(summed)), length(summed)), type = "message", duration = NULL)
        }
    }, error = function(e) omicsDesignSaveFailed(e$message, e, stored = TRUE))
    invisible(TRUE)
}

# ------------------------------------------------------------------------------------------------
# The import-existing-design plugin.
# ------------------------------------------------------------------------------------------------

#' The import plugin's server by `design$design_import$plugin`: `feature_table` (lipid, metab) or
#' `proteomics` (its own panel with the FASTA and organism sidecars, `protDesignServerPlugins()`;
#' in test mode its `import_dir_path` renders "" until a path is typed, `import_dir_path = "empty"`).
#' A wide-table omic without an import (trx) registers the feature-table plugin too, as today's
#' lipid tab did under a profile (its `import_dir_path` output is recorded by the entry oracles);
#' with no button it cannot be reached.
#' @return A function `(input, output, session, workflow_data, experiment_paths, volumes,
#'   qc_trigger, config)`.
#' @noRd
omicsDesignImportPluginServer <- function(config) {
    plugin <- config$design$design_import$plugin
    if (is.null(plugin) && identical(config$design$data_adapter, "wide_assay_list")) plugin <- "feature_table"
    switch(plugin %||% "none",
        feature_table = registerOmicsDesignFeatureImport,
        proteomics = protDesignServerPlugins()$import,
        cli::cli_abort("the {.val {plugin}} design import plugin is unknown.", class = "omic_gui_config_invalid"))
}

#' The import's volumes: the given ones (or the system's, with the user's home folder first, KIT-380), with the
#' project's base directory first when it exists.
#' @noRd
omicsDesignImportVolumes <- function(volumes, experimentPaths) {
    baseVolumes <- if (is.function(volumes)) volumes() else if (is.null(volumes)) chooserVolumesWithHome(logTimedDriveListing("omicsDesignImportVolumes", shinyFiles::getVolumes()())) else volumes
    baseDir <- experimentPaths$base_dir
    if (is.null(baseDir) || !dir.exists(baseDir)) return(baseVolumes)
    logger::log_info(paste("Added base_dir to volumes:", baseDir))
    c("Project Base Dir" = baseDir, baseVolumes)
}

#' The import modal: the directory chooser (a text input in test mode) and the confirm button, with
#' the omic's test ids.
#' @noRd
buildOmicsDesignImportModal <- function(ns, config, testMode = is_test_mode(), dirValue = "") {
    design <- config$design
    dirChooser <- if (testMode) {
        omicsDesignTestid(shiny::textInput(ns("import_dir"), "Import Directory Path:", value = ""), design, "import_dir")
    } else {
        # KIT-380 (DRAFT): a box beside the button takes a typed or pasted folder path.
        shiny::tagList(
            shinyFiles::shinyDirButton(ns("import_dir"), "Select Folder", "Choose a directory"),
            chooserPathInput(ns, "import_dir_typed", dirValue))
    }
    shiny::modalDialog(title = "Import Existing Design Matrix",
        # KIT-342 (M23): one statement of the required files (the import needs the first three); DRAFT wording.
        shiny::p("Choose the folder with your design file (design_matrix.tab, or another design*.tab file you will then pick); contrast_strings.tab is optional. The design is applied to the data you have already imported. A folder saved earlier by MultiScholaR, with assay_manifest.txt and the data_cln_*.tab files, is restored as it was saved."),
        dirChooser,
        shiny::verbatimTextOutput(ns("import_dir_path"), placeholder = TRUE),
        footer = shiny::tagList(shiny::modalButton("Cancel"), omicsDesignTestid(
            shiny::actionButton(ns("confirm_import"), "Import", class = "btn-primary"), design, "import_confirm")))
}

#' The feature-table import plugin's server: the volumes and directory chooser (shinyFiles; the
#' path as typed in test mode), the modal, the chosen path and the confirmation.
#' @noRd
registerOmicsDesignFeatureImport <- function(input, output, session, workflow_data, experiment_paths, volumes,
                                             qc_trigger, config, design_imported = NULL) {
    testMode <- is_test_mode()
    resolvedVolumes <- shiny::isolate(omicsDesignImportVolumes(volumes, experiment_paths))
    if (!testMode) shinyFiles::shinyDirChoose(input, "import_dir", roots = resolvedVolumes, session = session, allowDirCreate = FALSE)
    parseDir <- if (testMode) function(roots, selection) selection else shinyFiles::parseDirPath
    # KIT-380: the folder is the path box's; Browse fills the box and sets the same state.
    dirState <- list(path = shiny::reactiveVal(NULL), seen = new.env(parent = emptyenv()))
    syncTypedDir <- function() {
        syncChooserTypedPath(input$import_dir_typed, dirState$seen, dirState$path, dirState$path, "dir", NULL,
            session, "import_dir_typed")
    }
    importDir <- function() {
        if (testMode) return(parseDir(resolvedVolumes, input$import_dir))
        chosen <- dirState$path()
        if (is.null(chosen) && !is.null(input$import_dir)) chosen <- parseDir(resolvedVolumes, input$import_dir)
        chosen
    }
    if (!testMode) {
        shiny::observeEvent(input$import_dir, {
            picked <- parseDir(resolvedVolumes, input$import_dir)
            if (length(picked) == 1L && nzchar(picked)) {
                dirState$path(as.character(picked))
                shiny::updateTextInput(session, "import_dir_typed", value = as.character(picked))
            }
        })
        shiny::observeEvent(input$import_dir_typed, syncTypedDir())
    }
    shiny::observeEvent(input$show_import_modal, {
        shiny::showModal(buildOmicsDesignImportModal(session$ns, config, testMode, dirValue = dirState$path() %||% ""))
    })
    shiny::observeEvent(list(input$import_dir, input$import_dir_typed), clearOmicsDesignNoFolder(session),
        ignoreInit = TRUE)
    output$import_dir_path <- shiny::renderText({
        if (testMode) shiny::req(input$import_dir) else shiny::req(importDir())
        importDir()
    })
    askBeforeForeign <- installForeignDesignGuard(input, session, workflow_data, experiment_paths) # G1-07
    shiny::observeEvent(input$confirm_import, {
        if (workflowPressRefused(session)) return(invisible(NULL))
        # KIT-380: the box's text is read when Import is clicked, so a path pasted in the same moment is the one used.
        if (!testMode && !isTRUE(syncTypedDir())) return(invisible(NULL))
        importPath <- if (testMode) input$import_dir else importDir()
        if (length(importPath) == 0L || identical(importPath, "")) return(showOmicsDesignNoFolder(session))
        if (testMode) importPath <- importDir()
        shiny::req(importPath)
        askBeforeForeign(importPath, function() runOmicsDesignImport(workflow_data, experiment_paths, importPath, qc_trigger,
            config, designImported = design_imported))
    })
    registerOmicsDesignFileChoice(input, session, workflow_data, experiment_paths, qc_trigger, config, design_imported)
    invisible(NULL)
}

#' KIT-350. A design file applied to the data already imported in this session, for every omic: the design file (the
#' one the user chose when there is no design_matrix.tab or there are several design*.tab files), the file's design as the
#' builder's save result (`buildOmicsDesignOnlyResults`), then the design builder's own commit (proteomics:
#' `runProtDesignBuilderObserverShell`; the others: `runOmicsDesignCommit`). The committed state, the project files and
#' the later-states question are the builder Save's. A refusal is shown in plain words and nothing is changed.
#' @param designFileName The design file's name in the folder, when chosen; NULL asks when it is not obvious.
#' @param designImported The frame's import signal (KIT-368), set after the design is committed so that the builder
#'   adopts it; NULL signals nothing.
#' @return A list, invisibly: `ok`, `stage` ("data", "pick", "choose", "refused" or "commit") and, when not ok,
#'   `errorMessage` (`candidates` at "choose").
#' @noRd
runOmicsDesignOnlyImport <- function(workflowData, experimentPaths, importPath, qcTrigger, config,
                                     session = shiny::getDefaultReactiveDomain(), designFileName = NULL,
                                     designImported = NULL) {
    refuse <- function(stage, message) {
        logger::log_error(message)
        shiny::removeNotification("importing_design")
        shiny::showNotification(message, type = "error", duration = 15)
        invisible(list(ok = FALSE, stage = stage, errorMessage = message))
    }
    # R1-03: an error before the commit (reading the session's data, the file or the contrasts) is shown, as the resume
    # route shows it, and changes nothing; it never leaves the observer.
    hasData <- tryCatch(!is.null(omicsDesignSessionData(workflowData, config)), error = function(e) e)
    if (inherits(hasData, "error")) return(refuse("error", paste("Error during import:", conditionMessage(hasData))))
    if (!hasData) return(refuse("data", omicsDesignImportText("no_data")))
    picked <- omicsDesignImportPickFile(importPath, designFileName)
    if (!isTRUE(picked$ok)) return(refuse("pick", picked$message))
    if (isTRUE(picked$needs_choice)) {
        showOmicsDesignFileChoice(session, importPath, picked$candidates)
        return(invisible(list(ok = FALSE, stage = "choose", candidates = picked$candidates)))
    }
    shiny::showNotification("Importing design files...", id = "importing_design", duration = NULL)
    results <- tryCatch(buildOmicsDesignOnlyResults(workflowData, config, picked$file,
        file.path(importPath, "contrast_strings.tab")),
        omics_design_refused = function(e) e,
        error = function(e) structure(list(message = paste("Error during import:", conditionMessage(e))),
            class = c("simpleError", "error", "condition")))
    if (inherits(results, "error")) return(refuse("refused", conditionMessage(results)))
    shiny::removeNotification("importing_design")
    committed <- FALSE
    if (identical(config$design$commit, "prot_hook")) {
        recordDesign <- function(...) {
            saved <- runProtDesignBuilderSaveFlow(...)
            committed <<- isTRUE(saved)
            if (isTRUE(saved)) {
                tryCatch(recordDIAWorkflowInputs(workflowData$state_manager, c(design_file = picked$file)),
                    error = function(e) logger::log_warn(paste("Design file not recorded as an input:", conditionMessage(e))))
                # KIT-368: signalled by the commit itself, so an import that asked first (over later steps) signals
                # only after the user confirmed and the design was saved.
                signalOmicsDesignImported(designImported, workflowData, results$group_order)
                showOmicsImportedComparisonNote(results$comparison_note)
            }
            saved
        }
        runProtDesignBuilderObserverShell(results, workflowData, experimentPaths, session, qcTrigger,
            runBuilderSaveFlow = recordDesign,
            onKept = function(kept) signalOmicsDesignImported(designImported, workflowData, kept = kept))
    } else {
        # KIT-351 (D1): an error in the commit is shown and logged; it does not end the session.
        runOmicsDesignGuardedSave(function() {
            # KIT-368: the builder adopts the design once it is committed (after the user's answer when it asks first).
            runOmicsDesignCommit(results, workflowData, experimentPaths, qcTrigger, config, session,
                onCommitted = function() {
                    signalOmicsDesignImported(designImported, workflowData, results$group_order)
                    showOmicsImportedComparisonNote(results$comparison_note)
                },
                onKept = function(kept) signalOmicsDesignImported(designImported, workflowData, kept = kept))
        })
        # The commit reports through notifications; what it did is read from the committed state.
        committed <- tryCatch(!is.null(workflowData$state_manager$getState(config$design$state_name)) &&
            identical(as.character(shiny::isolate(workflowData$design_matrix)$Run), as.character(results$design_matrix$Run)),
            error = function(e) FALSE)
    }
    # KIT-359 (D11): which group order the import used.
    if (committed && !is.null(results$group_order_note)) shiny::showNotification(results$group_order_note, type = "message", duration = 15)
    invisible(list(ok = committed, stage = "commit", design_file = picked$file))
}

#' What an import says about the names a comparisons file gave (`omicsImportedContrastLines`); stays until closed.
#' @noRd
showOmicsImportedComparisonNote <- function(note) {
    if (!is.null(note)) shiny::showNotification(note, type = "warning", duration = NULL)
}

#' KIT-350. The question when a folder has no design_matrix.tab, or several design files: which one is the design. The
#' folder travels in a hidden input; `registerOmicsDesignFileChoice` runs the import with the answer.
#' @noRd
showOmicsDesignFileChoice <- function(session, importPath, candidates) {
    ns <- session$ns
    shiny::showModal(shiny::modalDialog(title = "Which file is the design?",
        shiny::p("This folder has more than one design file, or none named design_matrix.tab. Choose the one to use."),
        shiny::selectInput(ns("design_file_choice"), "Design file:", choices = candidates),
        shiny::div(style = "display: none;", shiny::textInput(ns("design_choice_dir"), NULL, value = importPath)),
        footer = shiny::tagList(shiny::modalButton("Cancel"),
            shiny::actionButton(ns("confirm_design_file"), "Use this file", class = "btn-primary"))))
}

#' KIT-350. The answer to `showOmicsDesignFileChoice`: the design-only import with the chosen file. Registered by every
#' omic's import plugin.
#' @noRd
registerOmicsDesignFileChoice <- function(input, session, workflow_data, experiment_paths, qc_trigger, config,
                                          design_imported = NULL) {
    shiny::observeEvent(input$confirm_design_file, {
        if (workflowPressRefused(session)) return(invisible(NULL))
        shiny::req(input$design_choice_dir, input$design_file_choice)
        shiny::removeModal()
        runOmicsDesignOnlyImport(workflow_data, experiment_paths, input$design_choice_dir, qc_trigger, config, session,
            designFileName = input$design_file_choice, designImported = design_imported)
    })
    invisible(NULL)
}

#' A lipidomics or metabolomics folder that records no model formula leaves the project's own formula in place, and says
#' so. DRAFT wording.
#' @noRd
keepOmicsDesignFormula <- function(imported, importPath, workflowData, config) {
    if (identical(config$shell$omic_type, "transcriptomics") || !is.null(readOmicsDesignFolderFormula(importPath))) {
        return(imported)
    }
    own <- shiny::isolate(workflowData$config_list)$deAnalysisParameters$formula_string
    if (!omicsDesignScalarString(own) || !nzchar(trimws(own))) return(imported)
    imported$config_list <- setOmicsDesignFormula(imported$config_list, own)
    named <- tryCatch(all.vars(stats::as.formula(own)), error = function(e) character())
    absent <- setdiff(named, c(names(imported$design_matrix), "."))
    shiny::showNotification(if (length(absent)) sprintf(paste("The imported folder records no model formula, and this",
        "project's formula (%s) names %s, which its design file does not have. Change this project's formula on the",
        "Design page (Formula tab, for example ~ 0 + group), save, and import the folder again."), trimws(own),
        paste(sprintf("'%s'", absent), collapse = ", ")) else
        sprintf("The imported folder records no model formula; this project's formula (%s) is kept.", trimws(own)),
        type = if (length(absent)) "warning" else "message", duration = 15)
    imported
}

#' Import an exported design directory with the GUI around it (lipid's order): the modal closed,
#' the files checked (a missing one is today's error), the working notification, the core's read
#' and commit (`design_import$reader`, `commitOmicsDesignImport()`), the QC trigger, the design tab
#' complete and the success text; a failure is "Error during import: <message>". With
#' `design_import$check_files_first` (metab, P-11) the files are checked before the modal closes,
#' and a missing one leaves it open.
#' @param importPath The exported design directory.
#' @param designImported The frame's import signal (KIT-368), set after a committed import; NULL signals nothing.
#' @return NULL, invisibly.
#' @noRd
runOmicsDesignImport <- function(workflowData, experimentPaths, importPath, qcTrigger, config,
                                 session = shiny::getDefaultReactiveDomain(), designFileName = NULL,
                                 designImported = NULL) {
    importConfig <- config$design$design_import
    shiny::req(importConfig)
    checkFirst <- isTRUE(importConfig$check_files_first)
    if (!checkFirst) shiny::removeModal()
    check <- checkOmicsDesignImportFiles(importPath)
    # Another omic's folder is refused before anything in the open project changes (a dialog still open stays open).
    folder <- omicsDesignFolderOmicCheck(importPath, config$shell$omic_type)
    if (!is.null(folder$refusal)) {
        logger::log_error(folder$refusal)
        shiny::showNotification(folder$refusal, type = "error", duration = 15)
        return(invisible(NULL))
    }
    if (isTRUE(check$design_only)) {
        # KIT-350: a design file without saved analysis data is applied to the data imported in this session.
        # The dialog stays open when there is no data to apply it to, as it does for any other missing file.
        if (checkFirst && isTRUE(tryCatch(!is.null(omicsDesignSessionData(workflowData, config)),
            error = function(e) FALSE))) shiny::removeModal()
        return(runOmicsDesignOnlyImport(workflowData, experimentPaths, importPath, qcTrigger, config, session,
            designFileName, designImported))
    }
    if (!isTRUE(check$ok)) {
        logger::log_error(check$message)
        shiny::showNotification(check$message, type = "error", duration = 10)
        return(invisible(NULL))
    }
    if (checkFirst) shiny::removeModal()
    shiny::showNotification("Importing design files...", id = "importing_design", duration = NULL)
    failed <- function(e) {
        msg <- paste("Error during import:", e$message)
        logger::log_error(msg)
        shiny::showNotification(msg, type = "error", duration = 15)
        shiny::removeNotification("importing_design")
    }
    commit <- function(cut) tryCatch({
        # A commit that fails puts back the control list it dropped for the loaded session.
        lists <- shiny::isolate(list(bus = workflowData$ruv_control_list, loaded = workflowData$session_control_list))
        committed <- withCallingHandlers(commitOmicsDesignImport(workflowData, imported, experimentPaths$source_dir, config),
            error = function(e) {
                workflowData$ruv_control_list <- lists$bus
                workflowData$session_control_list <- lists$loaded
            })
        rememberOmicsDesignCommit(workflowData$state_manager, workflowData$design_matrix, workflowData$data_cln,
            workflowData$config_list, workflowData$ruv_control_list)
        didCut <- isTRUE(cut) && cutOmicsDesignHistory(workflowData$state_manager, config$design$state_name)
        if (!is.null(qcTrigger)) qcTrigger(TRUE)
        status <- workflowData$tab_status
        status$design_matrix <- "complete"
        workflowData$tab_status <- status
        endSessionFilledOptions(workflowData) # only a completed import: a failed one leaves the loaded options
        # KIT-368: the builder adopts the imported design, in the group order the import used (K359-5).
        signalOmicsDesignImported(designImported, workflowData, omicsDesignGroupOrder(imported$design_matrix,
            imported$group_order, used = is.function(config$design$group_levels))$levels)
        shiny::removeNotification("importing_design")
        shiny::showNotification(sprintf("Design imported successfully! Loaded %d assays with %d samples.",
            committed$n_assays, committed$n_samples), type = "message")
        # KIT-359 (D11): which group order the import used.
        shiny::showNotification(committed$group_order_note, type = "message", duration = 15)
        showOmicsImportedComparisonNote(imported$comparison_note)
        noteOmicsDesignOtherFolderData(importPath, experimentPaths$source_dir)
        if (didCut) completeOmicsDesignCut(workflowData, config$shell$omic_type, experimentPaths)
    }, error = failed)
    imported <- NULL
    tryCatch({
        imported <- importConfig$reader(importPath, config, experimentPaths$source_dir)
        imported <- keepOmicsDesignFormula(imported, importPath, workflowData, config)
        for (note in c(folder$note, imported$mapping_note)) {
            shiny::showNotification(note, type = "warning", duration = 30)
        }
        # KIT-247 (VAL-239, OD-1 (D)): compared before the bus is hydrated; a changed design over later steps asks first.
        manager <- workflowData$state_manager
        stateName <- config$design$state_name
        verdict <- compareOmicsDesignResult(manager, c(list(design_matrix = imported$design_matrix, data = imported$assay_list),
            if (!is.null(imported$ruv_control_list)) list(ruv_control_list = imported$ruv_control_list)),
            stateName, omicsDesignCompared(manager, workflowData))
        later <- length(omicsDesignLaterStates(manager, stateName)) > 0L
        # KIT-277 (stage 1): a formula-only change asks (not transcriptomics) and is carried through on Save.
        formula <- if (identical(verdict, "unchanged")) omicsDesignFormulaChange(manager, workflowData, imported$config_list)
        if (!is.null(formula) && refuseOmicsDesignFormula(imported$design_matrix, imported$config_list,
                omicsDesignRules(config$shell$omic_type)$label)) {
            shiny::removeNotification("importing_design")
            return(invisible(NULL))
        }
        asks <- !is.null(formula) && !identical(config$shell$omic_type, "transcriptomics")
        # AUDIT I01 (b): the working notice is closed before the question (Cancel then leaves nothing behind).
        if (later && (identical(verdict, "changed") || asks)) shiny::removeNotification("importing_design")
        runOmicsDesignResaveGate(session, verdict, later,
            commit = commit,
            unchanged = function() {
                shiny::removeNotification("importing_design")
                # The Design page lists what the import brought, so that a Save writes it; the rest of the page is kept.
                # Other comparisons with the same design and data are still this folder's design: they are written.
                finishOmicsImportUnchanged(workflowData, imported$contrasts_tbl, formula, config$shell$omic_type,
                    apply = function(notify) runOmicsDesignUnchangedSave(workflowData,
                        list(contrasts_tbl = imported$contrasts_tbl, config_list = imported$config_list), config,
                        formula, notify = notify),
                    tell = function(kept) signalOmicsDesignImported(designImported, workflowData, kept = kept),
                    write = function(said) !dir.exists(experimentPaths$source_dir) ||
                        writeOmicsImportedDesign(workflowData, imported, experimentPaths$source_dir, config,
                            notWritten = said))
                showOmicsImportedComparisonNote(imported$comparison_note)
            }, limited = if (asks) list(formula = formula) else character())
    }, error = function(e) {
        msg <- paste("Error during import:", e$message)
        logger::log_error(msg)
        shiny::showNotification(msg, type = "error", duration = 15)
        shiny::removeNotification("importing_design")
    })
    invisible(NULL)
}
