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

# KIT-106 W3 (D2, D3, D4, D7): the shared DA tab (kit-101 design 4.8), from lipid's DA module at 2269a45f
# (mod_lipid_da.R, mod_lipid_da_server.R and mod_lipid_da_{analysis,display,results,export,session}_helpers.R, deleted by
# W3) and trx's (mod_trx_da.R, deleted). `mod_omic_da_ui(id, config)` renders an omic's `da` group from the panel library
# (mod_omic_da_panels.R); `mod_omic_da_server(...)` holds the tab's reactive values (results and state names only:
# KIT-075, 078, 082) and registers the outputs and observers its views use (KIT-110 D3's precedent), in lipid's order.
# The run, the session load, the export and the interactive volcano call the core (utils_workflow_omics_da.R,
# utils_workflow_omics_actions.R): the managed function with the omic's runner, the in-process one without it. The
# interactive volcano is built on demand only (D3), as the binding's `<prefix>_volcano_page`. Functions a test mocks are
# called by name, or read from the configuration built when the server starts. The module frame keeps no locals (the
# testServer masking rule; test-omic-design-module.R). Recorded divergences: the tab returns its reactive values for
# every omic (D2; lipid's returned its outputs, which no caller read); the load's "[D66]" console trace and the export's
# two directory log lines are not written (console only). Recorded divergence from conventions/R-shiny.md: the managed
# runner or the in-process call in place of ExtendedTask is kept, under the existing-code scope rule of conventions/R.md.

#' The DA tab's UI: the layout of an omic's `da` group.
#' @param id The module id.
#' @param config The omic's `da` group (`omicGuiConfig(<omic>)$da`).
#' @return A tag list.
#' @noRd
mod_omic_da_ui <- function(id, config) {
    ns <- shiny::NS(id)
    shiny::tagList(omicDaActionBar(ns, config), omicDaRenderNode(ns, omicDaLayout(config)))
}

#' The DA tab's server.
#' @param id,workflow_data,experiment_paths,omic_type,experiment_label The tab's arguments, as `mod_lipid_da_server`'s.
#' @param config The omic's `da` group (`omicGuiConfig(<omic>)$da`); the binding is the configuration of `omic_type`.
#' @param selected_tab The shell's selected tab (proteomics' plugins, W5); not read for lipid, metab and trx.
#' @return The tab's reactive values.
#' @noRd
mod_omic_da_server <- function(id, workflow_data, experiment_paths, omic_type, experiment_label, config, selected_tab = NULL) {
    shiny::moduleServer(id, function(input, output, session) {
        if (!is.null(config$plugins)) {
            return(runOmicDaPluginServer(input, output, session, workflow_data, experiment_paths, omic_type, experiment_label,
                config, selected_tab))
        }
        runOmicDaServer(input, output, session, workflow_data, experiment_paths, omic_type, experiment_label, config)
    })
}

#' The tab's reactive values (mod_lipid_da.R:34-48 at 2269a45f): the results list without its source object, the state
#' the session load named, the contrasts and assays it restored and the heatmap's last drawing.
#' @noRd
omicDaTabState <- function() {
    withDaRunState(shiny::reactiveValues(da_results_list = NULL, contrasts_available = NULL, assays_available = NULL,
        analysis_complete = FALSE, current_state_name = NULL, formula_from_s4 = NULL, current_row_clusters = NULL,
        current_col_clusters = NULL, current_heatmap_plot = NULL))
}

#' Why the tab's last run left comparisons untested: a value the tab's page shows until its next run, held with the
#' session (not among the tab's returned values).
#' @noRd
omicDaNotTested <- function(session) {
    held <- omicDaNotTestedHeld(session)
    if (!is.null(held)) return(held)
    held <- shiny::reactiveVal(character())
    # a stand-in session without a namespace holds nothing: the reason is then said in the notice only
    if (is.function(tryCatch(session$ns, error = function(e) NULL))) session$userData[[session$ns("daNotTested")]] <- held
    held
}

#' The value `omicDaNotTested` made for this session, or NULL.
#' @noRd
omicDaNotTestedHeld <- function(session) {
    tryCatch(session$userData[[session$ns("daNotTested")]], error = function(e) NULL)
}

#' Forget the last run's reasons, on the page and in the notice.
#' @noRd
omicDaForgetNotTested <- function(session) {
    held <- omicDaNotTestedHeld(session)
    if (is.null(held) || !length(shiny::isolate(held()))) return(invisible(NULL))
    shiny::removeNotification("da_not_tested")
    held(character())
}

#' The DA tab's lines of the factor-tied-to-groups warning (KIT-129 fifth pass item 5): from the analysis record of the
#' head, the last RUV step's recorded check (classic proteomics `normalization-ruv`, transcriptomics `trx_ruvs`; per
#' assay in lipid/metab), one line per flagged check in the panel's words (`omicNormRuvAssociationText`). Nothing with
#' the gate off, without a session owner, or when the record cannot be built.
#' @param manager The bus's state manager.
#' @param omic The tab's omic, for the gate's default.
#' @return A character vector.
#' @noRd
omicDaRuvAssociationLines <- function(manager, omic = NULL) {
    if (!omicGuiRuvDesignEnabled(omic) || !inherits(manager, "DIAStateAdapter")) return(character())
    record <- tryCatch(buildWorkflowAnalysisRecord(manager), error = function(error) NULL)
    steps <- Filter(function(step) isTRUE(step$operation %in% c("normalization-ruv", "protein_ruv_covariates", "lipid_ruv", "metab_ruv", "trx_ruvs")), record$steps)
    if (!length(steps)) return(character())
    outcomes <- steps[[length(steps)]]$outcomes
    texts <- omicGuiRuvTexts("features")
    flagged <- function(check) if (ruvAssociationIsAssociated(check$ruv_group_association_outcome, check$ruv_group_association,
        check$ruv_group_association_reference)) omicNormRuvAssociationText(check, texts)
    # KIT-313: the joint check of the factors against the groups, where it warned (the design first_pass_nulls only)
    joint <- function(check) if (isTRUE(check$ruv_design_correlation_outcome %in% c("warning", "refusal"))) omicNormRuvDesignCorrelationText(check)
    joint_single <- joint(outcomes[ruvDesignCorrelationFieldNames()])
    single <- c(flagged(outcomes[ruvGroupAssociationRecordFields]), joint_single)
    if (!is.null(single)) return(single)
    per_assay <- outcomes$ruv_group_association_outcome_per_assay
    lines <- lapply(names(per_assay), function(assay) {
        check <- lapply(stats::setNames(paste0(ruvGroupAssociationRecordFields, "_per_assay"), ruvGroupAssociationRecordFields),
            function(field) outcomes[[field]][[assay]])
        words <- c(flagged(check), joint(lapply(stats::setNames(paste0(ruvDesignCorrelationFieldNames(), "_per_assay"),
            ruvDesignCorrelationFieldNames()), function(field) outcomes[[field]][[assay]])))
        if (!is.null(words)) paste(texts[["result_assay"]], assay, "-", words)
    })
    unlist(lines, use.names = FALSE) %||% character()
}

#' The DA tab's warning block, or NULL without a line.
#' @noRd
omicDaRuvAssociationTags <- function(lines) {
    if (!length(lines)) return(NULL)
    shiny::tags$div(class = "ruv-design-warning", role = "alert", lapply(lines, function(line) shiny::tags$p(shiny::tags$strong(line))))
}

#' The line for a configuration formula that names columns the fitted model does not use, or none. DRAFT wording.
#' @param configList The configuration. @param fitted The formula fitted, or NULL before the normalisation has made
#' it: the columns other than the groups and the batch are then named.
#' @noRd
omicDaUnusedColumnsLine <- function(configList, fitted) {
    before <- is.null(fitted)
    if (before) fitted <- "~ 0 + group + batch"
    named <- tryCatch(all.vars(stats::as.formula(resolveOmicsDesignFormula(configList))), error = function(e) character())
    unused <- setdiff(named, all.vars(stats::as.formula(fitted)))
    if (!length(unused)) return(character())
    sprintf(paste("The model formula in the project's configuration also names %s. This analysis does not use %s:",
        "%s."), paste(sprintf("'%s'", unused), collapse = ", "), if (length(unused) > 1L) "them" else "it",
        if (before) "it builds its own model from the normalisation" else "it fits the model shown under Model")
}

#' The two warnings above the run button, for every omic that shows the differential analysis page.
#' KIT-129 fifth pass item 5 (ticket section 3 (3)): the warning of the run that feeds the test when its check flagged a
#' factor, read from the recorded outcome; nothing with the gate off. KIT-331 (VAL-810): the residual degrees of freedom
#' of the run, in an ungated slot (a formula with covariates has a df without any RUV); warning 2 inside it only with
#' the gate on.
#' @noRd
registerOmicDaPreRunWarnings <- function(output, workflowData, omicType, input = list(), notTested = function() character(),
    fitted = NULL) {
    if (omicGuiRuvDesignEnabled(omicType)) {
        output$ruv_association_warning <- shiny::renderUI({
            workflowData$state_update_trigger
            omicDaRuvAssociationTags(omicDaRuvAssociationLines(workflowData$state_manager, omicType))
        })
    }
    output$da_residual_df_lines <- shiny::renderUI({
        workflowData$state_update_trigger
        # VAL-1259: how each column of numbers in the formula will be used, before Run and on a newly opened project
        # An omic whose model is not the user's to write (`fitted`) is described by the model it fits, never by the
        # configuration's formula; the columns that formula names and the fit does not use are said before Run.
        formula <- if (is.null(fitted)) input$formula_string %||% resolveOmicsDesignFormula(workflowData$config_list) else
            fitted(workflowData$state_manager)
        planned <- daPlannedColumnUseLines(workflowData$design_matrix, formula)
        if (!is.null(fitted)) planned <- c(omicDaUnusedColumnsLine(workflowData$config_list, formula), planned)
        record <- omicDaResidualDfTags(workflowData$state_manager, omicType, said = planned)
        # VAL-1258: why the last run left a comparison untested stays on the page until the next run; said once
        refused <- notTested()
        refused <- refused[!vapply(refused, function(line) grepl(line, paste(as.character(record), collapse = ""), fixed = TRUE), NA)]
        if (!length(planned) && !length(refused)) return(record)
        # DRAFT wording: the two headings separate what the next run will do from what the last run did
        shiny::tagList(if (length(planned)) shiny::tags$div(class = "da-column-use", shiny::tags$p(shiny::tags$em("For the next run:")),
                lapply(planned, shiny::tags$p)),
            if (length(planned) && (length(refused) || !is.null(record))) shiny::tags$p(shiny::tags$em("From the last run:")),
            lapply(refused, function(line) {
                shiny::tags$p(class = "ruv-design-warning", role = "alert", shiny::tags$strong(line))
            }), record)
    })
    invisible(output)
}

#' The server's body: the observers and outputs in lipid's order (mod_lipid_da_server.R:9-126 at 2269a45f), each made
#' when the omic's group uses it: the model's output when the model is shown, the session load with its test id, the
#' save note, heatmap, cluster summary and Save Heatmap with the heatmap tab.
#' @noRd
runOmicDaServer <- function(input, output, session, workflowData, experimentPaths, omicType, experimentLabel, da) {
    tab <- omicDaTabState()
    onOmicAnalysisRestart(workflowData, function() restartOmicDaState(tab, session), da$status_key) # G1-07, G3-01
    binding <- omicGuiConfig(omicType)$binding$binding
    registerOmicDaTextOutputs(output, workflowData, tab, da, binding, input)
    registerOmicDaPage(session, output, input, tab, workflowData, da, binding)
    if ("load_session" %in% names(da$testids)) {
        registerOmicDaSessionLoad(input, session, workflowData, tab, experimentPaths, da, binding, experimentLabel)
    }
    shiny::observeEvent(input$run_da_analysis, runOmicDaAnalysis(input, session, workflowData, tab, experimentPaths, da, binding))
    registerOmicDaPreRunWarnings(output, workflowData, omicType, input, omicDaNotTested(session), da$model$fitted)
    # KIT-407 (VAL-925): the notice on the default test for a contrast whose smaller group is large; per contrast, with the selector.
    if (isTRUE(da$test_choice)) {
        output$da_test_notice <- shiny::renderUI({
            workflowData$state_update_trigger
            trxDaTestNoticeTags(workflowData, daTestMethod(input$da_test))
        })
        registerOmicDaTestRecommendation(input, session, workflowData)
    }
    if (isTRUE(da$views$heatmap$save_note)) {
        output$heatmap_manual_save_warning <- shiny::renderUI(omicDaHeatmapSaveNote(tab$analysis_complete))
    }
    registerOmicDaVolcanoGlimmaOutput(output, input, tab, workflowData, experimentPaths, da, binding)
    registerOmicDaVolcanoStaticOutput(output, input, tab, da, workflowData)
    if ("heatmap" %in% names(da$tabs)) {
        registerOmicDaHeatmapPlotOutput(output, input, tab, workflowData, da, binding)
        output$cluster_summary <- shiny::renderPrint({
            shiny::req(input$heatmap_tree_cut_method != "none")
            cat(omicDaClusterSummaryText(tab$current_row_clusters, da$nouns[["cluster"]]))
        })
        shiny::observeEvent(input$save_heatmap, saveOmicDaHeatmap(input, tab, experimentPaths, da))
    }
    registerOmicDaTableOutputs(output, input, tab, da, binding)
    registerOmicDaSessionReset(input, session, workflowData, tab)
    # KIT-212 (VAL-172 (4); E-8): the tab follows the head, as proteomics' does.
    shiny::observeEvent(workflowData$state_update_trigger, omicDaFollowHead(workflowData, tab, da))
    # KIT-277 (R01): a formula-only design Save sets the box of a tab whose box is its own.
    if (isTRUE(da$model$editable)) registerOmicDaDesignFormula(session, workflowData)
    invisible(tab)
}

#' At new data, what a session load filled into the tab's boxes goes back to the page's defaults. A formula the
#' configuration holds (a design folder's own) is put in the box instead: the reset answers last and would replace it.
#' @noRd
registerOmicDaSessionReset <- function(input, session, workflowData, tab) {
    trackSessionFilled(input, tab)
    onBrowserCaughtUp(input, session, function() workflowData$new_data_at, "new_data_caught_up", function() {
        filled <- tab$session_filled
        configured <- shiny::isolate(workflowData$config_list)[["deAnalysisParameters"]][["formula_string"]]
        if (!is.null(filled$formula_string) && omicsDesignScalarString(configured)) {
            shiny::updateTextAreaInput(session, "formula_string", value = configured)
            filled$formula_string <- NULL
        }
        resetSessionFilledInputs(input, filled)
        tab$session_filled <- NULL
        tab$formula_from_s4 <- NULL
    })
}

#' KIT-426 (VAL-958): pre-selects the test the design recommends, until the user chooses one. On every trigger of the head or the
#' contrasts the recommendation is computed (the head is read without reactivity) and `updateSelectInput` is sent only when it
#' differs from the selector's value and the user has not chosen. A change of `input$da_test` that the observer did not send itself
#' is the user's choice (the echo of its own update is not, nor is the first value the browser reports); the choice holds for the
#' bound project and is reset when the project's state owner changes. Nothing is restored from a record: a project that already
#' holds a DA run when it is bound is not pre-selected, so that the selector never shows the recommendation in place of the test of
#' the run (the user selects the test again to run it again).
#' @noRd
registerOmicDaTestRecommendation <- function(input, session, workflowData) {
    state <- new.env(parent = emptyenv())
    state$manager <- NULL
    state$chosen <- FALSE
    state$user <- FALSE
    state$loaded <- NULL
    state$sent <- NULL
    state$seen <- FALSE
    shiny::observeEvent(input$da_test, {
        value <- input$da_test
        # The test a loaded session put back (VAL-1254) is the saved run's, not a choice of the user's.
        restored <- shiny::isolate(workflowData$session_da_test)
        if (!is.null(restored)) {
            workflowData$session_da_test <- NULL
            if (identical(value, restored)) {
                state$chosen <- TRUE
                state$loaded_test <- restored
                return(invisible(NULL))
            }
        }
        if (!state$seen) {
            state$seen <- TRUE
            if (identical(value, state$sent)) state$sent <- NULL
            return(invisible(NULL))
        }
        if (!is.null(state$sent) && identical(value, state$sent)) {
            state$sent <- NULL
            return(invisible(NULL))
        }
        state$chosen <- TRUE
        state$user <- TRUE
    }, ignoreNULL = TRUE, ignoreInit = FALSE)
    shiny::observe({
        workflowData$state_update_trigger
        workflowData$contrasts_tbl
        manager <- shiny::isolate(workflowData$state_manager)
        if (!identical(manager, state$manager)) {
            state$manager <- manager
            # A test the user chose survives a session load; another project starts afresh.
            loaded <- shiny::isolate(workflowData$native_session_restored)
            state$user <- state$user && !identical(loaded, state$loaded)
            state$loaded <- loaded
            state$chosen <- state$user || trxDaRunRecorded(manager)
            state$sent <- NULL
        }
        if (isTRUE(state$chosen)) return(invisible(NULL))
        recommended <- shiny::isolate(trxDaRecommendation(workflowData))
        if (is.null(recommended)) return(invisible(NULL))
        if (identical(recommended$test, daTestMethod(shiny::isolate(input$da_test)))) return(invisible(NULL))
        state$sent <- recommended$test
        shiny::updateSelectInput(session, "da_test", selected = recommended$test)
    })
    # A test a loaded session put back goes with its data: the default again, and the recommendation follows.
    onBrowserCaughtUp(input, session, function() workflowData$new_data_at, "new_data_test_caught_up", function() {
        if (isTRUE(state$user) || !identical(input$da_test, state$loaded_test)) return(invisible(NULL))
        state$loaded_test <- NULL
        state$chosen <- FALSE
        default <- daTestMethods()[[1L]]
        if (identical(input$da_test, default)) return(invisible(NULL))
        state$sent <- default
        shiny::updateSelectInput(session, "da_test", selected = default)
    })
    invisible(state)
}

#' Whether the state owner already holds a DA run (KIT-426): the test of that run is in its record, and the selector is not
#' restored from it.
#' @noRd
trxDaRunRecorded <- function(manager) tryCatch(!is.null(manager$.context$snapshot$da_results), error = function(error) FALSE)

#' KIT-212 (VAL-172 (4); E-8): on a head change, the shown results are cleared (with the heatmap Save Heatmap would save,
#' and the status set pending, as the managed run's `invalidate`) when the DA was run on another table or the store holds
#' no DA (a session adopted into a new owner); and a state the session load named is forgotten once the head is another
#' state, so that the next run takes the head (KIT-194's head rule, as the managed DA requires). Only on a
#' reference-state session owner.
#' @noRd
omicDaFollowHead <- function(workflowData, tab, da) {
    manager <- workflowData$state_manager
    if (!usesWorkflowReferenceStates(manager)) return(invisible(NULL))
    if (!is.null(tab$da_results_list) && (is.null(manager$.context$snapshot$da_results) ||
        identical(workflowDaResultStatus(manager), "stale"))) {
        tab$da_results_list <- NULL
        tab$analysis_complete <- FALSE
        clearDaUnsaved(tab)
        tab$current_heatmap_plot <- NULL
        tab$current_row_clusters <- tab$current_col_clusters <- NULL
        status <- workflowData$tab_status
        status[[da$status_key]] <- "pending"
        workflowData$tab_status <- status
    }
    loaded <- tab$current_state_name
    if (!is.null(loaded) && !identical(getWorkflowStateReference(manager, loaded)$entity_id,
        getWorkflowStateReference(manager)$entity_id)) {
        tab$current_state_name <- NULL
    }
    invisible(NULL)
}

# ------------------------------------------------------------------------------------------------
# The outputs.
# ------------------------------------------------------------------------------------------------

#' The contrasts, the status and, when the model is shown, the model's text. The contrasts and the model read the bus
#' (an environment for the MCI fixtures: computed once per session).
#' @noRd
registerOmicDaTextOutputs <- function(output, workflowData, tab, da, binding, input = NULL) {
    output$contrasts_display <- shiny::renderPrint({
        tab$analysis_complete
        tab$da_results_list # a second run leaves analysis_complete TRUE: its results say that the run's list is new
        cat(omicsDaSampleRoleNote( # VAL-1253
            omicDaNextRunContrasts(omicDaContrastsText(workflowData$contrasts_tbl, da$texts),
                omicDaComparisonsChanged(tab, workflowData)),
            workflowData$design_matrix, workflowData$config_list, binding$omic_type))
    })
    output$da_status <- shiny::renderPrint({
        busy <- workflowDaBusyText(omicDaHoldingStep(shiny::getDefaultReactiveDomain(), binding$omic_type))
        cat(if (!is.null(busy) && !identical(busy, workflowBusyTexts()$da)) busy else daRunRefusalView(
            if (isTRUE(tab$analysis_complete)) omicDaOutdatedStatus(omicDaUnsavedStatus(omicDaCompleteStatus(
                omicDaStatusText(TRUE, tab$da_results_list, NULL, da$texts), omicDaComparisonsChanged(tab, workflowData),
                omicDaRunLabel(da),
                !NROW(workflowData$contrasts_tbl)), daRunState(tab)$unsaved), workflowData) else
                omicDaReadinessText(tab, workflowData, da, binding, input), tab, workflowData, daRunState(tab)$shown))
    })
    registerDaRunRefusalReset(tab, workflowData)
    if (!isTRUE(da$model$editable)) {
        output[[da$model$output]] <- shiny::renderText({
            workflowData$tab_status
            # KIT-407 (F407-07): the model text names the test selected.
            if (isTRUE(da$test_choice)) da$model$text(workflowData, da_test = daTestMethod(input$da_test)) else da$model$text(workflowData)
        })
    }
    invisible(output)
}

#' The interactive volcano, built when its box is ticked (D3): the managed factory with the omic's runner, the in-process
#' page otherwise, each made at render time and given the contrast's entry when the omic keys its results by entry (trx).
#' No page is asked for "Combined".
#' @noRd
registerOmicDaVolcanoGlimmaOutput <- function(output, input, tab, workflowData, experimentPaths, da, binding) {
    output$volcano_glimma <- shiny::renderUI({
        shiny::req(isTRUE(input$volcano_interactive))
        omicDaVolcanoGlimmaUi(tab$da_results_list, input$volcano_contrast, input$volcano_assay, input$da_q_val_thresh,
            omicDaVolcanoPageFactory(workflowData, experimentPaths, da, binding))
    })
    invisible(output)
}

#' The volcano page factory of the session: the worker's page when managed, the in-process page otherwise, shown in a
#' frame that opens no dialog (`omicDaVolcanoPageFrame`).
#' @noRd
omicDaVolcanoPageFactory <- function(workflowData, experimentPaths, da, binding) {
    runner <- workflowOmicsManagedActions(binding$omic_type)
    factory <- if (is.null(runner)) {
        workflowOmicsInProcessVolcanoPageFactory(binding, workflowData$state_manager, experimentPaths)
    } else {
        workflowOmicsVolcanoPageFactory(binding, runner, workflowData$state_manager)
    }
    function(da_results_list, selected_contrast, selected_assay, da_q_val_thresh) {
        if (!is.null(da$contrast_entry)) selected_contrast <- da$contrast_entry(workflowData, selected_contrast)
        frame <- omicDaVolcanoPageFrame(factory(da_results_list, selected_contrast, selected_assay, da_q_val_thresh))
        # G6-08: lipids and metabolites have one volcano per assay; the saved figures' names say which.
        if (inherits(frame, "shiny.tag") && isTRUE(binding$omic_type %in% c("lipidomics", "metabolomics"))) {
            frame <- htmltools::tagAppendAttributes(frame, `data-assay` = selected_assay)
        }
        frame
    }
}

#' The page's iframe sandboxed without `allow-modals`: its scripts, origin and downloads as before, but an `alert()` in the
#' page is ignored. A modal dialog in the frame blocks the whole browser page, Shiny with it, until it is dismissed: trx's
#' Glimma table used to ask for a `GeneID` column it does not have (until KIT-288), and DataTables reports a missing column
#' with `alert()` (F106-06). Anything
#' that is not an iframe (the wait, a message, NULL) is returned unchanged.
#' @noRd
omicDaVolcanoPageFrame <- function(page) {
    if (!inherits(page, "shiny.tag") || !identical(page$name, "iframe")) return(page)
    htmltools::tagAppendAttributes(page, sandbox = "allow-scripts allow-same-origin allow-downloads")
}

#' G6-15. Glimma's "Save Plot" entries are `<a href="#">` without `preventDefault`. In a frame made from `srcdoc` the
#' address `#` is the application's own page, so a press also loaded the application inside the volcano's place. This
#' script, added to the frame's page, keeps such a link from being followed; its own click handler still runs.
#'
#' G6-08. Glimma names every saved plot "vega-export" and the table "glimmaTable.csv". The same script renames them after
#' what they show: omic, plot, comparison (from the frame's title) and date.
#'
#' Glimma's "Save All" first asks with `confirm()`. A frame without `allow-modals` (`omicDaVolcanoPageFrame`) shows no
#' question and answers "no", so nothing was saved. In such a frame the script answers that one question "yes"; the
#' frame's sandbox stays as it is. A frame without a sandbox asks as before.
#' Glimma's "Save Data" and "Save Plot" menus open to the right of their button and were cut off at the frame's edge in a
#' narrow window. An opened menu is moved sideways until it is inside the frame.
#' @param page The page's HTML.
#' @return The HTML with the script before `</body>`, or at the end when there is none.
#' @noRd
daVolcanoPageDocument <- function(page) {
    guard <- paste0("<script>(function() { var plot = 'volcano_plot';",
        " function clean(text) { return Array.from(text.replace(/[^\\p{L}\\p{M}\\p{N}.+-]+/gu, '_')).slice(0, 80).join(''); }",
        " function name(kind, type) { var frame = window.frameElement, comparison = '', omic = '';",
        " if (frame) { comparison = (frame.getAttribute('title') || '').replace(/^Interactive volcano */, '').split('=')[0];",
        " for (var at = frame; at; at = at.parentElement) { var found = /^([a-z]+)_workflow/.exec(at.id || '');",
        " if (found) { omic = found[1]; break; } } }",
        " var now = new Date(), two = function(n) { return (n < 10 ? '0' : '') + n; };",
        " var day = now.getFullYear() + '-' + two(now.getMonth() + 1) + '-' + two(now.getDate());",
        " return [omic, kind, clean((frame && frame.getAttribute('data-assay')) || ''), clean(comparison), day].filter(Boolean).join('_') +",
        " '.' + type; }",
        " document.addEventListener('click', function(event) {",
        " var link = event.target && event.target.closest && event.target.closest('a[href=\"#\"]');",
        " if (!link) return; event.preventDefault();",
        " plot = /^\\s*Expression/i.test(link.textContent || '') ? 'expression_plot' : 'volcano_plot'; }, true);",
        " var set = HTMLAnchorElement.prototype.setAttribute;",
        " HTMLAnchorElement.prototype.setAttribute = function(key, value) {",
        " var saved = key === 'download' && /^vega-export[.]([a-z]+)$/.exec(value);",
        " return set.call(this, key, saved ? name(plot, saved[1]) : value); };",
        " var saveAs = window.saveAs;",
        " if (saveAs) window.saveAs = function(blob, file) {",
        " return saveAs.call(this, blob, file === 'glimmaTable.csv' ? name('volcano_table', 'csv') : file); };",
        " var sandbox = window.frameElement && window.frameElement.getAttribute('sandbox');",
        " if (sandbox && sandbox.indexOf('modals') < 0) { var ask = window.confirm;",
        " window.confirm = function(text) {",
        " return /^This will save the table/.test(String(text)) || ask.call(window, text); }; }",
        " function place() { var open = document.querySelectorAll('.dropdown-content.show');",
        " Array.prototype.forEach.call(open, function(menu) { menu.style.transform = '';",
        " var box = menu.getBoundingClientRect(), width = document.documentElement.clientWidth;",
        " var shift = Math.max(Math.min(0, width - box.right), -box.left);",
        " if (shift) menu.style.transform = 'translateX(' + shift + 'px)'; }); }",
        " document.addEventListener('click', function() { setTimeout(place, 0); }, true);",
        " window.addEventListener('resize', place);",
        " })();</script>")
    found <- gregexpr("</body>", page, fixed = TRUE, useBytes = TRUE)[[1L]]
    at <- found[[length(found)]]
    if (at < 0L) return(paste0(page, guard))
    bytes <- charToRaw(page)
    head <- rawToChar(bytes[seq_len(at - 1L)])
    tail <- rawToChar(bytes[at:length(bytes)])
    result <- paste0(head, guard, tail)
    Encoding(result) <- "UTF-8"
    result
}

#' The static volcano.
#' @noRd
registerOmicDaVolcanoStaticOutput <- function(output, input, tab, da, workflowData = NULL) {
    shown <- shiny::reactive({
        plot <- omicDaStaticVolcano(tab$da_results_list, input$volcano_contrast, input$volcano_assay,
            input$da_q_val_thresh, input$treat_lfc_cutoff, da$views$static_volcano)
        # An omic whose rows hold the comparison's name only (trx) reads the direction from its contrast entry.
        if (is.null(da$contrast_entry) || is.null(workflowData) || !inherits(plot, "ggplot")) return(plot)
        plot + ggplot2::labs(title = paste("Volcano Plot:",
            daComparisonTitle(da$contrast_entry(workflowData, input$volcano_contrast))))
    })
    output[[da$views$static_volcano$output]] <- shiny::renderPlot(alt = function() omicsVolcanoAlt(shown(),
        input$volcano_contrast, da$summary$noun, sprintf("at the analysis's threshold (%s)",
            format(tab$da_results_list$da_q_val_thresh %||% input$da_q_val_thresh))), shown())
    invisible(output)
}

#' The heatmap, drawn on the tab's rows with the rows it chooses read from the state (KIT-082); its clusters and drawing
#' kept for the cluster summary and Save Heatmap.
#' @noRd
registerOmicDaHeatmapPlotOutput <- function(output, input, tab, workflowData, da, binding) {
    # Kept apart from the drawing, so that drawing it anew at another width does not compute it anew.
    heatmap <- shiny::reactive({
        results <- tab$da_results_list
        if (!is.null(results) && !is.null(input$heatmap_contrast)) {
            display <- omicDaMethodDisplay(da, results, binding$long_table)
            nothing <- omicDaNothingPassesText(results[[binding$long_table]], input$heatmap_contrast, input$heatmap_assay,
                "significant", input$da_q_val_thresh, 0, display$columns, display$summary$significance_label, display$summary$noun)
            if (!is.null(nothing)) omicDaForgetHeatmap(tab)
            shiny::validate(shiny::need(is.null(nothing), nothing))
        }
        # Forgotten before drawing: a drawing that fails must not leave the previous one for Save Heatmap.
        omicDaForgetHeatmap(tab)
        state <- tryCatch(omicDaHeatmapState(omicsDaResultsWithRowReader(binding, tab$da_results_list, tab, workflowData),
            input$heatmap_contrast, input$heatmap_assay, input$heatmap_top_n, input$heatmap_clustering, input$heatmap_scaling,
            input$heatmap_cluster_method, input$heatmap_distance_method, input$heatmap_color_scheme, input$heatmap_show_labels,
            input$da_q_val_thresh, input$heatmap_tree_cut_method, input$heatmap_n_clusters, input$heatmap_cut_height,
            input$heatmap_min_cluster_size, da$views$heatmap), error = function(e) {
            if (inherits(e, "shiny.silent.error")) stop(e)
            tab$heatmap_not_drawn <- TRUE
            if (inherits(e, "multischolar_package_missing")) stop(e)
            logger::log_error(logger::skip_formatter(paste("The heat map could not be drawn:", conditionMessage(e))))
            NULL
        })
        # A kernel that catches its own error gives NULL: that is a failed drawing too.
        if (is.null(state)) tab$heatmap_not_drawn <- TRUE
        shiny::validate(shiny::need(!is.null(state), omicDaHeatmapNotDrawnText(da$nouns[["cluster"]])))
        omicDaStoreHeatmap(state, tab)
    })
    omicDaRenderHeatmap(output, heatmap, function() omicsHeatmapAlt(input$heatmap_contrast, input$heatmap_top_n,
        da$summary$noun))
    invisible(output)
}

#' The heat map output of a tab. A new size shows the recorded picture again at that size, as `renderPlot` does, so that
#' a large map is not drawn anew; it is drawn anew only where the new width breaks its title into other lines.
#' @param heatmap A reactive giving the heat map, or a function that draws a message in its place.
#' @param width A function giving the output's width in pixels; NULL reads the browser's.
#' @noRd
omicDaRenderHeatmap <- function(output, heatmap, alt, width = NULL) {
    session <- shiny::getDefaultReactiveDomain()
    if (is.null(width)) width <- function() session$clientData[[paste0("output_", session$ns("heatmap_plot"), "_width")]]
    drawn <- new.env(parent = emptyenv())
    anew <- shiny::reactiveVal(0L)
    # before the output's own observer, so that a map drawn anew is not first shown again
    shiny::observeEvent(width(), {
        if (!is.null(drawn$title) && width() > 0 && omicsHeatmapTitleRewraps(drawn$title, drawn$gp, drawn$width, width())) {
            anew(anew() + 1L)
        }
    }, priority = 1)
    output$heatmap_plot <- shiny::renderPlot(alt = alt, {
        anew()
        drawn$title <- NULL
        picture <- heatmap()
        if (is.function(picture)) return(picture())
        title <- if (methods::is(picture, "Heatmap")) as.character(picture@column_title)
        if (length(title) && nzchar(title[[1L]])) {
            drawn$gp <- picture@column_title_param$gp %||% grid::gpar(fontsize = 13.2)
            drawn$width <- shiny::isolate(width())
            drawn$title <- title[[1L]]
        }
        omicsDrawHeatmap(picture)
    })
    invisible(output)
}

#' What the heat map tab says in place of a drawing that failed, whatever the cause (DRAFT wording).
#' @noRd
omicDaHeatmapNotDrawnText <- function(noun) {
    sprintf(paste("The heat map could not be drawn. The Technical log may give the reason. The Pearson and Spearman",
        "distances need at least two %s whose values differ; Euclidean and Manhattan do not."), noun)
}

#' Forget the last drawn heatmap and its clusters: the tab no longer shows it, so Save Heatmap must not save it under the
#' comparison now chosen.
#' @noRd
omicDaForgetHeatmap <- function(tab) {
    tab$current_heatmap_plot <- NULL
    tab$current_row_clusters <- tab$current_col_clusters <- NULL
    # Written only after a failure, so a tab that never had one holds no such value.
    if (isTRUE(shiny::isolate(tab$heatmap_not_drawn))) tab$heatmap_not_drawn <- FALSE
}

#' Keep a heatmap's clusters and drawing on the tab (mod_lipid_da_display_helpers.R:202-212 at 2269a45f).
#' @return The plot to show, or NULL.
#' @noRd
omicDaStoreHeatmap <- function(state, tab) {
    if (is.null(state)) {
        omicDaForgetHeatmap(tab)
        return(NULL)
    }
    tab$current_row_clusters <- state$rowClusters
    tab$current_col_clusters <- state$colClusters
    tab$current_heatmap_plot <- state$currentHeatmapPlot
    state$plot
}

#' The summary statistics, the results table and the download, on the binding's long table.
#' @noRd
registerOmicDaTableOutputs <- function(output, input, tab, da, binding) {
    output$da_summary_stats <- shiny::renderPrint({
        results <- tab$da_results_list
        shiny::req(results)
        display <- omicDaMethodDisplay(da, results, binding$long_table)
        cat(omicDaSummaryText(results[[binding$long_table]], input$table_contrast, input$table_assay, input$da_q_val_thresh,
            display$summary, da$table_filter, runQValThresh = results$da_q_val_thresh,
            ruv_ids = results$ruv_not_tested, id_column = paste0(binding$feature_noun, "_id"),
            # KIT-220 E-7 (I04): transcriptomics' interactive page is coloured at the box too (trxVolcanoWidget's p.value).
            boxConsumers = if (identical(binding$omic_type, "transcriptomics")) "the table filter and both volcano plots" else
                "the table filter and the static volcano plot"))
        fell_back <- daQvalueFallbackKeys(results$qvalue_warnings)
        if (NROW(fell_back)) cat("\n\n", daQvalueRepeatText(daQvalueFallbackNames(fell_back$key, tab$contrasts_available),
            fell_back$assay), sep = "")
    })
    output$da_results_table <- DT::renderDT({
        results <- tab$da_results_list
        shiny::req(results)
        display <- omicDaMethodDisplay(da, results, binding$long_table)
        nothing <- omicDaNothingPassesText(results[[binding$long_table]], input$table_contrast, input$table_assay,
            input$table_significance, input$da_q_val_thresh, input$treat_lfc_cutoff, display$columns,
            display$summary$significance_label, display$summary$noun)
        shiny::validate(shiny::need(is.null(nothing), paste(nothing, "Choose Show: All Results to see every",
            paste0(sub("s$", "", display$summary$noun), "."))))
        columns <- display$columns
        # G3-28: where the annotation column holds lipid classes, the headers say which column is which.
        if (omicsAnnotationIsClass(results)) columns$headers <- stats::setNames(c("Lipid",
            sprintf("Class (%s)", omicsDaAnnotationColumn(results))), c(columns$id, columns$label))
        omicDaTableWidget(results[[binding$long_table]], input$table_contrast, input$table_assay, input$table_significance,
            input$da_q_val_thresh, input$treat_lfc_cutoff, input$table_max_rows, columns, da$table_filter)
    })
    registerOmicDaDownloadOutput(output, tab, da, binding)
}

#' The download: the tab's results read at each click.
#' @noRd
registerOmicDaDownloadOutput <- function(output, tab, da, binding, ...) {
    output$download_da_results <- omicDaDownloadHandler(function() tab$da_results_list, binding$long_table, da$download, ...)
    invisible(output)
}

# ------------------------------------------------------------------------------------------------
# The source the DA runs on.
# ------------------------------------------------------------------------------------------------

#' The metadata of the state the session load named (KIT-075: never the object), or NULL when none is named.
#' @noRd
omicDaLoadedMetadata <- function(tab, workflowData, binding) {
    state <- tab$current_state_name
    if (is.null(state) || is.null(workflowData) || is.null(workflowData$state_manager)) return(NULL)
    readWorkflowOmicsMetadata(binding, workflowData$state_manager, state)
}

#' The metadata of the state the DA would run on when the session load named none: the group's reader, given the bus
#' (trx's `trxDaReadMetadata`) or the owner (the binding readers, on the head). F106-05: a head that cannot be read (the
#' owner's `initial` state) is no data, and the tab refuses as for no owner.
#' @noRd
omicDaReadSource <- function(workflowData, source) {
    read <- source$read_metadata
    tryCatch(if ("workflowData" %in% names(formals(read))) read(workflowData) else read(workflowData$state_manager),
        error = function(error) {
            logger::log_warn(sprintf("   The DA tab could not read the head state: %s", conditionMessage(error)))
            NULL
        })
}

#' Whether the tab may fall back to the owner's head when no session was loaded (KIT-129 item 5, the KIT-145
#' observation). Lipidomics and metabolomics accept any head of the omic's class, so before this the DA ran on
#' un-normalised (even raw) data and reported complete; their fallback now needs the normalisation tab complete, and
#' the tab otherwise refuses with the group's `no_data` text. Transcriptomics has its own refusal (its reader reads
#' only a normalised state, with or without RUV factors) and every other omic is as before.
#' @noRd
omicDaHeadFallbackAllowed <- function(workflowData, binding) {
    if (!isTRUE(binding$omic_type %in% c("lipidomics", "metabolomics"))) return(TRUE)
    identical(as.character(workflowData$tab_status$normalization %||% ""), "complete")
}

#' Whether a lipidomics or metabolomics table is normalised but the correlation filter has been neither applied nor
#' skipped since: the head is the normalisation's own result.
#' @noRd
omicDaFilterPending <- function(workflowData, binding) {
    manager <- workflowData$state_manager
    isTRUE(binding$omic_type %in% c("lipidomics", "metabolomics")) && inherits(manager, "DIAStateAdapter") &&
        isTRUE(manager$current_state %in% paste0(binding$prefix, c("_normalized", "_ruv_corrected")))
}

#' KIT-194 (D2, 7.5): whether the head the lipidomics or metabolomics DA falls back to is the normalisation's result. As
#' proteomics' DA (`R/mod_prot_da_handlers_init.R:19`), only `<prefix>_normalized`, `_ruv_corrected`,
#' `_correlation_filtered` and `_norm_complete`; the last three only when made from the last run (A01: a Revert after
#' Reset and a second run can make an earlier run's state current). An owner that holds no `<prefix>_normalized` has no
#' run to tell them apart by, so the name decides there (a fixture's or an older project's single state). TRUE for every
#' other omic and for a manager that is not a session owner (as before).
#' @return TRUE when the DA may run on the head.
#' @noRd
omicDaFallbackHeadNormalised <- function(workflowData, binding) {
    manager <- workflowData$state_manager
    if (!isTRUE(binding$omic_type %in% c("lipidomics", "metabolomics")) || !inherits(manager, "DIAStateAdapter")) return(TRUE)
    normalized <- paste0(binding$prefix, "_normalized")
    head <- manager$current_state
    if (!isTRUE(head %in% c(normalized, paste0(binding$prefix, c("_ruv_corrected", "_correlation_filtered", "_norm_complete"))))) {
        return(FALSE)
    }
    if (identical(head, normalized) || is.null(getWorkflowStateReference(manager, normalized))) return(TRUE)
    omicNormDerivesFromCurrentRun(binding, manager, getWorkflowStateReference(manager))
}

#' KIT-194 (D4 (b1)): whether a loaded lipidomics or metabolomics session is named after a state before normalisation (a
#' design, QC, reset, ITSD or log2 state); such a name in an exported file comes only from an export after a Revert past the
#' normalisation (routes J5, J6). A deny list: other names (`loaded_for_de`, the normalisation's) load as before.
#' @noRd
omicDaLoadedStateRefused <- function(binding, state) {
    isTRUE(binding$omic_type %in% c("lipidomics", "metabolomics")) && is.character(state) && length(state) == 1L &&
        state %in% paste0(binding$prefix, c("_raw_data_s4", "_intensity_filtered", "_duplicates_resolved", "_samples_removed", "_qc_complete", "_reset",
            "_itsd_norm", "_log2"))
}

#' The state the Run button would test, or why it would not: the loaded session's, else the head's.
#' KIT-194 (D2, D3, D4 (b1)): the head fallback takes only the normalisation's states made by its last run, and a loaded
#' session named after a state before normalisation is refused. The status text reads the same answer (G3-06).
#' @return `list(loaded, current, refusal)`; `refusal` is NULL, `no_data` or `not_normalised`.
#' @noRd
omicDaRunData <- function(tab, workflowData, da, binding) {
    loaded <- omicDaLoadedMetadata(tab, workflowData, binding)
    # where the tab is not complete the fallback is closed anyway and keeps its own refusal (no_data)
    if (is.null(loaded) && omicDaHeadFallbackAllowed(workflowData, binding) && omicDaFilterPending(workflowData, binding)) {
        return(list(refusal = "filter_pending"))
    }
    current <- loaded %||% (if (omicDaHeadFallbackAllowed(workflowData, binding)) omicDaReadSource(workflowData, da$source))
    if (!is.list(current) || !identical(current$class, da$source$class)) return(list(refusal = "no_data"))
    normalised <- if (is.null(loaded)) omicDaFallbackHeadNormalised(workflowData, binding) else
        !omicDaLoadedStateRefused(binding, tab$current_state_name)
    refusal <- if (!normalised) "not_normalised" else if (omicDaNoSamples(current)) "no_samples"
    list(loaded = loaded, current = current, refusal = refusal)
}

#' Whether the data the tab would test has no sample left, from a state's object or its metadata: its design has no row,
#' or (a protein table, whose design the correlation filter can leave as it was) none of the design's samples is a column
#' of the table. Such an object may not be rebuilt, so nothing may read it.
#' @noRd
omicDaNoSamples <- function(current) {
    design <- if (isS4(current)) {
        if (methods::.hasSlot(current, "design_matrix")) current@design_matrix
    } else if (is.list(current)) current$design_matrix
    is.data.frame(design) && (nrow(design) == 0L || protDaNoSampleColumns(current, design))
}

#' Whether a protein table holds no column of any sample of its design. FALSE for every other kind of data: a peptide
#' table is long (its samples are values, not columns), and the other omics have no protein identifier column.
#' @noRd
protDaNoSampleColumns <- function(current, design) {
    field <- function(name) {
        if (!isS4(current)) current[[name]] else if (methods::.hasSlot(current, name)) methods::slot(current, name)
    }
    columns <- (if (!isS4(current)) current$dimensions$columns) %||% names(field("protein_quant_table"))
    id <- field("protein_id_column")
    sample_id <- field("sample_id")
    if (length(id) != 1L || length(sample_id) != 1L || !id %in% columns || sample_id %in% columns) return(FALSE)
    if (!is.null(field("peptide_sequence_column")) || !sample_id %in% names(design)) return(FALSE)
    !any(as.character(design[[sample_id]]) %in% columns)
}

#' The sentence for a press on data without samples, naming the step that removed them.
#' @param state The name of the state the tab would test.
#' @noRd
omicDaNoSamplesText <- function(state) {
    if (isTRUE(grepl("correlation_filtered$", state))) {
        return(paste("No samples are left: the correlation filter removed all of them. On the Normalisation tab, apply the",
            "filter again with a lower threshold, or skip it."))
    }
    "No samples are left: an earlier step removed all of them. Go back to that step and keep some samples."
}

#' The name of the state `omicDaRunData` would test: the loaded session's, else the head.
#' @noRd
omicDaTestedStateName <- function(tab, workflowData, data) {
    if (is.null(data$loaded)) workflowData$state_manager$current_state else shiny::isolate(tab$current_state_name)
}

#' The DA's model-matrix errors in plain words where the cause is the groups: one group left, or a comparison naming a
#' group no sample is in. Any other error (a formula of its own) is returned as it was.
#' @param errors The contrast validation's messages.
#' @noRd
omicsDaPlainGroupErrors <- function(errors, design, group_col, contrasts) {
    if (length(group_col) != 1L || !group_col %in% names(design)) return(errors)
    groups <- sort(unique(as.character(design[[group_col]][!is.na(design[[group_col]])])))
    groups <- groups[nzchar(groups)]
    # with one group left, proteomics refuses the group column and lipidomics and metabolomics the formula, both before
    # they look at the model matrix
    model <- grepl("model matrix", errors, fixed = TRUE) |
        grepl(sprintf("formula variable '%s' has a single level", group_col), errors, fixed = TRUE) |
        (length(groups) == 1L & grepl("2 or more levels", errors, fixed = TRUE))
    if (!any(model)) return(errors)
    listed <- function(x) {
        x <- paste0("'", x, "'")
        if (length(x) < 2L) x else paste(paste(x[-length(x)], collapse = ", "), "and", x[[length(x)]])
    }
    contrast_column <- intersect(c("contrasts", "contrast_string"), names(contrasts))
    compared <- if (length(contrast_column)) as.character(contrasts[[contrast_column[[1L]]]]) else character()
    without <- function(expression) {
        terms <- omicsDesignContrastTerms(expression)
        setdiff(substring(terms[startsWith(terms, group_col)], nchar(group_col) + 1L), groups)
    }
    if (length(groups) == 1L) {
        gone <- unlist(lapply(compared, function(contrast) {
            expression <- omicsDesignContrastExpression(contrast)
            missing <- without(expression)
            if (length(missing)) sprintf(" Group %s has no samples left, so the comparison '%s' cannot be made.",
                listed(missing), expression)
        }))
        return(c(errors[!model], sprintf(paste("Only one group has samples (%s), and a comparison needs two.%s Keep samples",
            "of another group in the earlier steps, or give samples to another group on the Design tab."), listed(groups),
            paste(gone, collapse = ""))))
    }
    model <- grepl("absent from the model matrix", errors, fixed = TRUE)
    if (!any(model) || !length(contrast_column)) return(errors)
    plain <- character()
    for (contrast in compared) {
        expression <- omicsDesignContrastExpression(contrast)
        missing <- without(expression)
        if (length(missing)) {
            plain <- c(plain, sprintf(paste("The comparison '%s' needs group %s, which has no sample. Groups with samples: %s.",
                "Change the comparison on the Design tab, or keep samples of that group in the earlier steps."),
                expression, listed(missing), listed(groups)))
        }
    }
    if (length(plain)) c(errors[!model], plain) else errors
}

#' What the status says before a run: ready, naming what Run would test, or not ready and what to do (G3-06).
#' @return The text.
#' @noRd
omicDaReadinessText <- function(tab, workflowData, da, binding, input = NULL) {
    workflowData$state_update_trigger
    workflowData$tab_status
    busy <- workflowDaBusyText(omicDaHoldingStep(shiny::getDefaultReactiveDomain(), binding$omic_type))
    if (!is.null(busy)) return(busy)
    contrasts <- workflowData$contrasts_tbl
    data <- tryCatch(omicDaRunData(tab, workflowData, da, binding), error = function(error) {
        logger::log_warn(sprintf("   The DA tab could not read the head state: %s", conditionMessage(error)))
        list(refusal = "no_data")
    })
    if (identical(data$refusal, "no_samples")) return(omicDaNoSamplesText(omicDaTestedStateName(tab, workflowData, data)))
    if (!is.null(data$refusal)) return(da$texts[["status_waiting"]])
    if (is.null(contrasts) || nrow(contrasts) == 0) return(da$texts[["contrasts_none"]])
    check <- omicDaRunCheck(workflowData, da, binding, data$current, contrasts, input)
    if (!is.null(check$refusal)) return(paste("Not ready:", check$refusal))
    listed <- function(x) if (length(x) < 2L) x else paste(paste(x[-length(x)], collapse = ", "), "and", x[[length(x)]])
    tested <- listed(omicDaContrastsNames(contrasts))
    assays <- data$current$assay_names
    if (length(assays) && !identical(da$assays, "single")) tested <- paste(tested, "in", listed(assays))
    paste0(sub("{tested}", tested, da$texts[["status_ready"]], fixed = TRUE), check$adjusts)
}

#' What Run would refuse on the state it would test, and what the model adjusts for, so that the status never says
#' "Ready" before a refused press: the group's preflight (lipid, metab) and the chosen test's rules (trx), both as the run
#' applies them, from the state's design and column names (no table is read).
#' @return `list(refusal, adjusts)`: the refusal's message or NULL, and a sentence to add to the ready text or NULL.
#' @noRd
omicDaRunCheck <- function(workflowData, da, binding, current, contrasts, input) {
    manager <- workflowData$state_manager
    tryCatch({
        formula <- if (isTRUE(da$model$editable)) input$formula_string else
            if (is.function(da$model$formula)) da$model$formula(manager, current$reference)
        refusal <- workflowMissingNumberRefusal(manager, current$reference)
        # an editable formula box that has not reported yet is not an empty formula
        if (is.null(refusal) && is.function(da$preflight) && !(isTRUE(da$model$editable) && is.null(formula))) {
            object <- if (inherits(manager, "DIAStateAdapter")) readWorkflowOmicsShell(binding, manager, current$reference) else
                readWorkflowOmicsState(binding, manager, current$reference)
            preflight <- da$preflight(currentS4 = object, contrastsTbl = contrasts, formulaString = formula)
            if (!isTRUE(preflight$valid)) refusal <- daFormulaMismatchReason(joinDaReasons(preflight$errors), contrasts,
                formula, methods::slot(object, "design_matrix")) %||% paste(omicsDaPlainGroupErrors(preflight$errors,
                methods::slot(object, "design_matrix"), methods::slot(object, "group_id"), contrasts), collapse = "; ")
        }
        if (is.null(refusal) && isTRUE(da$test_choice) && is.function(binding$da_test_refusal)) {
            entries <- if (is.null(da$contrast_entries)) contrasts else da$contrast_entries(contrasts)
            refusal <- tryCatch({
                binding$da_test_refusal(manager, current$reference,
                    list(da_test = daTestMethod(input$da_test), formula_string = formula), entries)
                NULL
            }, da_rank_test_refused = function(error) paste0(conditionMessage(error), "\nChoose another test."))
        }
        adjustment <- if (isTRUE(da$test_choice) && length(formula)) trxDaAdjustmentTerms(formula)
        factors <- sum(grepl("^W_[0-9]+$", adjustment))
        parts <- c(if (factors > 0L) sprintf("%d unwanted factor%s from the normalisation", factors, if (factors == 1L) "" else "s"),
            if (length(adjustment) > factors) "the batch")
        list(refusal = omicsDaDesignValuesPageText(refusal), adjusts = if (length(parts)) sprintf(" It also adjusts for %s.", paste(parts, collapse = " and ")))
    }, error = function(error) {
        logger::log_warn(sprintf("   The DA tab could not check the run beforehand: %s", conditionMessage(error)))
        list()
    })
}

# ------------------------------------------------------------------------------------------------
# The run.
# ------------------------------------------------------------------------------------------------

#' Why there is nothing to run on. With data in the session the normalisation is what is missing; "load a session" is
#' said only when there is none.
#' @noRd
omicDaNoSourceText <- function(workflowData, source) {
    manager <- shiny::isolate(workflowData$state_manager)
    held <- if (is.null(manager)) character() else
        tryCatch(as.character(unlist(manager$getHistory())), error = function(e) character())
    if (identical(source$class, "TranscriptomicsAssayData") || !length(setdiff(held, "initial"))) return(source$no_data)
    paste("There is no normalised table to analyse: normalisation has not been run, or Quality control was changed after it.",
        "On the Normalisation tab press 'Run Normalisation Pipeline', then apply or skip the correlation filter, then run",
        "the analysis.")
}

#' The run button (mod_lipid_da_analysis_helpers.R:12-138 at 2269a45f): the refusals (no data, no contrasts), the
#' running notice and the in-process preflight (before the notice when the group says `preflight_first`, D7), then the
#' run.
#' @noRd
runOmicDaAnalysis <- function(input, session, workflowData, tab, experimentPaths, da, binding) {
    settings <- list(formula_string = if (isTRUE(da$model$editable)) input$formula_string,
        da_q_val_thresh = input$da_q_val_thresh, treat_lfc_cutoff = input$treat_lfc_cutoff,
        da_significance_method = if (isTRUE(da$significance_choice)) daSignificanceMethod(input$da_significance_method))
    # KIT-407 (VAL-925): the test of an omic that offers the choice (a setting only then, so the other omics' are as they were).
    if (isTRUE(da$test_choice)) settings$da_test <- daTestMethod(input$da_test)
    if (workflowPressRefused(shiny::getDefaultReactiveDomain(), own = "(^|[_-])da([_-]|$)")) return(invisible(NULL))
    logger::log_info("=== RUN DA ANALYSIS BUTTON CLICKED ===")
    omicDaForgetNotTested(session)
    refuse <- function(text, duration) {
        shiny::showNotification(text, type = "error", duration = duration)
        noteDaRunRefusal(tab, workflowData, text)
        invisible(NULL)
    }
    data <- omicDaRunData(tab, workflowData, da, binding)
    if (identical(data$refusal, "no_data")) {
        # Lipids and metabolites before the correlation filter step: the press names that step, as the status does.
        # the step still to do stays until it is closed
        pending <- omicDaFilterPending(workflowData, binding)
        text <- if (pending) da$texts[["status_waiting"]] else omicDaNoSourceText(workflowData, da$source)
        return(refuse(text, if (pending) NULL else if (identical(text, da$source$no_data)) 5 else 10))
    }
    if (identical(data$refusal, "filter_pending")) {
        logger::log_warn("A differential analysis was refused: the correlation filter was neither applied nor skipped")
        return(refuse(da$texts[["status_waiting"]], NULL))
    }
    if (identical(data$refusal, "no_samples")) {
        text <- omicDaNoSamplesText(omicDaTestedStateName(tab, workflowData, data))
        logger::log_warn(paste("A differential analysis was refused:", text))
        return(refuse(text, NULL))
    }
    if (identical(data$refusal, "not_normalised")) return(refuse(omicNormGuardTexts()$da, 10))
    loaded <- data$loaded
    current <- data$current
    contrasts <- workflowData$contrasts_tbl
    if (is.null(contrasts) || nrow(contrasts) == 0) {
        return(refuse("No contrasts defined. Please define contrasts in the design tab.", 5))
    }
    if (refuseMissingReplicateNumber(workflowData$state_manager, current$reference, id = "da_refused")) return(invisible(NULL))
    if (isTRUE(da$model$editable) && omicDaFormulaUnreadable(settings$formula_string)) return(invisible(NULL))
    first <- isTRUE(da$preflight_first)
    refused <- if (first) omicDaPreflight(workflowData, current, contrasts, settings, da, binding, running = FALSE)
    if (!is.null(refused)) {
        noteDaRunRefusal(tab, workflowData, refused$errorMessage)
        return(invisible(refused))
    }
    shiny::showNotification(omicDaRunningText(da), id = "da_running", duration = NULL)
    refused <- if (!first) omicDaPreflight(workflowData, current, contrasts, settings, da, binding, running = TRUE)
    if (!is.null(refused)) {
        noteDaRunRefusal(tab, workflowData, refused$errorMessage)
        return(invisible(refused))
    }
    executeOmicDaRun(tab, workflowData, session, experimentPaths, settings, contrasts, da, binding)
}

#' The group's preflight in process (mod_lipid_da_analysis_helpers.R:84-115 at 2269a45f; under a managed session the
#' declaration's own preflight runs in the worker): on the state read for this action only (KIT-075). An invalid
#' preflight is refused with its errors, the running notice removed when it was shown.
#' @return NULL when the run may go on, else `list(status = "error", stage = "preflight", errorMessage)`.
#' @noRd
omicDaPreflight <- function(workflowData, current, contrasts, settings, da, binding, running) {
    if (!is.function(da$preflight) || !is.null(workflowOmicsManagedActions(binding$omic_type))) return(NULL)
    object <- NULL
    preflight <- tryCatch(da$preflight(currentS4 = (object <- readWorkflowOmicsState(binding, workflowData$state_manager,
        current$reference)), contrastsTbl = contrasts, formulaString = settings$formula_string), error = function(error) {
        logger::log_error(paste("The data could not be read before the differential analysis:", conditionMessage(error)))
        list(valid = FALSE, errors = paste("The data could not be read, so nothing was run:", conditionMessage(error)))
    })
    if (isTRUE(preflight$valid)) return(NULL)
    design <- if (is.null(object)) shiny::isolate(workflowData$design_matrix) else methods::slot(object, "design_matrix")
    message <- daFormulaMismatchReason(joinDaReasons(preflight$errors), contrasts, settings$formula_string, design) %||% {
        errors <- preflight$errors
        if (!is.null(object)) errors <- omicsDaPlainGroupErrors(errors, design, methods::slot(object, "group_id"), contrasts)
        joinDaReasons(errors)
    }
    if (running) shiny::removeNotification("da_running")
    shiny::showNotification(message, type = "error", duration = 5)
    list(status = "error", stage = "preflight", errorMessage = message)
}

#' The DA on the tab's state (mod_lipid_da_analysis_helpers.R:140-214 at 2269a45f): the managed DA with the omic's runner
#' (the realised formula and the contrast entries when the group has them), else the in-process reference DA; then the
#' completion, or the error.
#' @param settings `formula_string`, `da_q_val_thresh`, `treat_lfc_cutoff`.
#' @return `list(status)`: "dispatched", "success" (with `results`) or "error" (with `errorMessage`).
#' @noRd
executeOmicDaRun <- function(tab, workflowData, session, experimentPaths, settings, contrastsTbl, da, binding) {
    before <- shiny::isolate(tab$da_results_list)
    # A run that fails after its own results are on the tab does not leave them described as earlier ones.
    fail <- function(message) {
        after <- shiny::isolate(tab$da_results_list)
        reason <- daRunReason(message, contrastsTbl, settings$formula_string,
            shiny::isolate(workflowData$design_matrix))
        failOmicDaRun(reason, session)
        if (is.null(after) || identical(after, before)) noteDaRunRefusal(tab, workflowData, reason)
    }
    tryCatch({
        contrasts <- if (is.null(da$contrast_entries)) contrastsTbl else da$contrast_entries(contrastsTbl, workflowData$design_matrix$group)
        manager <- workflowData$state_manager
        source <- getWorkflowStateReference(manager, tab$current_state_name)
        # The formula fitted is recorded for the configuration and config.ini (not transcriptomics, whose model is derived).
        fitted <- function() if (isTRUE(da$model$editable)) {
            recordFittedDaFormula(workflowData, experimentPaths$source_dir, settings$formula_string)
        }
        runner <- workflowOmicsManagedActions(binding$omic_type)
        if (!is.null(runner)) {
            if (is.function(da$model$formula)) settings$formula_string <- da$model$formula(manager, source)
            shown <- c(omicDaRunSettings(manager, source, settings, da), list(comparisons = as.character(contrastsTbl$contrasts)))
            da$run$managed(binding, runner, manager, source, settings, contrasts, experiment_paths = experimentPaths,
                deliver = function(results, export) {
                    fitted()
                    completeOmicDaRun(results, tab, workflowData, session, experimentPaths, da, binding,
                        export = if (is.function(da$run$export_report)) da$run$export_report(export) else export, shown = shown)
                },
                failed = function(error) fail(conditionMessage(error)),
                invalidate = function() {
                    tab$da_results_list <- NULL
                    tab$analysis_complete <- FALSE
                    clearDaUnsaved(tab)
                    status <- workflowData$tab_status
                    status[[da$status_key]] <- "pending"
                    workflowData$tab_status <- status
                })
            return(list(status = "dispatched"))
        }
        shown <- c(omicDaRunSettings(manager, source, settings, da), list(comparisons = as.character(contrastsTbl$contrasts)))
        results <- da$run$in_process(manager, source, settings, contrasts)$results
        fitted()
        completeOmicDaRun(results, tab, workflowData, session, experimentPaths, da, binding, shown = shown)
        list(status = "success", results = results)
    }, error = function(e) {
        fail(conditionMessage(e))
        list(status = "error", errorMessage = conditionMessage(e))
    })
}

#' A formula that cannot be read at all is said in plain words, not as the parser's own message.
#' @return TRUE when the formula box holds no formula; the user has been told.
#' @noRd
omicDaFormulaUnreadable <- function(formula) {
    if (!inherits(try(stats::as.formula(formula), silent = TRUE), "try-error")) return(FALSE)
    shiny::showNotification(omicsDesignFormulaProblem(formula, data.frame(), "Analysis", ""), type = "error", duration = 10)
    TRUE
}

#' A failed run: the running notice removed and the error shown.
#' @noRd
failOmicDaRun <- function(message, session = NULL) {
    if (!is.null(session) && startsWith(message, "The comparison ")) omicDaNotTested(session)(message)
    logger::log_error(sprintf("   DA analysis error: %s", message))
    shiny::removeNotification("da_running")
    shiny::showNotification(sprintf("Analysis error: %s", message), type = "error", duration = 10)
}

#' The formula and threshold of an omic's run, for the line a later refused run leaves under its results.
#' @return `list(formula, q)`; `formula` NULL when the run has none to name.
#' @noRd
omicDaRunSettings <- function(manager, source, settings, da) {
    formula <- settings$formula_string
    formula <- tryCatch({
        if (is.null(formula) && is.function(da$model$formula)) formula <- da$model$formula(manager, source)
        omicsDaFittedFormula(formula, readWorkflowStateMetadata(manager, source)$data$slots$args)
    }, error = function(error) formula)
    list(formula = formula, q = settings$da_q_val_thresh)
}

#' The formula and threshold of the proteomics results on the tab: those its manifest records.
#' @noRd
daRunShownSettings <- function(results) {
    if (is.null(results$parameters)) return(NULL)
    list(formula = results$parameters$formula, q = results$parameters$qvalue)
}

#' A comparison refused because it was saved for another formula: its groups are in the design, and the model has no
#' term of that name (`KO-WT` against `groupKO`, or the reference group of a model with an intercept). Said as which
#' comparison, which formula and what to do. NULL for any other message, and for a group no sample is in.
#' @noRd
daFormulaMismatchReason <- function(message, contrastsTbl, formula, design) {
    found <- regmatches(message, regexec(
        "contrast '([^']+)' references terms absent from the model matrix: ([A-Za-z0-9._]+(, [A-Za-z0-9._]+)*)",
        message))[[1L]]
    if (!length(found) || length(formula) != 1L || !"group" %in% names(design)) return(NULL)
    missing <- strsplit(found[[3L]], ", ", fixed = TRUE)[[1L]]
    groups <- unique(as.character(design$group[!is.na(design$group)]))
    if (!all(missing %in% c(groups, paste0("group", groups)))) return(NULL)
    row <- match(found[[2L]], as.character(contrastsTbl[["contrasts"]] %||% contrastsTbl[[1L]]))
    name <- if (!is.na(row) && !is.null(contrastsTbl[["friendly_names"]]))
        paste0(contrastsTbl[["friendly_names"]][[row]], " (", found[[2L]], ")") else found[[2L]]
    # The formula is named in full: the Design page may have been saved with another. One that names every group is
    # kept; another keeps its other terms (dropping a batch or donor term would be another analysis).
    others <- setdiff(attr(stats::terms(stats::as.formula(formula)), "term.labels"), "group")
    advised <- if (omicsDesignContrastsUseGroupPrefix(formula, design)) trimws(formula) else
        paste(c("~ 0 + group", others), collapse = " + ")
    # DRAFT wording for the owner.
    sprintf(paste0("the comparison %s cannot be tested with the formula %s: the model has no term named %s. On the ",
        "Design page, set the formula to %s, press Save, then run again with that formula"),
        name, trimws(formula), paste0("'", missing, "'", collapse = " or "), advised)
}

#' The reason a run gave no result, in plain words. A comparison that names a term the model does not have otherwise
#' arrives as R's "object 'groupC' not found".
#' @noRd
daRunReason <- function(message, contrastsTbl, formula = NULL, design = NULL) {
    mismatch <- daFormulaMismatchReason(message, contrastsTbl, formula, design)
    if (!is.null(mismatch)) return(mismatch)
    missing <- regmatches(message, regexec("object '([^']+)' not found", message))[[1L]]
    if (length(missing) != 2L || is.null(contrastsTbl) || !nrow(contrastsTbl)) return(message)
    expressions <- as.character(contrastsTbl[["contrasts"]] %||% contrastsTbl[[1L]])
    term <- missing[[2L]]
    hit <- which(vapply(strsplit(expressions, "[^A-Za-z0-9._]+"), function(words) term %in% words, logical(1L)))
    if (!length(hit)) return(message)
    names <- as.character(contrastsTbl[["friendly_names"]] %||% expressions)
    sprintf(paste0("the comparison %s needs '%s', and the model%s has no term of that name. It is missing when no sample ",
        "is in that group, or when the formula has an intercept ('~ 0 + group' has none)"), names[[hit[[1L]]]], term,
        if (length(formula) == 1L) paste0(" (formula ", formula, ")") else "")
}

#' What the data was when a run was refused: the store, its states and the tables. A reset, new data or another project
#' changes it, and the line about that run goes.
#' @noRd
daRunSignature <- function(workflowData) {
    manager <- shiny::isolate(workflowData$state_manager)
    tryCatch({
        if (!usesWorkflowReferenceStates(manager)) list(manager$current_state) else withWorkflowStateScope(manager, function() {
            table <- workflowDaTableState(manager)
            list(manager$.context$store$identity, manager$current_state, as.character(unlist(manager$.context$snapshot$state_history)),
                table$record$data$components[workflowDaTableFields(table$record$data$class)])
        })
    }, error = function(error) list(NULL))
}

#' A tab's values with their run state beside them: the last refused run and the settings of the results shown. Held in
#' an attribute, so that the values a DA server returns are the ones it returned before.
#' @noRd
withDaRunState <- function(tab) {
    attr(tab, "da_run") <- shiny::reactiveValues(refusal = NULL, shown = NULL, unsaved_signature = NULL)
    tab
}

#' @noRd
daRunState <- function(tab) attr(tab, "da_run")

#' Set a field of a tab's run state; nothing for values made without one.
#' @noRd
setDaRunState <- function(tab, field, value) {
    state <- daRunState(tab)
    if (!is.null(state)) state[[field]] <- value
    invisible(NULL)
}

#' Keep the reason of a run that gave no result, until the next successful run.
#' @noRd
noteDaRunRefusal <- function(tab, workflowData, reason) {
    setDaRunState(tab, "refusal", list(reason = reason, signature = daRunSignature(workflowData)))
}

#' Keep why a run's results are not on disk, with the data it was run on.
#' @noRd
noteDaRunUnsaved <- function(tab, workflowData, unsaved) {
    setDaRunState(tab, "unsaved", unsaved)
    setDaRunState(tab, "unsaved_signature", if (!is.null(unsaved)) daRunSignature(workflowData))
}

#' The status of a tab whose results are not on disk: the reason first, and no "Analysis Complete".
#' @noRd
omicDaUnsavedStatus <- function(status, unsaved) {
    if (is.null(unsaved)) return(status)
    paste(unsaved, sub("(\\[OK\\] )?Analysis [Cc]omplete\\.?", "Results on this page only", status), sep = "\n\n")
}

#' Forget a refused or an unsaved run once the data it was about has changed.
#' @noRd
registerDaRunRefusalReset <- function(tab, workflowData) {
    shiny::observeEvent(workflowData$state_update_trigger, {
        refusal <- daRunState(tab)$refusal
        if (!is.null(refusal) && !identical(daRunSignature(workflowData), refusal$signature)) {
            setDaRunState(tab, "refusal", NULL)
        }
        # An unsaved run may have left nothing on the page, so no removal of results would take its marker.
        ran_on <- daRunState(tab)$unsaved_signature
        if (!is.null(ran_on) && !identical(daRunSignature(workflowData), ran_on)) {
            clearDaUnsaved(tab)
            setDaRunState(tab, "unsaved_signature", NULL)
        }
    })
    invisible(NULL)
}

#' The status text with the line about a refused run under it.
#' @param shown `list(formula, q)` of the results on the tab, or NULL.
#' @noRd
daRunRefusalView <- function(status, tab, workflowData, shown) {
    refusal <- daRunState(tab)$refusal
    if (is.null(refusal)) return(status)
    if (!is.null(workflowData)) {
        workflowData$state_update_trigger
        if (!identical(daRunSignature(workflowData), refusal$signature)) return(status)
    }
    line <- paste0("The last run was refused: ", sub("[. ]+$", "", refusal$reason), ".")
    if (!is.null(tab$da_results_list)) line <- paste(line, daEarlierResultsSentence(shown))
    paste(status, line, sep = "\n\n")
}

#' Which analysis the results on a tab are from, when the last run gave none.
#' @param shown `list(formula, q)` of the results on the tab, or NULL.
#' @noRd
daEarlierResultsSentence <- function(shown) {
    parts <- c(if (length(shown$formula) == 1L) paste("formula", shown$formula),
        if (length(shown$q) == 1L) paste("FDR threshold", format(shown$q)))
    paste0("The results shown are from the earlier analysis", if (length(parts)) paste0(" (", paste(parts, collapse = ", "), ")"), ".")
}

#' The completion (mod_lipid_da_analysis_helpers.R:216-360 at 2269a45f): the results on the tab, the status, the notices,
#' the selectors on the long table's contrasts and assays (one assay: the volcano opens on it, D7), then the export: the
#' worker's when managed (`export`), else the binding's DA publication run here (D4).
#' @param export The managed export's outcome (after the group's `run$export_report`), or NULL in process.
#' @return The selectors' choices and the export's report.
#' @noRd
completeOmicDaRun <- function(results, tab, workflowData, session, experimentPaths, da, binding, export = NULL, shown = NULL) {
    long_table <- binding$long_table
    # D2: an omic whose results are keyed by the contrast's name (trx's entries) names each row by its comparison.
    if (is.function(da$contrast_entry) && !is.null(results[[long_table]])) {
        results[[long_table]]$friendly_name <- results[[long_table]]$comparison
    }
    tab$da_results_list <- results
    tab$analysis_complete <- TRUE
    omicResultsChanged(workflowData)
    setDaRunState(tab, "shown", shown)
    setDaRunState(tab, "refusal", NULL)
    status <- workflowData$tab_status
    status[[da$status_key]] <- "complete"
    workflowData$tab_status <- status
    shiny::removeNotification("da_running")
    # KIT-268 (VAL-312): the comparisons whose q-values fell back to Benjamini-Hochberg, by assay; none for transcriptomics.
    # KIT-325 (VAL-714): the notice applies only when Storey's q-value decides; with Benjamini-Hochberg deciding, the
    # fallback of the q-value column changes no call.
    fell_back <- if (identical(daResultsSignificanceMethod(results), "storey")) daQvalueFallbackKeys(results$qvalue_warnings)
    if (NROW(fell_back)) {
        notifyDaQvalueFallback(daQvalueFallbackNames(fell_back$key, workflowData$contrasts_tbl), fell_back$assay)
    }
    # KIT-434 (VAL-998 B1): the assays whose technical replicates were averaged per biological unit, once per run (read from the
    # head's DA model record; nothing for transcriptomics or a record without the field)
    if (inherits(workflowData$state_manager, "DIAStateAdapter")) {
        model <- tryCatch(buildWorkflowAnalysisRecord(workflowData$state_manager)$analyses$differential_abundance$model, error = function(error) {
            logger::log_warn(sprintf("   The replicate-averaging record could not be read: %s", conditionMessage(error)))
            NULL
        })
        notifyDaReplicateAveraging(model)
    }
    logger::log_info("   DA analysis completed successfully")
    # KIT-076: a failed contrast fails alone; the run says so instead of a table that is silently missing.
    if (length(results$failed_contrasts) > 0) {
        # VAL-1258: a comparison the model cannot estimate is named with its reason; other failures by name
        refused <- vapply(results$failed_contrasts, function(errors) {
            all(startsWith(as.character(unlist(errors)), "The comparison "))
        }, logical(1))
        if (any(refused)) {
            reasons <- unique(as.character(unlist(results$failed_contrasts[refused])))
            omicDaNotTested(session)(reasons)
            shiny::showNotification(paste(reasons, collapse = " "), type = "warning", duration = NULL, id = "da_not_tested")
        }
        if (any(!refused)) {
            shiny::showNotification(sprintf("%s failed for: %s", omicDaTerm(da, TRUE),
                paste(names(results$failed_contrasts)[!refused], collapse = ", ")), type = "warning", duration = NULL)
        }
    }
    choices <- list()
    long <- results[[long_table]]
    if (!is.null(long)) {
        contrasts <- unique(long$friendly_name)
        if (length(contrasts) == 0) contrasts <- unique(long$comparison)
        for (id in c("volcano_contrast", "heatmap_contrast", "table_contrast")) {
            shiny::updateSelectInput(session, id, choices = contrasts, selected = contrasts[1])
        }
        single <- identical(da$assays, "single")
        assays <- unique(long$assay)
        if (is.null(assays) && single) assays <- names(results$significant_counts)
        shiny::updateSelectInput(session, "volcano_assay", choices = c("Combined", assays),
            selected = if (length(assays)) assays[[1L]] else "Combined")
        shiny::updateSelectInput(session, "heatmap_assay", choices = c("Combined", assays), selected = "Combined")
        shiny::updateSelectInput(session, "table_assay", choices = c("All", unique(long$assay)), selected = "All")
        logger::log_info(sprintf("   Updated dropdowns: %d contrasts, %d assays", length(contrasts), length(assays)))
        choices <- list(contrastChoices = contrasts, assayChoices = c("Combined", assays),
            tableAssayChoices = c("All", unique(long$assay)))
    }
    logger::log_info("   Writing DA results to disk...")
    # The export's notices are held until "complete" has been said or withheld, so that they follow it as they did.
    held <- list()
    hold <- function(...) held[[length(held) + 1L]] <<- list(...)
    export <- if (!is.null(export)) omicDaReportExport(export, experimentPaths, da, hold) else
        exportOmicDaInProcess(workflowData, experimentPaths, da, binding, hold)
    # KIT-243 (part D): the publication completed on either path, so its marker is cleared.
    if (identical(export$status, "completed")) clearWorkflowDaPublicationPending(experimentPaths)
    # Results that are not on disk are said, lastingly, and the step is not marked done; the page keeps its tables.
    unsaved <- if (identical(export$status, "error")) {
        noteWorkflowDaUnsaved(experimentPaths, binding$omic_type, workflowData$design_matrix$group, export$detail %||% export$message)
    }
    if (is.null(unsaved)) clearDaUnsaved(tab) else noteDaRunUnsaved(tab, workflowData, unsaved)
    # "Complete" is said only when no result file failed to be written.
    if (!identical(export$status, "error")) shiny::showNotification(omicDaCompleteText(da), type = "message", duration = 5)
    for (note in held) do.call(shiny::showNotification, note)
    if (identical(export$status, "error")) {
        status <- workflowData$tab_status
        status[[da$status_key]] <- "pending"
        workflowData$tab_status <- status
        workflowData$comparisons_tested <- NULL
    }
    invisible(c(choices, list(export = export)))
}

#' The completion pop-up's words, in the omic's own term (`omicDaTerm()`).
#' @noRd
omicDaCompleteText <- function(da) sprintf("%s analysis complete!", omicDaTerm(da, TRUE))

#' The running pop-up's words, in the omic's own term (`omicDaTerm()`).
#' @noRd
omicDaRunningText <- function(da) sprintf("Running %s analysis...", omicDaTerm(da))

#' Whether the omic's DA export writes heatmaps with the results: the omics with a heatmap tab do (lipidomics,
#' metabolomics: `Heatmaps/` and the combined PDF), except transcriptomics, whose are saved with 'Save Heatmap' only.
#' @noRd
omicDaSavesHeatmaps <- function(da) "heatmap" %in% names(da$tabs) && !identical(da$views$heatmap$save_prefix, "trx_")

#' The in-process export (D4): the binding's `<prefix>_da_publication` run here on the head, reported as the worker's.
#' Unset output directories skip it (mod_lipid_da_analysis_helpers.R:347-349 at 2269a45f).
#' @noRd
exportOmicDaInProcess <- function(workflowData, experimentPaths, da, binding, notify = shiny::showNotification) {
    if (is.null(experimentPaths$da_output_dir) || is.null(experimentPaths$publication_graphs_dir)) {
        logger::log_warn("   Output directories not configured, skipping file output")
        return(list(status = "skipped", success = FALSE))
    }
    # KIT-243 (S3): the earlier files under this DA's names removed first; a failure is the export's warning.
    display <- tryCatch({
        removeWorkflowDaOwnFigures(workflowData$state_manager, experimentPaths, binding$omic_type)
        runWorkflowOmicsPublicationInProcess(binding, workflowData$state_manager, paste0(binding$prefix, "_da_publication"),
            list(), experimentPaths)
    }, error = function(e) list(success = FALSE, message = conditionMessage(e)))
    if (is.function(da$run$export_report)) display <- da$run$export_report(display)
    omicDaReportExport(display, experimentPaths, da, notify)
}

#' The export's notice, naming heat maps only when their files were written (G2-09); a heat map that was expected and is
#' not on disk is said.
#' @noRd
omicDaReportExport <- function(export, experimentPaths, da, notify = shiny::showNotification) {
    expected <- omicDaSavesHeatmaps(da)
    graphs <- experimentPaths$publication_graphs_dir
    written <- expected && (is.null(graphs) || length(list.files(file.path(graphs, "Heatmaps"))) > 0L)
    reportWorkflowOmicsDaExport(export, notify, heatmaps = written, heatmaps_missing = expected && !written,
        analysis = omicDaTerm(da, capital = TRUE))
}

# ------------------------------------------------------------------------------------------------
# The session load and Save Heatmap.
# ------------------------------------------------------------------------------------------------

#' The load button. The window's own latest export with nothing changed since is already open and nothing is touched.
#' Any other file is asked about first where the window holds an analysis or unsaved Design entries (G2-06).
#' @noRd
registerOmicDaSessionLoad <- function(input, session, workflowData, tab, experimentPaths, da, binding, experiment_label = NULL) {
    # VAL-1254: an omic that offers a choice of session file registers it here.
    chooser <- if (is.function(da$session_load$register)) da$session_load$register(input, session)
    chosen <- function() if (!is.null(chooser)) chooser() else list(ok = TRUE)
    load <- function(path, ask = NULL) {
        loadOmicDaSession(session, workflowData, tab, experimentPaths, da, binding, path, ask = ask,
            open_project = experiment_label)
    }
    asked <- new.env(parent = emptyenv()) # `path`: the file the question was about
    question <- function(path, origin, replaces) function() {
        asked$path <- path
        shiny::removeNotification("loading_session")
        shiny::showModal(daSessionReplaceModal(session$ns, paste(c(origin,
            if (replaces) daSessionReplaceText(!is.null(tab$da_results_list)),
            daSessionUnsavedText(session, binding$omic_type), "Load it?"), collapse = " ")))
        TRUE
    }
    shiny::observeEvent(input$load_filtered_session, {
        if (workflowPressRefused(session, any_step = TRUE)) return(invisible(NULL))
        choice <- chosen()
        # KIT-380: a refused typed path loads nothing.
        if (!isTRUE(choice$ok)) return(invisible(NULL))
        directory <- omicsDaSessionDir(experimentPaths)
        if (omicsSessionFileIsOpen(workflowData, choice$path, experimentPaths, da$session_load$file)) {
            shiny::showNotification("This analysis is already open, so there is nothing to load.", type = "message",
                duration = 8)
            return(invisible(NULL))
        }
        replaces <- daSessionWindowHoldsWork(session, workflowData, tab$da_results_list, binding$omic_type)
        # The file the load would read: the chosen one, else the project's latest export.
        path <- choice$path %||% if (!is.null(directory)) omicsSessionDefaultFile(directory, da$session_load$file)
        origin <- sessionOriginQuestion(path, experiment_label, directory)
        # Asked only once the load has found that it may go ahead and moves nothing; where files would be moved it asks
        # about that instead, and a refused file asks nothing.
        load(choice$path, ask = if (replaces || !is.null(origin)) question(choice$path, origin, replaces))
    })
    shiny::observeEvent(input$confirm_load_session, {
        shiny::removeModal()
        if (workflowPressRefused(session, any_step = TRUE)) return(invisible(NULL))
        if (identical(load(asked$path)$status, "success")) clearOmicDaResults(workflowData, tab, da)
    })
}

#' The results on the page are of the analysis a load has replaced.
#' @noRd
clearOmicDaResults <- function(workflowData, tab, da) {
    clearDaUnsaved(tab)
    if (is.null(shiny::isolate(tab$da_results_list))) return(invisible(NULL))
    tab$da_results_list <- NULL
    tab$analysis_complete <- FALSE
    status <- shiny::isolate(workflowData$tab_status)
    status[[da$status_key]] <- "pending"
    workflowData$tab_status <- status
    invisible(NULL)
}

#' What a session load does to an open analysis. Every omic's load asks this only where it moves no result file; a
#' load that would move files asks its own question.
#' @param results Whether differential results are on the page.
#' @noRd
daSessionReplaceText <- function(results = TRUE) {
    # DRAFT wording for the owner.
    paste("Loading the saved data replaces the analysis that is open.", if (results)
        "Your differential results on this page will be cleared; the files already saved in the project folder stay." else
        "The files already saved in the project folder stay.")
}

#' Said before a load where the Design page holds entries that are not saved, else NULL.
#' @noRd
daSessionUnsavedText <- function(session, omic_type) {
    unsaved <- session$userData[[paste0("omics_design_unsaved_", omic_type)]]
    # DRAFT wording for the owner.
    if (is.function(unsaved) && isTRUE(unsaved())) "Entries on the Design page that are not saved will be lost."
}

#' Whether a session load has something to replace: differential results, an analysis or unsaved Design entries.
#' @noRd
daSessionWindowHoldsWork <- function(session, workflowData, results, omic_type) {
    manager <- shiny::isolate(workflowData$state_manager)
    !is.null(results) || inherits(manager, "DIAStateAdapter") && is.function(manager$getHistory) &&
        length(setdiff(unlist(manager$getHistory()), "initial")) > 0L ||
        !is.null(daSessionUnsavedText(session, omic_type))
}

#' The question before a session load replaces an analysis that has results (every omic with the load button).
#' @noRd
daSessionReplaceModal <- function(ns, text) {
    shiny::modalDialog(title = "Load the saved data?", shiny::p(text), easyClose = TRUE,
        footer = shiny::tagList(shiny::modalButton("Cancel"),
            shiny::actionButton(ns("confirm_load_session"), "Load it", class = "btn-primary")))
}

#' The load button: the core's session load (`loadWorkflowOmicsDaSession`, in the module's reactive domain for the
#' legacy adoption), then the selectors, the formula and the notices (mod_lipid_da_session_helpers.R at 2269a45f).
#' @noRd
loadOmicDaSession <- function(session, workflowData, tab, experimentPaths, da, binding, chosen = NULL, replace = FALSE,
    ask = NULL, open_project = NULL) {
    logger::log_info("=== LOAD FILTERED SESSION BUTTON CLICKED ===")
    reading <- function() shiny::showNotification("Loading filtered session...", id = "loading_session", duration = NULL)
    res <- if (is.function(da$session_load$handler)) {
        do.call(da$session_load$handler, c(list(session, workflowData, tab, experimentPaths, chosen, reading),
            if (replace) list(replace = TRUE), if (!is.null(ask)) list(ask = ask)))
    } else {
        loadOmicsSessionFile(session, binding, workflowData, tab, experimentPaths, da$session_load, chosen, reading,
            replace = replace, ask = ask, open_project = open_project)
    }
    if (identical(res$status, "asked")) return(invisible(res))
    # VAL-1254: a load that would set files of this project aside asks first (`loadTrxDaSession`).
    if (identical(res$status, "confirm")) {
        shiny::removeNotification("loading_session")
        message <- res$message
        unsaved <- daSessionUnsavedText(session, binding$omic_type)
        if (!is.null(unsaved)) message <- sub("Load it[?]$", paste(unsaved, "Load it?"), message)
        askOmicDaSessionReplace(session, message, replaces = !isFALSE(res$replaces), load = function() {
            loadOmicDaSession(session, workflowData, tab, experimentPaths, da, binding, chosen, replace = TRUE,
                open_project = open_project)
        })
        return(invisible(res))
    }
    if (identical(res$status, "missing")) {
        shiny::showNotification(res$message, type = "error", duration = 5)
        return(invisible(res))
    }
    if (identical(res$status, "success")) {
        setDaRunState(tab, "refusal", NULL)
        clearDaUnsaved(tab)
        omicDaForgetNotTested(session)
        dropOmicsPendingImport(workflowData)
    }
    if (!is.null(res$contrast_choices)) {
        for (id in c("volcano_contrast", "heatmap_contrast", "table_contrast")) {
            shiny::updateSelectInput(session, id, choices = res$contrast_choices, selected = res$contrast_choices[1])
        }
    }
    if (!is.null(res$assay_choices)) {
        shiny::updateSelectInput(session, "volcano_assay", choices = res$assay_choices)
        shiny::updateSelectInput(session, "heatmap_assay", choices = res$assay_choices)
        shiny::updateSelectInput(session, "table_assay", choices = res$table_assay_choices)
    }
    if (identical(res$status, "success") && isTRUE(res$check_limits)) {
        input <- tryCatch(session$input, error = function(error) NULL)
        tab$session_filled <- omicsDaApplyLoadedLimits(input, session, shiny::isolate(tab$session_filled),
            res$limits, res$record_limits, defaults = list(da_q_val_thresh = da$threshold$value %||% 0.05,
            treat_lfc_cutoff = da$lfc$value %||% 0),
            formula = if (isTRUE(res$formula_unrecorded)) list(shown = res[["formula"]]),
            method_box = isTRUE(da$significance_choice))
    }
    if (!is.null(res[["formula"]])) {
        shiny::updateTextAreaInput(session, "formula_string", value = res[["formula"]])
        tab$session_filled$formula_string <- res[["formula"]]
    }
    if (!is.null(res$ask_formula)) askOmicsDaFormula(session$input, session, res$ask_formula, function(formula) {
        tab$formula_from_s4 <- formula
        tab$session_filled$formula_string <- formula
        workflowData$config_list <- setOmicsDesignFormula(shiny::isolate(workflowData$config_list), formula)
        writeOmicsDaFormulaIni(experimentPaths$source_dir, shiny::isolate(workflowData$config_list))
        shiny::updateTextAreaInput(session, "formula_string", value = formula)
    })
    if (identical(res$status, "success")) workflowData$session_control_list <- workflowData$ruv_control_list
    shiny::removeNotification("loading_session")
    if (!is.null(res$formula_note)) shiny::showNotification(res$formula_note, type = "message", duration = 15)
    if (!is.null(res$results_not_shown)) shiny::showNotification(res$results_not_shown, type = "warning", duration = NULL)
    if (identical(res$status, "success")) clearOmicDaResults(workflowData, tab, da)
    if (identical(res$status, "success")) {
        markSessionExported(workflowData) # the loaded work is the file's
        showOmicDaLoadedDesign(workflowData, res[["formula"]], res[["design_renames"]])
        showOmicSessionLoadedNotice(session, res$message %||% "Session loaded successfully!",
            if (is.null(res$message)) 3 else 15)
    } else {
        # VAL-1254: a session archive's refusals are whole sentences; the .rds read keeps the earlier wording.
        shiny::showNotification(if (isTRUE(res$plain)) res$message else if (isTRUE(res$unchanged))
            paste("The saved session could not be loaded. Your open analysis is unchanged.", res$message) else
            paste("Error loading session:", res$message), type = "error", duration = 10)
    }
    invisible(res)
}

#' Save Heatmap (mod_lipid_da_export_helpers.R at 2269a45f): the heatmap last drawn, its clusters and its parameters,
#' under the group's file prefix.
#' @noRd
saveOmicDaHeatmap <- function(input, tab, experimentPaths, da) {
    plot <- tab$current_heatmap_plot
    clusters <- tab$current_row_clusters
    logger::log_info("Save Heatmap button clicked")
    say <- function(text, type, duration) shiny::showNotification(text, type = type, duration = duration)
    if (is.null(plot)) {
        say(if (isTRUE(tab$heatmap_not_drawn)) {
            paste("There is no heat map to save: it could not be drawn. The Technical log may give the reason. Once the",
                "heat map shows on this tab, press 'Save Heatmap'.")
        } else {
            paste("There is no heat map to save. Run the differential analysis and wait until the heat map shows on this",
                "tab, then press 'Save Heatmap'.")
        }, "warning", 10)
        return(invisible(NULL))
    }
    if (is.null(experimentPaths$publication_graphs_dir)) {
        say("The heat map was not saved: this project has no folder for figures. Set up the project again, then save it.",
            "error", NULL)
        return(invisible(NULL))
    }
    params <- list(contrast = input$heatmap_contrast, top_n = input$heatmap_top_n, clustering_method = input$heatmap_cluster_method,
        distance_method = input$heatmap_distance_method, cluster_rows = input$heatmap_clustering %in% c("both", "row"),
        cluster_cols = input$heatmap_clustering %in% c("both", "column"), scaling = input$heatmap_scaling,
        color_scheme = input$heatmap_color_scheme, tree_cut_method = input$heatmap_tree_cut_method,
        n_clusters = input$heatmap_n_clusters, cut_height = input$heatmap_cut_height,
        min_cluster_size = input$heatmap_min_cluster_size)
    prefix <- omicDaHeatmapSavePrefix(da$views$heatmap$save_prefix, input$heatmap_contrast)
    saved <- tryCatch(save_heatmap_products(heatmap_obj = plot, row_clusters = clusters, params_list = params,
        output_dir = experimentPaths$publication_graphs_dir, file_prefix = prefix), error = function(e) {
        logger::log_error(logger::skip_formatter(paste("Save Heatmap failed:", conditionMessage(e))))
        NULL
    })
    said <- omicDaHeatmapSavedText(saved, file.path(experimentPaths$publication_graphs_dir, "Heatmap"))
    say(said$text, said$type, if (said$type == "message") 10 else NULL)
    invisible(list(params = params, prefix = prefix))
}

#' What Save Heatmap says, from the files it wrote: the full folder, or what was not written and what to do.
#' @param saved The value of `save_heatmap_products()`, or NULL when it stopped.
#' @param folder The folder the files go to.
#' @return A list: `text` and the notification `type`.
#' @noRd
omicDaHeatmapSavedText <- function(saved, folder) {
    if (length(saved$written) && !length(saved$failed)) {
        clusters <- any(endsWith(saved$written, "_clusters.csv"))
        return(list(type = "message", text = sprintf("Saved the heat map (PNG and PDF)%s to %s",
            if (clusters) ", its settings and its clusters" else " and its settings", folder)))
    }
    missing <- if (length(saved$failed)) paste("Not written:", paste(basename(saved$failed), collapse = ", ")) else
        "No file was written"
    list(type = "error", text = sprintf(paste("The heat map was not saved completely. %s. Folder: %s. Check that this",
        "folder can be written to and that the disk has free space, close these files if another program has them open,",
        "then press 'Save Heatmap' again."), missing, folder))
}

#' The file prefix of a heatmap saved with Save Heatmap (KIT-212: made callable so the Summary can tell a saved heatmap's
#' contrast; the name is unchanged): the group's prefix and the contrast, every other character an underscore.
#' @param save_prefix The group's `views$heatmap$save_prefix` (`prot_`, `lipid_`, `metab_`).
#' @param contrast The heatmap's contrast.
#' @noRd
omicDaHeatmapSavePrefix <- function(save_prefix, contrast) gsub("[^A-Za-z0-9_]", "_", paste0(save_prefix, contrast))

# ------------------------------------------------------------------------------------------------
# The plugin registry: an omic whose group names `plugins` (proteomics, KIT-106 W5, D5).
# ------------------------------------------------------------------------------------------------

#' The tab's reactive values when the group has plugins: proteomics' (mod_prot_da_server.R:21-30 at fe97aac1), which
#' its plugins read and write.
#' @noRd
omicDaPluginTabState <- function() {
    withDaRunState(shiny::reactiveValues(da_results_list = NULL, contrasts_available = NULL, analysis_complete = FALSE,
        volcano_plot_identity = NULL, current_s4_object = NULL, formula_from_s4 = NULL, current_row_clusters = NULL,
        current_col_clusters = NULL))
}

#' G1-07: the DA tab after the analysis was started again. What a session load filled into the boxes is kept: the new
#' import that started it again puts those boxes back (`registerOmicDaSessionReset`).
#' @noRd
restartOmicDaState <- function(tab, session = NULL) {
    fields <- names(shiny::isolate(shiny::reactiveValuesToList(tab)))
    for (field in setdiff(fields, c("analysis_complete", "session_filled"))) tab[[field]] <- NULL
    tab$analysis_complete <- FALSE
    # The line about a refused run is of the analysis that was started again, or undone.
    setDaRunState(tab, "refusal", NULL)
    clearDaUnsaved(tab)
    setDaRunState(tab, "shown", NULL)
    if (!is.null(session)) omicDaForgetNotTested(session)
    invisible(tab)
}

#' The server of an omic whose group has plugins (mod_prot_da_server.R:9-57 at fe97aac1): its `init`, `load` and `run`
#' plugins, each looked up by name when called (`omicGuiFunction`), with their signatures unchanged; the frame's
#' registrations of the group's outputs between them, in the order the omic's server made them. Kernel placement is the
#' run plugin's (KIT-111 to 113). Recorded divergence: the server's six console `cat()` lines on entry are not written.
#' @return The tab's reactive values.
#' @noRd
runOmicDaPluginServer <- function(input, output, session, workflowData, experimentPaths, omicType, experimentLabel, da,
    selectedTab) {
    tab <- omicDaPluginTabState()
    onOmicAnalysisRestart(workflowData, function() restartOmicDaState(tab, session), da$status_key) # G1-07, G3-01
    omicGuiFunction(da$plugins[["init"]])(input, output, session, tab, workflowData, selectedTab)
    registerOmicDaPluginTextOutputs(output, tab, da, workflowData, input)
    registerOmicDaPage(session, output, input, tab, workflowData, da, NULL)
    registerOmicDaPreRunWarnings(output, workflowData, omicType, input, omicDaNotTested(session))
    registerOmicDaSessionReset(input, session, workflowData, tab)
    # the box holds the design's formula before there is anything to run, as it does for lipidomics and metabolomics
    registerOmicDaDesignFormula(session, workflowData, shown = function() input$formula_string %||% da$model$default)
    registerOmicDaRouteWording(session, workflowData)
    omicGuiFunction(da$plugins[["load"]])(input, output, session, tab, workflowData, experimentPaths)
    omicGuiFunction(da$plugins[["run"]])(input, output, session, session$ns, tab, workflowData, experimentPaths,
        omic_type = omicType, experiment_label = experimentLabel)
    registerOmicDaPluginVolcanoOutputs(output, input, tab, experimentPaths, da)
    registerOmicDaPluginHeatmapOutputs(output, input, tab, experimentPaths, da)
    registerOmicDaPluginTableOutputs(output, input, tab, da)
    tab
}

#' The wording of the fold-change cutoff on the DIA with limpa route (A10). limpa's test is against zero change and has no
#' fold-change step, so the cutoff only filters the significant lists and colours the volcano afterwards; it is not part
#' of the test and does not change a p-value. DRAFT WORDING FOR THE OWNER.
#' @noRd
omicDaLimpaLfcLabel <- function() "Fold-change cutoff (marks results; not part of limpa's test):"

#' Say so on the cutoff's label when the workflow is DIA with limpa.
#' @noRd
registerOmicDaRouteWording <- function(session, workflowData) {
    shiny::observe({
        workflowData$state_update_trigger
        manager <- workflowData$state_manager
        if (is.environment(manager) && identical(manager$workflow_type, "DIA_LIMPA")) {
            shiny::updateNumericInput(session, "treat_lfc_cutoff", label = omicDaLimpaLfcLabel())
        }
    })
    invisible(NULL)
}

#' Whether the session holds no normalised proteomics table (before the normalisation, or after it was undone).
#' @noRd
protDaNotNormalised <- function(manager) {
    inherits(manager, "DIAStateAdapter") &&
        !isTRUE(manager$current_state %in% c("normalized", "ruv_corrected", "ruv_covariates", "correlation_filtered"))
}

#' What a press says then; the status says the same.
#' @noRd
protDaNotNormalisedText <- function() "No data is loaded yet. Finish the Normalisation tab, then come back here."

#' Whether the proteomics table is still the one before the correlation filter was applied or skipped. A normalised table
#' is, on every route; a RUV-corrected one too, except on DIA with limpa, where RUV follows the filter.
#' @noRd
protDaCorrelationPending <- function(manager) {
    if (!is.environment(manager)) return(FALSE)
    before <- if (identical(manager$workflow_type, "DIA_LIMPA")) "normalized" else c("normalized", "ruv_corrected")
    isTRUE(manager$current_state %in% before)
}

#' The sentence for a differential analysis asked for before the correlation filter was applied or skipped (every omic
#' that has the filter; the omics' `status_waiting` says the same).
#' @noRd
protDaCorrelationPendingText <- function() {
    "Not ready yet: finish the Normalisation tab first (run it, then apply or skip the correlation filter)."
}

#' The sentence when the proteomics table the tab would test has no sample left (a correlation filter that removed all
#' of them, saved so), else NULL. Only the state's design and column names are read.
#' @noRd
protDaNoSamplesText <- function(manager) {
    if (!is.environment(manager) || is.null(manager$current_state)) return(NULL)
    state <- manager$current_state
    data <- tryCatch(readDIAStateGuiMetadata(manager, state), error = function(error) {
        logger::log_debug(paste("The samples of the current state could not be read:", conditionMessage(error)))
        NULL
    })
    if (omicDaNoSamples(data)) omicDaNoSamplesText(state)
}

#' What keeps the Run button from working: a step holding the application, the correlation filter not yet applied or
#' skipped, and, on DIA with limpa, a RUV-III covariates request that failed or was chosen and not computed yet (A26).
#' NULL when nothing does.
#' @return The text naming the RUV step, or NULL.
#' @noRd
omicDaPluginRunBlocker <- function(workflowData) {
    # read as dependencies, so the status and the button follow the Normalization tab
    workflowData$state_update_trigger
    workflowData$ruv_correction_selected
    workflowData$ruv_run_failed
    busy <- workflowDaBusyText(workflowSessionRunningStep(shiny::getDefaultReactiveDomain()))
    if (!is.null(busy)) return(busy)
    empty <- protDaNoSamplesText(workflowData$state_manager)
    if (!is.null(empty)) return(empty)
    if (protDaCorrelationPending(workflowData$state_manager)) return(protDaCorrelationPendingText())
    if (protNormRuvFailed(workflowData)) return(protNormRuvFailedTexts()$da)
    if (protNormRuvPendingForDa(workflowData)) return(protNormRuvPendingText())
    NULL
}

#' Proteomics: why the run would refuse the design in use for the formula in the box (a sample with no value in one of
#' its columns), or NULL. The same check and message as lipidomics and metabolomics.
#' @noRd
omicDaPluginDesignRefusal <- function(workflowData, formula) {
    head <- omicsHeadStateDesign(workflowData$state_manager)
    if (is.null(head)) return(NULL)
    omicsDaDesignValuesPageText(omicsDaDesignValuesRefusal(head$design, formula, list(), head$slots$sample_id %||% "Run"))
}

#' The contrasts and the status, as text (mod_prot_da_handlers_init.R:318-336 at fe97aac1).
#' @noRd
registerOmicDaPluginTextOutputs <- function(output, tab, da, workflowData = NULL, input = NULL) {
    output$contrasts_display <- shiny::renderText({
        tab$analysis_complete
        # without a saved comparison there is nothing to list: what is missing is said instead (29 Dec 2026)
        none <- !is.null(workflowData) && !NROW(workflowData$contrasts_tbl)
        texts <- da$texts
        if (none) texts[["contrasts_none"]] <- protDaNoComparisonText()
        omicsDaSampleRoleNote( # VAL-1253
            omicDaNextRunContrasts(daAllPairsNote(diaDaContrastsView(
                if (!none || isTRUE(tab$analysis_complete)) tab$contrasts_available,
                if (none && isTRUE(tab$analysis_complete)) daComparedText(texts, tab$da_results_list) else texts),
                tab$da_results_list, !is.null(workflowData)),
                omicDaComparisonsChanged(tab, workflowData)),
            if (!is.null(workflowData)) workflowData$design_matrix, if (!is.null(workflowData)) workflowData$config_list)
    })
    output$da_status <- shiny::renderText({
        # While another step holds the application, that is what is said. The differential analysis' own steps leave the
        # status as it is: the browser's confirmation of the publication reads it.
        busy <- workflowDaBusyText(workflowSessionRunningStep(shiny::getDefaultReactiveDomain()))
        if (!is.null(busy) && !identical(busy, workflowBusyTexts()$da)) return(paste0("[NOT READY] ", busy))
        # After a run the number is that run's: the offered list follows the design as it is now.
        analysed <- if (isTRUE(tab$analysis_complete)) NROW(tab$da_results_list$contrasts) else 0L
        shown <- diaDaStatusView(tab$analysis_complete,
            if (analysed) seq_len(analysed) else tab$contrasts_available, da$texts,
            ready = !is.null(tab$current_s4_object),
            blocker = if (!is.null(workflowData) && is.null(busy)) omicDaPluginRunBlocker(workflowData) %||%
                # one reason, in the order of the run button's: a missing comparison before a missing design value
                if (!is.null(tab$current_s4_object) && NROW(workflowData$contrasts_tbl))
                    omicDaPluginDesignRefusal(workflowData, input$formula_string))
        if (!isTRUE(tab$analysis_complete) && !is.null(tab$current_s4_object) && !is.null(workflowData) &&
                !NROW(workflowData$contrasts_tbl) && is.null(omicDaPluginRunBlocker(workflowData))) {
            shown <- paste0("[NOT READY] ", protDaNoComparisonText())
        }
        if (isTRUE(tab$analysis_complete)) {
            shown <- omicDaOutdatedStatus(omicDaCompleteStatus(shown, omicDaComparisonsChanged(tab, workflowData),
                omicDaRunLabel(da), !NROW(workflowData$contrasts_tbl)), workflowData)
        }
        view <- daRunRefusalView(shown, tab, workflowData, daRunShownSettings(tab$da_results_list))
        # A run of the proteomics plugin that could not be saved puts nothing on the page: what is there is the earlier one's.
        unsaved <- daRunState(tab)$unsaved
        if (is.null(unsaved)) return(view)
        paste(unsaved, if (is.null(tab$da_results_list)) "There are no results on this page." else
            daEarlierResultsSentence(daRunShownSettings(tab$da_results_list)), sep = "\n\n")
    })
    if (!is.null(workflowData)) registerDaRunRefusalReset(tab, workflowData)
    invisible(output)
}

#' The proteomics contrasts list, headed, over results made before 29 Dec 2026 without saved comparisons, by what they
#' compare.
#' @noRd
daAllPairsNote <- function(text, results = NULL, workflow = TRUE) {
    if (!workflow || !identical(results$schema, "dia.da_results.v1") || !isTRUE(results$comparisons_generated)) return(text)
    count <- NROW(results$contrasts)
    paste(sprintf(paste("The results shown compare every pair of groups, because the design had no comparisons when the",
        "analysis was run (%d comparison%s)."), count, if (count == 1L) "" else "s"), text, sep = "\n")
}

#' Without a saved comparison, what the results on the page compare, before what is missing. A run made before the
#' every-pair mark (26 Dec 2026) has no other line saying so. DRAFT wording.
#' @param texts The group's `texts`, `contrasts_none` already the sentence. @param results The tab's results.
#' @noRd
daComparedText <- function(texts, results) {
    table <- results$contrasts
    if (!NROW(table) || isTRUE(results$comparisons_generated)) return(texts)
    compared <- as.character(table$friendly_names %||% table$contrasts)
    texts[["contrasts_none"]] <- paste(sprintf("The results shown compare: %s.", paste(compared, collapse = ", ")),
        texts[["contrasts_none"]], sep = "\n")
    texts
}

#' Whether the results on the page are of another list of comparisons than the design holds now. A run that compared
#' every pair, because the design had none, differs once the design has some.
#' @param tab The tab's values.
#' @param workflowData The workflow bus, or NULL.
#' @return TRUE or FALSE; FALSE without results or when the run's list cannot be read.
#' @noRd
omicDaComparisonsChanged <- function(tab, workflowData) {
    if (is.null(workflowData) || !isTRUE(tab$analysis_complete)) return(FALSE)
    design <- workflowData$contrasts_tbl
    tryCatch({
        analysed <- workflowDaComparisons(workflowData)
        # no comparisons now: proteomics says "removed" only of a run seen here to have had them
        if (!NROW(design) && isTRUE(attr(analysed, "proteomics"))) {
            context <- workflowData$state_manager$.context
            if (is.null(context$listed_da_run) || !identical(context$listed_da_run, context$snapshot$da_results)) return(FALSE)
        }
        !is.null(analysed) && workflowComparisonsDiffer(design, analysed)
    }, error = function(e) {
        logger::log_warn(logger::skip_formatter(paste("The run's comparisons could not be read:", conditionMessage(e))))
        FALSE
    })
}

#' The design's comparisons, headed when the results on the page are of other ones (DRAFT wording).
#' @noRd
omicDaNextRunContrasts <- function(text, changed) if (changed) paste("For the next run:", text, sep = "\n") else text

#' The status of a finished analysis, with a line when the comparisons have changed since (DRAFT wording).
#' @noRd
omicDaCompleteStatus <- function(text, changed, button, removed = FALSE) {
    if (!changed) return(text)
    if (removed) {
        return(paste(text, "The comparisons were removed after this run: these results are for the earlier list.",
            sep = "\n\n"))
    }
    paste(text, sprintf(paste("The comparisons were changed after this run: these results are for the earlier list.",
        "Press '%s' to analyse the new one."), button), sep = "\n\n")
}

#' The running step the lipid, metabolite and RNA Run button has to wait for, or NULL. A quiet picture of the same omic
#' (`workflowManagedQuietStale`) does not count: the omic's runner takes the press and runs it after the picture.
#' @noRd
omicDaHoldingStep <- function(session, omic_type) {
    running <- workflowSessionRunningStep(session)
    if (!is.null(running) && identical(running$label, paste(omic_type, "step")) && workflowManagedQuietStale(running$operation)) {
        return(NULL)
    }
    running
}

#' The volcano (mod_prot_da_render_volcano.R at fe97aac1): the opt-in CP08 capture, the interactive volcano built when
#' its box is ticked (D3; the DA-time page), and the static volcano, whose alt text is the managed publication's plot
#' identity (KIT-019).
#' @noRd
registerOmicDaPluginVolcanoOutputs <- function(output, input, tab, experimentPaths, da) {
    # --- TESTTHAT CHECKPOINT CP08 (see test-prot-08-volcano.R) ---
    shiny::observeEvent(list(input$volcano_contrast, tab$da_results_list), {
        shiny::req(input$volcano_contrast, tab$da_results_list)
        .capture_checkpoint(list(
            da_results_list = tab$da_results_list,
            selected_contrast = input$volcano_contrast,
            da_q_val_thresh = input$da_q_val_thresh,
            args_row_id = diaGuiProteinKey(tab$current_s4_object)
        ), "cp08", "volcano_input")
    }, ignoreInit = TRUE)
    output$volcano_glimma <- shiny::renderUI({
        shiny::req(isTRUE(input$volcano_interactive))
        diaDaVolcanoGlimmaView(tab$da_results_list, input$volcano_contrast, input$da_q_val_thresh, tab$current_s4_object,
            experimentPaths$da_output_dir, input$treat_lfc_cutoff)
    })
    shown <- shiny::reactive(diaDaStaticVolcanoView(tab$da_results_list, input$volcano_contrast, input$da_q_val_thresh,
        input$treat_lfc_cutoff, input$volcano_show_labels, input$volcano_label_top_n))
    output[[da$views$static_volcano$output]] <- shiny::renderPlot(alt = function() omicsVolcanoAlt(shown(),
        input$volcano_contrast, "proteins", sprintf("at %s < %s and log2 fold change of at least %s",
            daSignificanceShortLabel(daResultsSignificanceMethod(tab$da_results_list)), format(input$da_q_val_thresh),
            format(input$treat_lfc_cutoff))), shown())
    invisible(output)
}

#' The heatmap (mod_prot_da_render_heatmap.R at fe97aac1): the opt-in CP09 capture, the heatmap, the cluster summary
#' and the frame's Save Heatmap under the group's prefix.
#' @noRd
registerOmicDaPluginHeatmapOutputs <- function(output, input, tab, experimentPaths, da) {
    # --- TESTTHAT CHECKPOINT CP09 (see test-prot-09-heatmap.R) ---
    shiny::observeEvent(list(input$heatmap_contrast, tab$da_results_list), {
        shiny::req(input$heatmap_contrast, tab$da_results_list)
        plot_data_structure <- if (isDIAResultManifest(tab$da_results_list)) tab$da_results_list else list(
            da_proteins_long = tab$da_results_list$da_proteins_long,
            theObject = tab$da_results_list$theObject
        )
        .capture_checkpoint(list(
            da_results_list = plot_data_structure,
            selected_contrast = input$heatmap_contrast,
            top_n_genes = input$heatmap_top_n,
            clustering_method = input$heatmap_cluster_method,
            distance_method = input$heatmap_distance_method,
            cluster_rows = input$heatmap_clustering %in% c("both", "row"),
            cluster_cols = input$heatmap_clustering %in% c("both", "column"),
            scale_data = input$heatmap_scaling,
            color_scheme = input$heatmap_color_scheme,
            show_gene_names = input$heatmap_show_labels,
            da_q_val_thresh = input$da_q_val_thresh,
            tree_cut_method = input$heatmap_tree_cut_method,
            n_clusters = input$heatmap_n_clusters,
            cut_height = input$heatmap_cut_height,
            min_cluster_size = input$heatmap_min_cluster_size
        ), "cp09", "heatmap_input")
    }, ignoreInit = TRUE)
    heatmap <- shiny::reactive(diaDaHeatmapView(tab, input$heatmap_contrast, input$heatmap_top_n,
        input$heatmap_cluster_method, input$heatmap_distance_method, input$heatmap_clustering, input$heatmap_scaling,
        input$heatmap_color_scheme, input$heatmap_show_labels, input$da_q_val_thresh, input$heatmap_tree_cut_method,
        input$heatmap_n_clusters, input$heatmap_cut_height, input$heatmap_min_cluster_size, input$heatmap_show_dendro))
    omicDaRenderHeatmap(output, heatmap, function() omicsHeatmapAlt(input$heatmap_contrast, input$heatmap_top_n,
        "proteins"))
    output$cluster_summary <- shiny::renderPrint(diaDaClusterSummaryView(input$heatmap_tree_cut_method, tab$current_row_clusters))
    shiny::observeEvent(input$save_heatmap, saveOmicDaHeatmap(input, tab, experimentPaths, da))
    invisible(output)
}

#' The results table paged from the store, the summary statistics and the download (mod_prot_da_render_table.R at
#' fe97aac1).
#' @noRd
registerOmicDaPluginTableOutputs <- function(output, input, tab, da) {
    pager <- new.env(parent = emptyenv())
    output$da_results_table <- DT::renderDT(diaDaResultsTableView(tab$da_results_list, input$table_contrast,
        input$table_significance, input$da_q_val_thresh, input$treat_lfc_cutoff, input$table_max_rows, pager),
        server = TRUE, funcFilter = diaDisplayTableFilter(pager))
    output$da_summary_stats <- shiny::renderText(diaDaSummaryStatsView(tab$da_results_list, input$table_contrast,
        input$da_q_val_thresh, input$treat_lfc_cutoff))
    # The tab's results are read at each click, as the feature omics' download reads them.
    output$download_da_results <- shiny::downloadHandler(
        filename = function() paste0(da$download$stem, Sys.Date(), ".", da$download$extension),
        content = function(file) {
            if (is.null(tab$da_results_list)) omicDaNothingToDownload()
            diaDaDownloadContent(tab$da_results_list, file)
        })
    invisible(output)
}
