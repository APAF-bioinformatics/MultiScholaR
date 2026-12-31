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

# KIT-110 W2: the transcriptomics normalisation core, moved from R/mod_trx_norm.R (KIT-097) at d5244ffe. The tab's
# sequence: TMM and logCPM (`trx_tmm_logcpm`), the RUV grid (`trx_ruv_grid`, automatic as the notebook or manual), RUVs
# (`trx_ruvs`, the DA head), then the PCA and RLE at raw, TMM and RUVs, the CCA panels and the stage grid. The run and
# the reset are the omic's own handlers: they take the tab's settings and its `notify` and `setStatus` callbacks, and
# call no Shiny UI function (KIT-110 D4, D9). The managed sequence runs the same operations in the same order on the
# worker (KIT-075, 078, 082; D6). `runWorkflowOmicsManagedNormalisation` (ITSD, log2, between-sample, RUV-III) is not
# this sequence and is not reused.

#' The grid's parameters from the tab's inputs (KIT-095's declared names).
#' @noRd
trxNormGridParameters <- function(input) {
    number <- function(value, default) if (is.null(value) || !length(value) || is.na(value)) default else as.numeric(value)
    grid <- if (identical(input$ruv_mode, "manual")) {
        trxRuvGridParameters("manual", manual_k = as.integer(number(input$ruv_k, NA)), manual_percentage = number(input$ruv_percentage, NA))
    } else {
        trxRuvGridParameters("automatic", number(input$auto_percentage_min, 5), number(input$auto_percentage_max, 30),
            number(input$auto_percentage_step, 5), number(input$k_penalty_weight, 0.05))
    }
    # KIT-318 (VAL-643): only the choice of raw counts travels (the default request keeps today's identity).
    if (identical(input$ruv_estimation_counts, "raw")) grid$ruv_estimation_counts <- "raw"
    # KIT-129 fourth pass item 2: with the gate on, the RUV design section's choice travels with the grid's parameters,
    # and `trxNormRuvRequest` takes the design's alone; the seed only where the kernel estimates k (its canonical form).
    choice <- omicNormRuvDesignChoice(input, omicNormRuvRunTable("transcriptomics"), "transcriptomics")
    if (is.null(choice) || isTRUE(choice$legacy)) return(grid)
    c(grid, list(ruv_design = choice$ruv_design, ruv_k = choice$ruv_k, ruv_k_rule = choice$ruv_k_rule,
        ruv_control_ids = choice$ruv_control_ids, ruv_k_seed = if (identical(choice$ruv_k_rule, "num_sv_be")) choice$ruv_k_seed,
        ruv_batch_column = choice$ruv_batch_column))
}

#' What the lipid RUV QC renderers show for the one count table, from the grid product: the CCA panels, k, percentage,
#' separation, the number of inferred controls and the grid table. No count is held.
#' @noRd
trxNormRuvQcResult <- function(grid) {
    panels <- trxCcaPanels(grid$best, grid$grid_summary, length(grid$prelim_order))
    list(success = TRUE, cancor_plot = panels$grid$plot, best_k = grid$chosen$k, best_percentage = grid$chosen$percentage,
        separation_score = grid$best$separation_score, control_genes_index = rep(TRUE, length(grid$chosen$control_genes)),
        optimization_results = grid$grid_summary)
}

#' The figures and tables after RUVs (the stages' PCA and RLE, the CCA panels, the stage grid), in process.
#' @noRd
runTrxNormPublicationsInProcess <- function(manager, experiment_paths, addLog, gridValue = NULL) {
    for (stage in c("raw", "tmm", "ruvs")) {
        runWorkflowOmicsPublicationInProcess(transcriptomicsDeclarationBinding, manager, "trx_qc_figures", list(stage = stage),
            experiment_paths)
        addLog(trxNormFiguresLogText(stage, gridValue$chosen$k))
    }
    runWorkflowOmicsPublicationInProcess(transcriptomicsDeclarationBinding, manager, "trx_ruv_publication", list(), experiment_paths)
    runWorkflowOmicsPublicationInProcess(transcriptomicsDeclarationBinding, manager, "trx_composite_figure",
        list(figure = "normalization_comparison"), experiment_paths)
    addLog(trxNormPublicationsLogText(gridValue))
}

#' KIT-339 (T03): what the figures step wrote, for the log. The CCA panels and the grid workbook come only from the earlier
#' RUV grid; the declared design (the default) writes the comparison grid alone. DRAFT wording.
#' @param gridValue The grid step's value (`ruv_design` is set for a declared design).
#' @noRd
trxNormPublicationsLogText <- function(gridValue) {
    if (is.null(gridValue) || is.null(gridValue[["ruv_design", exact = TRUE]])) {
        "CCA panels, grid workbook and the normalisation comparison grid saved"
    } else {
        "The normalisation comparison grid saved"
    }
}

# ---------------------------------------------------------------------------------------------------------------
# The sequence.
# ---------------------------------------------------------------------------------------------------------------

#' The RUVs step on the products the tab ran (the commit of the managed sequence).
#' @noRd
trxNormRuvsStep <- function(logcpm, grid, k) {
    list(operation = "trx_ruvs", parameters = list(logcpm = logcpm, grid = grid), state_name = "trx_ruvs",
        description = if (k > 0L) sprintf("RUVs: W_1..W_%d added to the design", k) else
            "TMM normalisation; no unwanted variation removed")
}

#' The log line of the RUVs step: the factors added, or that nothing was removed.
#' @noRd
trxNormRuvsLogText <- function(k) {
    if (k > 0L) return(sprintf("RUVs applied: W_1..W_%d added to the design (state 'trx_ruvs')", k))
    "TMM normalisation done. No unwanted variation was removed."
}

#' The log line of one stage's figures. The last stage is the state the differential analysis reads; with no unwanted
#' factor it is not named after RUV.
#' @noRd
trxNormFiguresLogText <- function(stage, k) {
    if (identical(stage, "ruvs") && isTRUE(k == 0L)) return("PCA and RLE (after TMM; no unwanted variation removed) generated")
    sprintf("PCA and RLE (%s) generated", stage)
}

#' The managed sequence: the raw figures and TMM/logCPM, then the grid, then the RUVs commit and its figures. Each later
#' action names the products the earlier ones delivered, so each runs once those have. The arguments are the frame's
#' managed call (`runOmicNormPipeline`); `binding` and `manager` are not read.
#' @param settings The grid's parameters (`trxNormGridParameters`).
#' @noRd
runTrxNormManaged <- function(binding, runner, manager, settings, normData, config, addLog, finish, failed) {
    held <- new.env(parent = emptyenv())
    figures <- function(stage) omicsManagedProduct("trx_qc_figures", list(stage = stage), function(result) addLog(trxNormFiguresLogText(stage, held$k)))
    after_grid <- function() runner$run(list(
        omicsManagedCommit(trxNormRuvsStep(held$logcpm, held$grid, held$k), config, function(result) {
            # KIT-129 fourth pass items 3, 4: what the run did, with the RUVs step's check, for the RUV design section.
            omicNormSetRuvDesignResult(normData, trxRuvDesignResult(held$grid_value, result$value$outcomes), "transcriptomics")
            normData$ruv_corrected_obj <- result$stateReference
            addLog(trxNormRuvsLogText(held$k))
        }),
        figures("tmm"), figures("ruvs"), omicsManagedProduct("trx_ruv_publication", list(), function(result) invisible(NULL)),
        omicsManagedProduct("trx_composite_figure", list(figure = "normalization_comparison"),
            function(result) addLog(trxNormPublicationsLogText(held$grid_value)))), done = finish, failed = failed)
    request <- trxNormRuvRequest(settings)
    after_logcpm <- function() runner$run(list(omicsManagedProduct("trx_ruv_grid", c(list(logcpm = held$logcpm), request$design %||% settings), function(result) {
        held$grid <- result$reference$entity_id
        held$k <- result$value$chosen$k
        held$grid_value <- result$value
        # A declared design has no grid to show (KIT-129 integration item 1; its diagnostic is the panel's), and a grid of
        # an earlier run is not shown for it (fourth pass item 5).
        normData$ruv_optimization_results <- if (is.null(result$value[["ruv_design", exact = TRUE]])) list(counts = trxNormRuvQcResult(result$value)) else list()
        if (result$value$chosen$k > 0L) addLog(sprintf("RUV grid (%s): k = %d, %s%% inferred negative controls", result$value$mode, result$value$chosen$k, result$value$chosen$percentage))
    })), done = after_grid, failed = failed)
    runner$run(list(figures("raw"), omicsManagedProduct("trx_tmm_logcpm", list(), function(result) {
        held$logcpm <- result$reference$entity_id
        addLog("TMM factors and logCPM computed")
    })), done = after_logcpm, failed = failed)
    invisible(TRUE)
}

#' The sequence in process: RUVs on the head through the wrappers (`runTrxReferenceRuvs`), then the figures.
#' @param settings The grid's parameters (`trxNormGridParameters`).
#' @noRd
runTrxNormInProcess <- function(binding, manager, settings, normData, config, addLog, experimentPaths, finish, failed) {
    tryCatch({
        request <- trxNormRuvRequest(settings)
        run <- runTrxReferenceRuvs(manager, settings, config, design_parameters = request$design)
        omicNormSetRuvDesignResult(normData, trxRuvDesignResult(run$grid$value, run$value$outcomes), "transcriptomics")
        # KIT-129 fourth pass item 5: a declared design has no grid, and a grid of an earlier run is not shown for it.
        normData$ruv_optimization_results <- if (is.null(run$grid$value[["ruv_design", exact = TRUE]])) list(counts = trxNormRuvQcResult(run$grid$value)) else list()
        normData$ruv_corrected_obj <- run$reference
        addLog(trxNormRuvsLogText(run$grid$value$chosen$k))
        runTrxNormPublicationsInProcess(manager, experimentPaths, addLog, run$grid$value)
        finish()
    }, error = failed)
}

#' Run the tab's sequence on the worker (`run$managed`, with the omic's runner) or in process (`run$in_process`).
#' @param run `managed` and `in_process`, the sequence's two forms.
#' @param settings The grid's parameters (`trxNormGridParameters`).
#' @param notify `function(...)` with `shiny::showNotification`'s arguments.
#' @param setStatus `function(tab, value)` writing the tab's status.
#' @param on_failed `function()` run after a run that failed or was cancelled.
#' @noRd
runTrxNormalisation <- function(run, binding, manager, settings, normData, config, experimentPaths, addLog, notify, setStatus,
    on_failed = function() NULL) {
    force(manager)
    force(settings)
    normData$run_reason <- NULL
    # KIT-194: the run rule (a refusal, or the previous run's start selected) before anything moves (7.3). KIT-257: then
    # the earlier CCA panels and grid workbook are removed (a declared design does not write them).
    started <- omicNormApplyRunStart(binding, manager, normData, addLog,
        remove = function() omicNormOwnFiles(binding, experimentPaths))
    if (inherits(started, "error")) {
        notify(conditionMessage(started), type = "error", duration = 15)
        return(invisible(FALSE))
    }
    normData$post_filter_obj <- getWorkflowStateReference(manager)
    addLog(if (identical(settings$ruv_design, "none")) "Running TMM; no unwanted variation is to be removed" else
        sprintf("Running TMM, the RUV grid (%s) and RUVs", settings$ruv_mode))
    failed <- function(error) {
        message <- paste("Normalisation error:", trxConditionText(error))
        addLog(message)
        logger::log_error(message)
        notify(message, type = "error", duration = 15)
        normData$run_reason <- cli::ansi_strip(trxConditionText(error))
        on_failed()
        omicNormForgetLostResult(manager, normData)
    }
    finish <- function() {
        normData$normalization_complete <- TRUE
        normData$ruv_complete <- TRUE
        normData$plot_refresh_trigger <- (normData$plot_refresh_trigger %||% 0) + 1
        # KIT-316: the run has finished; the RUV choice diagnostics of its result follow.
        normData$ruv_run_finished <- (shiny::isolate(normData$ruv_run_finished) %||% 0L) + 1L
        setStatus("normalization", "complete")
        addLog("Normalisation complete - ready for differential expression")
        notify("Normalisation complete. Next: check the PCA and RLE plots, then open the Differential expression tab.", type = "message")
        omicNormRunEnds(runner)
    }
    runner <- workflowOmicsManagedActions(binding$omic_type)
    if (!is.null(runner)) {
        omicNormRunBegins(runner)
        return(run$managed(binding, runner, manager, settings, normData, config, addLog, finish, failed))
    }
    run$in_process(binding, manager, settings, normData, config, addLog, experimentPaths, finish, failed)
}

#' Reset to the state the tab started from (the store step `trx_reset`, recommitting that state's record).
#' @param notify,setStatus As `runTrxNormalisation`'s.
#' @noRd
resetTrxNormalisation <- function(manager, normData, config, addLog, notify, setStatus) {
    tryCatch({
        # KIT-247 (VAL-239, OD-2 (a)): only while a state of the active history holds the recorded start.
        already <- omicNormResetHasNothing(manager, normData$post_filter_obj)
        held <- already || omicNormResetStartHeld(manager, normData$post_filter_obj)
        if (!already && !is.null(normData$post_filter_obj) && held) {
            commitWorkflowOmicsStoreStep(manager, "trx_reset", "trx_reset", config, "Reset to pre-normalisation state",
                source = normData$post_filter_obj)
        }
        normData$normalization_complete <- FALSE
        normData$ruv_complete <- FALSE
        normData$ruv_corrected_obj <- NULL
        normData$ruv_optimization_results <- list()
        setStatus("normalization", "pending")
        if (already) {
            addLog(paste("Reset:", omicNormResetAlreadyText()))
            notify(omicNormResetAlreadyText(), type = "message")
        } else if (!is.null(normData$post_filter_obj) && !held) {
            addLog("Reset: the starting table is no longer current; nothing was brought back")
            notify(omicNormResetNothingText(), type = "warning", duration = NULL)
        } else {
            addLog("Reset to pre-normalisation state")
            notify("Reset to pre-normalisation state", type = "message")
        }
    }, error = function(error) notify(paste("Error:", trxConditionText(error)), type = "error"))
}
