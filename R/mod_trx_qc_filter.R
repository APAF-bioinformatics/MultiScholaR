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

# KIT-096: the transcriptomics QC tab's expression-filter sub-tab. KIT-104 W6: it is the `trx_qc_filter` plugin of the
# shared QC shell (mod_omic_qc.R), beside the shared finalise; its figure and text functions are func_trx_qc_plots.R's.
# The filter is KIT-095's `trx_expression_filter` (filterByExpr on the TMM-scaled library sizes of the design's groups,
# then the zero-variance genes); the tab passes no library size of its own. Its metrics
# (genes before, after filterByExpr and after the zero-variance step; library size and genes detected per run) and the
# raw-logCPM PCA and RLE come from the worker on a managed session, or from the state read for one action in process.

# ---------------------------------------------------------------------------------------------------------------
# Reads per sample before the filter: a display of the count table the filter uses. No limit and no judgement.
# ---------------------------------------------------------------------------------------------------------------

#' Each design run's total count in the table the expression filter reads: the state before the filter when it is
#' applied, else the present one. The table is read a page at a time.
#' @param history State names. @return `list(reads, pooled, table)`: the totals by run, the pooled or QC runs among
#'   them, and in words which table was counted; NULL when no table can be named.
#' @noRd
trxQcReadsBefore <- function(manager, history) {
    binding <- transcriptomicsDeclarationBinding
    at <- match(trxExpressionFilterStep()$state_name, history)
    before <- if (is.na(at)) history else utils::head(history, at - 1L)
    # a normalised table holds no counts
    if (!length(before) || (is.na(at) && !is.null(tryCatch({
        assertOmicQcHeadNotNormalised(binding, manager)
        NULL
    }, omic_qc_input_normalised = function(e) e)))) return(NULL)
    state <- before[[length(before)]]
    meta <- readWorkflowOmicsMetadata(binding, manager, state)
    if (is.null(meta)) return(NULL)
    design <- as.data.frame(meta$design_matrix)
    sample_id <- meta$slots$sample_id
    reads <- withWorkflowStateScope(manager, function() omicsVisitAssays(binding, manager, meta$reference,
        function(assay, scope) {
            runs <- intersect(as.character(design[[sample_id]]), scope$metadata$columns)
            total <- stats::setNames(numeric(length(runs)), runs)
            streamWorkflowTableRows(scope, runs, function(page, offset, row_names) {
                total <<- total + vapply(runs, function(run) sum(page[[run]], na.rm = TRUE), numeric(1))
                invisible(NULL)
            })
            total
        }))[[1L]]
    changes <- c(if (paste0(binding$prefix, "_duplicates_resolved") %in% before) "after duplicate genes were resolved",
        if (paste0(binding$prefix, "_samples_removed") %in% before) "without the samples you removed")
    list(reads = reads, pooled = intersect(names(reads), omicsExcludedRuns(design, sample_id)),
        table = paste(c("the imported count table", changes), collapse = ", "))
}

#' The one sentence of the reads per sample: lowest, median and highest.
#' @param found `trxQcReadsBefore()`.
#' @noRd
trxQcReadsSentence <- function(found) {
    reads <- found$reads
    number <- function(x) format(round(x), big.mark = ",", trim = TRUE, scientific = FALSE)
    name <- function(run) if (run %in% found$pooled) paste0(run, ", pooled or QC") else run
    low <- which.min(reads)
    high <- which.max(reads)
    sprintf("Reads per sample before the filter: lowest %s (%s), median %s, highest %s (%s). Counted in %s.",
        number(reads[[low]]), name(names(reads)[[low]]), number(stats::median(reads)), number(reads[[high]]),
        name(names(reads)[[high]]), found$table)
}

#' The sentence, with every sample's total folded under Details.
#' @noRd
trxQcReadsUi <- function(found) {
    if (is.null(found) || !length(found$reads)) return(NULL)
    number <- function(x) format(round(x), big.mark = ",", trim = TRUE, scientific = FALSE)
    rows <- lapply(seq_along(found$reads), function(i) {
        run <- names(found$reads)[[i]]
        shiny::tags$tr(shiny::tags$td(run), shiny::tags$td(style = "text-align: right;", number(found$reads[[i]])),
            shiny::tags$td(if (run %in% found$pooled) "pooled or QC"))
    })
    shiny::tagList(shiny::p(trxQcReadsSentence(found)),
        shiny::tags$details(shiny::tags$summary("Reads of each sample"),
            shiny::div(style = "max-height: 300px; overflow: auto;", shiny::tags$table(class = "table table-condensed",
                shiny::tags$thead(shiny::tags$tr(shiny::tags$th("Sample"), shiny::tags$th("Reads"),
                    shiny::tags$th("Type"))),
                shiny::tags$tbody(rows)))))
}

# ---------------------------------------------------------------------------------------------------------------
# The sub-tab.
# ---------------------------------------------------------------------------------------------------------------

#' @title Transcriptomics Expression Filter Sub-tab
#' @param id Sub-module id (`filter`).
#' @name mod_trx_qc_filter
#' @noRd
mod_trx_qc_filter_ui <- function(id) {
    ns <- shiny::NS(id)
    shiny::tabPanel("Expression Filter",
        omicActionBarUi(ns, main = testid(shiny::actionButton(ns("apply_filter"), "Apply Filter", class = "btn-primary"),
            "trx-qc-apply-filter"), others = list(shiny::actionButton(ns("revert_filter"), "Revert", class = "btn-warning"))),
        shiny::fluidRow(
        shiny::column(4, shiny::wellPanel(
            shiny::h4("Gene Expression Filter"),
            shiny::p("Removes genes with too few reads to be tested. A gene is kept when it has about 10 or more reads in",
                "at least as many samples as your smallest group (for a smallest group above 10: 10 samples plus 70 % of the",
                "rest). Genes with the same count in every sample are also removed."),
            shiny::uiOutput(ns("reads_before")),
            shiny::tags$details(shiny::tags$summary("Details"), shiny::helpText("edgeR's filterByExpr on the TMM-scaled",
                "library sizes of the design's groups, with its defaults: min.count 10, min.total.count 15, large.n 10,",
                "min.prop 0.7.")))),
        shiny::column(8, omicQcCardUi(ns, shiny::textOutput(ns("revert_note")), DT::DTOutput(ns("sample_metrics")),
            shiny::div(id = ns("plot_box"), style = "display: none;", shinyjqui::jqui_resizable(shiny::plotOutput(ns("filter_plot"), height = "600px", width = "100%")),
            shiny::fluidRow(shiny::column(6, shiny::plotOutput(ns("raw_pca"), height = "400px"),
                    shiny::helpText("Each dot is a sample. Samples of one group should lie together.")),
                shiny::column(6, shiny::plotOutput(ns("raw_rle"), height = "400px"),
                    shiny::helpText("Boxes should be centred on 0 and similar in height; a box far from the others is a sample to check.")))),
            details = shiny::verbatimTextOutput(ns("filter_results"))))))
}

#' Apply the filter: on the worker under a managed session (the commit, then the raw figures), or through the wrapper.
#' @param shown The sub-tab's `reactiveVal` of what it displays.
#' @noRd
runTrxQcExpressionFilter <- function(workflowData, shown, output, record = function(message) NULL) {
    manager <- workflowData$state_manager
    record(NULL)
    finish <- function(counts, metrics, stats) {
        shown(list(counts = counts, metrics = metrics, stats = stats))
        output$revert_note <- shiny::renderText("")
        shiny::showNotification(sprintf("Expression filter applied: %d genes retained", counts$after_zero_variance), type = "message")
    }
    # KIT-194: no QC step on a normalised table (7.2); the refusal's text alone (trxConditionText would append its class).
    refused <- tryCatch({
        assertOmicQcHeadNotNormalised(transcriptomicsDeclarationBinding, manager)
        FALSE
    }, error = function(error) {
        message <- if (inherits(error, "omic_qc_input_normalised")) conditionMessage(error) else
            paste("Error applying the expression filter:", trxConditionText(error))
        logger::log_error(message)
        record(message)
        shiny::showNotification(message, type = "error", duration = 15)
        TRUE
    })
    if (refused) return(invisible(NULL))
    tryCatch({
        if (!identical(readWorkflowOmicsMetadata(transcriptomicsDeclarationBinding, manager)$class, "TranscriptomicsAssayData")) {
            stop("Current state is not a TranscriptomicsAssayData object")
        }
        runner <- workflowOmicsManagedActions("transcriptomics")
        if (!is.null(runner)) {
            held <- new.env(parent = emptyenv())
            actions <- list(omicsManagedCommit(trxExpressionFilterStep(protected_features = qcBusControls(workflowData)), workflowData$config_list, function(result) {
                held$counts <- result$value$counts
                held$metrics <- readWorkflowOmicsFilteringMetrics(manager, result)
            }), omicsManagedProduct("trx_qc_figures", list(stage = "raw"), function(result) {
                if (!is.null(result$display$stats)) held$stats <- resolveWorkflowStateValue(manager$.context, result$display$stats)
            }))
            # KIT-194 (A02, B01, B02): on a session owner a press queued behind a running action is judged when it starts;
            # a refusal then is shown (the step reports its own failures, so only the refusal is).
            if (inherits(manager, "DIAStateAdapter")) {
                queued <- actions
                actions <- function() {
                    assertOmicQcHeadNotNormalised(transcriptomicsDeclarationBinding, manager)
                    queued
                }
            }
            runner$run(actions, done = function() finish(held$counts, held$metrics, held$stats), failed = function(error) {
                record(conditionMessage(error))
                if (inherits(error, "omic_qc_input_normalised")) shiny::showNotification(conditionMessage(error), type = "error", duration = 15)
            })
            return(invisible(NULL))
        }
        run <- runTrxReferenceExpressionFilter(manager, workflowData$config_list, protected_features = qcBusControls(workflowData))
        # KIT-075: the state is read for this action only; the display keeps numbers.
        object <- readTrxWorkflowState(manager, run$reference)
        metrics <- trxFilteringMetrics(object)
        stats <- trxQcRawStats(object)
        rm(object)
        finish(run$value$counts, metrics, stats)
    }, error = function(error) {
        message <- paste("Error applying the expression filter:", trxConditionText(error))
        record(trxConditionText(error))
        logger::log_error(message)
        shiny::showNotification(message, type = "error", duration = 15)
    })
}

#' @rdname mod_trx_qc_filter
#' @param workflow_data,omic_type,experiment_label The QC tab's arguments.
#' @return The reactive of what the sub-tab displays (counts, metrics, raw statistics).
#' @noRd
mod_trx_qc_filter_server <- function(id, workflow_data, omic_type, experiment_label) {
    shiny::moduleServer(id, function(input, output, session) {
        shown <- shiny::reactiveVal(NULL)
        undone <- registerOmicQcUndone(workflow_data, "filter")
        output$revert_note <- shiny::renderText("") # no turning circle before the first press
        binding <- transcriptomicsDeclarationBinding
        config <- list(binding = list(binding = binding, read_metadata = function(manager)
            readWorkflowOmicsMetadata(binding, manager)))
        title <- "Expression Filter"
        state_name <- trxExpressionFilterStep()$state_name
        history <- omicQcHistory(session, workflow_data, "transcriptomics")
        done <- shiny::reactive(state_name %in% history())
        running <- shiny::reactive(identical(omicQcBusyReason(session, "expression_filter", binding$prefix),
            "This step is already running."))
        record <- omicQcFailureRecorder(session, workflow_data, "transcriptomics", title)
        failure <- shiny::reactive(omicQcFailureOf(omicQcShared(session, "transcriptomics", "failed")(), title, history()))
        apply_off <- registerOmicAction(session, "apply_filter", function() {
            manager <- workflow_data$state_manager
            reason <- omicQcBusyReason(session, "expression_filter", binding$prefix) %||%
                if (!is.null(manager) && isDIASessionOwnerPending(manager)) "No count data are imported yet." else
                    omicQcHeadReason(workflow_data, config)
            at <- match(state_name, history())
            reason %||% if (!is.na(at)) omicQcAlreadyDoneText(length(history()) - at + 1L)
        }, "Apply Filter", output)
        shiny::observe({
            counts <- shown()$counts
            if (!is.null(counts) && isTRUE(counts$after_zero_variance == 0)) {
                omicQcRecordEmpty(session, workflow_data, "transcriptomics", title)
            }
        })
        gone <- shiny::reactive(identical(omicQcEmptyOf(omicQcShared(session, "transcriptomics", "empty")(), history()), title))
        output$bar_status <- shiny::renderUI(if (gone()) omicQcEmptyBar(title) else
            omicQcBarStatus(title, running(), done(),
                omicTrxFilterReadyText(omicQcShared(session, "transcriptomics", "duplicates")(), history()),
                !is.null(workflow_data$state_manager), !is.null(failure()), apply_off()))
        output$card <- shiny::renderUI({
            if (running()) return(omicQcCardHead("Running Expression Filter. Please wait..."))
            if (!is.null(failure())) return(omicQcFailedHead(title, failure()))
            if (gone()) return(omicQcEmptyHead(title, "gene"))
            counts <- shown()$counts
            if (done() && !is.null(counts)) {
                table <- data.frame(Assay = "counts", Original = counts$before, Filtered = counts$after_zero_variance,
                    Removed = counts$before - counts$after_zero_variance)
                pooled <- omicsPooledNoteLine(shiny::isolate(workflow_data$design_matrix))
                samples <- length(shown()$metrics$library_size)
                number <- function(x) format(x, big.mark = ",", trim = TRUE)
                return(omicQcCardHead(omicQcKeptLine(title, table, "gene", if (samples) samples), c(sprintf(paste(
                    "%s removed as too low to test, %s with the same value in every sample. Settings: edgeR filterByExpr",
                    "with its defaults (min.count 10, min.total.count 15, large.n 10, min.prop 0.7)."),
                    number(counts$before - counts$after_filter_by_expr),
                    number(counts$after_filter_by_expr - counts$after_zero_variance)), trimws(pooled))))
            }
            if (done()) return(omicQcCardHead("Expression Filter done", "The counts are shown after a run in this session."))
            line <- omicQcUndone(undone(), history())
            if (!is.null(line)) return(omicQcCardHead("Undone. Press Apply Filter to run this step again.", line))
            omicQcCardHead("No result yet", "Press Apply Filter above.")
        })
        # Display only: a failure leaves the sentence out and never stands in the filter's way.
        reads <- shiny::reactive({
            states <- history()
            tryCatch(trxQcReadsBefore(workflow_data$state_manager, states), error = function(e) {
                logger::log_warn(paste("Reads per sample not shown:", conditionMessage(e)))
                NULL
            })
        })
        output$reads_before <- shiny::renderUI(tryCatch(trxQcReadsUi(reads()), error = function(e) NULL))
        shiny::observe(shinyjs::toggle(id = "plot_box", condition = !is.null(shown()$metrics)))
        # KIT-101 F-17: the server starts after the design; a click made before it started is not run then.
        clickAfterStart <- qcClickAfterStart(input, "apply_filter")
        shiny::observeEvent(input$apply_filter, {
            if (!clickAfterStart()) return(invisible(NULL))
            shiny::req(workflow_data$state_manager)
            # KIT-101 F-11: before the import the session's owner is still the pending placeholder; refuse saying so.
            if (isDIASessionOwnerPending(workflow_data$state_manager)) {
                shiny::showNotification("Please import the count data before applying the expression filter.", type = "warning")
                return(invisible(NULL))
            }
            if (omicQcFinalising(session, transcriptomicsDeclarationBinding$prefix)) {
                return(workflowShowRefusal(workflowPressRefusalText("Finalise QC step")))
            }
            if (workflowPressRefused(session, own = "expression_filter")) return(invisible(NULL))
            if (omicQcFilterAlreadyDone(transcriptomicsDeclarationBinding, workflow_data$state_manager,
                trxExpressionFilterStep()$state_name)) return(invisible(NULL))
            runTrxQcExpressionFilter(workflow_data, shown, output, record)
        })
        # The shared revert (mod_omic_qc.R): the previous state selected, the display cleared.
        # KIT-341 (UX-T08): the result text is a standing output of what the tab holds (as the table and figures are), not
        # assigned when the filter finishes; the revert's note has its own output.
        output$filter_results <- shiny::renderText({
            shiny::req(shown()$counts)
            pooled <- omicsPooledNoteLine(shiny::isolate(workflow_data$design_matrix)) # VAL-1253
            paste0(trxQcFilterText(shown()$counts), if (nzchar(pooled)) "\n\n", pooled)
        })
        omicQcKeepHidden(output, "filter_results")
        registerOmicQcRevertObserver(input, output, "revert_filter", workflow_data, "revert_note",
            function() {
                shown(NULL)
            }, "Reverted the expression filter to")
        dropOmicQcOnRestart(workflow_data, output, "filter", list(shown), "revert_note") # G3-01, G1-07
        output$sample_metrics <- DT::renderDT({
            shiny::req(shown()$metrics)
            DT::datatable(trxQcMetricsTable(shown()$metrics), options = list(dom = "tp", pageLength = 12), rownames = FALSE)
        })
        output$filter_plot <- shiny::renderPlot(
            alt = "Charts of the genes retained by each step, and of the reads and genes detected in each sample.", {
            shiny::req(shown()$metrics)
            print(trxQcFilteringFigure(shown()$counts, shown()$metrics))
        })
        output$raw_pca <- shiny::renderPlot(alt = "PCA of the samples from the raw log counts. Each point is one sample.", {
            shiny::req(shown()$stats)
            print(trxPcaPlot(shown()$stats$pca, "PCA after the filter (log2 counts per million)"))
        })
        output$raw_rle <- shiny::renderPlot(
            alt = "Relative log expression of each sample from the raw log counts, one box per sample.", {
            shiny::req(shown()$stats)
            print(trxRlePlot(shown()$stats$rle, "RLE after the filter (log2 counts per million)"))
        })
        shown
    })
}
