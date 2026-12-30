# KIT-341 (VAL-834): the transcriptomics QC tab's before-and-after figures. For a QC step the user chooses (the expression
# filter, the duplicate resolution, the sample removal) the tab draws the PCA, the RLE plot and the density of the raw
# logCPM of the state before the step and of the state after it, as the lipid and metabolomics QC figures show a step.
# Each state is read for this action only. All user-facing wording in this file is DRAFT for the owner.

#' The density statistics of a logCPM matrix: one curve per run.
#' @param mat A genes-by-runs matrix.
#' @param design The validated design (joined by `Run`).
#' @return A data frame: `Run`, `x`, `y` and the design's columns.
#' @noRd
trxDensityStats <- function(mat, design) {
    curves <- lapply(colnames(mat), function(run) {
        density <- stats::density(mat[, run], n = 256)
        data.frame(Run = run, x = density$x, y = density$y, stringsAsFactors = FALSE)
    })
    dplyr::left_join(do.call(rbind, curves), design, by = "Run")
}

#' The density of the runs' logCPM as lines coloured by group.
#' @noRd
trxDensityPlot <- function(stats, title, group_col = "group") {
    ggplot2::ggplot(stats, ggplot2::aes(x = .data$x, y = .data$y, group = .data$Run, color = .data[[group_col]])) +
        ggplot2::geom_line(alpha = 0.7) +
        omicsGroupScales(as.character(stats[[group_col]])) +
        ggplot2::labs(title = title, x = "logCPM", y = "Density", color = "Group") +
        ggplot2::theme_bw()
}

#' The PCA, RLE and density statistics of a state's raw logCPM.
#' @param object A `TranscriptomicsAssayData`.
#' @return `list(pca, rle, density)`.
#' @noRd
trxQcStageStats <- function(object) {
    x <- trxAssayInputs(object)
    counts <- x$counts
    rownames(counts) <- NULL
    design <- trxFigureDesign(x)
    raw <- trxTmmLogCpm(counts, x$design$group)$log_cpm_raw
    colnames(raw) <- colnames(counts)
    list(pca = trxPcaStats(raw, design), rle = trxRleStats(raw, design), density = trxDensityStats(raw, design))
}

#' The QC steps of the active history that the tab compares, named for the user.
#' @param manager The session's state owner.
#' @return A named character vector: label = state name.
#' @noRd
trxQcCompareSteps <- function(manager) {
    labels <- c(trx_expression_filtered = "Expression filter", trx_duplicates_resolved = "Duplicate genes resolved",
        trx_samples_removed = "Samples removed")
    history <- as.character(unlist(manager$getHistory()))
    steps <- unique(history[history %in% names(labels)])
    stats::setNames(steps, labels[steps])
}

#' The figures before and after one step: the state before it is the one before it in the active history.
#' @param manager The session's state owner.
#' @param step The state name of the step.
#' @return `list(before, after)`, each `trxQcStageStats()`.
#' @noRd
trxQcBeforeAfter <- function(manager, step) {
    history <- as.character(unlist(manager$getHistory()))
    at <- match(step, history)
    if (is.na(at) || at < 2L) stop("The chosen step is not in the history.")
    read <- function(name) {
        object <- readTrxWorkflowState(manager, name)
        on.exit(rm(object))
        trxQcStageStats(object)
    }
    list(before = read(history[[at - 1L]]), after = read(step))
}

#' One half of a before-and-after pair with the axis limits of both; a categorical axis keeps its own.
#' @param pair `list(before, after)` of ggplots. @param side The half to return.
#' @noRd
trxQcSameLimits <- function(pair, side) {
    both <- function(axis) {
        ranges <- unlist(lapply(pair, \(plot) ggplot2::layer_scales(plot)[[axis]]$range$range))
        if (is.numeric(ranges) && length(ranges)) range(ranges)
    }
    pair[[side]] + ggplot2::coord_cartesian(xlim = both("x"), ylim = both("y"))
}

#' @noRd
mod_trx_qc_compare_ui <- function(id) {
    ns <- shiny::NS(id)
    panel <- function(name, label) shiny::tabPanel(label, shiny::br(), shiny::fluidRow(
        shiny::column(6, shiny::plotOutput(ns(paste0(name, "_before")), height = "400px")),
        shiny::column(6, shiny::plotOutput(ns(paste0(name, "_after")), height = "400px"))))
    shiny::tabPanel("Before and After",
        omicActionBarUi(ns, main = shiny::actionButton(ns("show"), "Show Figures", class = "btn-info")),
        shiny::fluidRow(
        shiny::column(4, shiny::wellPanel(
            shiny::h4("Before and After a Step"),
            shiny::p("See the samples before and after one of the QC steps: a PCA plot, the spread of the values in each sample (RLE)",
                "and the distribution of the values (density). The values are log counts per million."),
            shiny::hr(),
            shiny::uiOutput(ns("step_choice")))),
        shiny::column(8, omicQcCardUi(ns, shiny::textOutput(ns("compare_note")), shiny::div(id = ns("figure_box"),
            style = "display: none;", shiny::tabsetPanel(panel("pca", "PCA"), panel("rle", "RLE"),
                panel("density", "Density")))))))
}

#' @param id Sub-module id (`compare`).
#' @param workflow_data,omic_type,experiment_label The QC tab's arguments.
#' @return The reactive of what the sub-tab shows.
#' @noRd
mod_trx_qc_compare_server <- function(id, workflow_data, omic_type, experiment_label) {
    shiny::moduleServer(id, function(input, output, session) {
        shown <- shiny::reactiveVal(NULL)
        dropOmicQcOnRestart(workflow_data, output, "compare", list(shown)) # G3-01, G1-07
        history <- omicQcHistory(session, workflow_data, "transcriptomics")
        registerOmicAction(session, "show", function() {
            history()
            manager <- workflow_data$state_manager
            if (is.null(manager) || !length(trxQcCompareSteps(manager))) {
                "Nothing to compare yet. Apply the Expression Filter first."
            }
        }, "Show Figures", output)
        shiny::observe(shinyjs::toggle(id = "figure_box", condition = !is.null(shown())))
        output$bar_status <- shiny::renderUI(omicQcBarStatus("Before and After", FALSE, !is.null(shown()),
            "An optional check. It changes no data.", !is.null(workflow_data$state_manager)))
        output$card <- shiny::renderUI(if (is.null(shown())) {
            omicQcCardHead("No result yet", "The figures appear after a quality-control step.")
        } else omicQcCardHead(sprintf("Before and after: %s", shown()$label)))
        output$step_choice <- shiny::renderUI({
            workflow_data$state_update_trigger # a head change made in another tab
            manager <- workflow_data$state_manager
            shiny::req(manager)
            steps <- trxQcCompareSteps(manager)
            if (!length(steps)) return(shiny::helpText("Nothing to compare yet. Apply the Expression Filter first."))
            shiny::selectInput(session$ns("step"), "QC step", choices = steps, selected = steps[[length(steps)]], width = "100%")
        })
        draw_step <- function() {
            shiny::req(workflow_data$state_manager, input$step)
            tryCatch({
                steps <- trxQcCompareSteps(workflow_data$state_manager)
                shown(c(trxQcBeforeAfter(workflow_data$state_manager, input$step),
                    list(label = names(steps)[match(input$step, steps)])))
            }, error = function(error) {
                message <- paste("Error drawing the figures:", conditionMessage(error))
                logger::log_error(message)
                shiny::showNotification(message, type = "error", duration = 15)
            })
        }
        # G3-30: the chosen step's figures are drawn when the tab has a step and again when the step changes, so that
        # figures of one step are never shown under another; the button draws them again.
        shiny::observeEvent(input$step, {
            shown(NULL)
            draw_step()
        })
        show_after_start <- qcClickAfterStart(input, "show")
        shiny::observeEvent(input$show, {
            if (!show_after_start()) return(invisible(NULL))
            draw_step()
        })
        output$compare_note <- shiny::renderText({
            shiny::req(shown())
            "Left: before the step. Right: after the step."
        })
        draw <- function(name, plot, title, figure) {
            for (side in c("before", "after")) local({
                side <- side
                output[[paste0(name, "_", side)]] <- shiny::renderPlot(alt = paste0(figure, " of the samples ", side, " the step."), {
                    shiny::req(shown())
                    pair <- lapply(shown()[c("before", "after")], \(half) plot(half[[name]], ""))
                    # G3-30: the title names the step, and both halves have the same axes.
                    print(trxQcSameLimits(pair, side) + ggplot2::labs(title = sprintf("%s %s: %s", title, side, shown()$label)))
                })
            })
        }
        draw("pca", trxPcaPlot, "PCA", "PCA")
        draw("rle", trxRlePlot, "RLE", "Relative log expression")
        draw("density", trxDensityPlot, "Density", "Density of the values")
        shown
    })
}
