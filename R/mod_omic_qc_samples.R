# KIT-341 (VAL-834): the shared sample quality sub-tab of the transcriptomics, metabolomics and lipidomics QC tabs.
# The measures and the outlier flag are in func_omics_sample_qc.R. The tab marks possible outliers and removes nothing
# by itself: the user chooses the samples and presses the button. The removal is the declared step
# `<prefix>_sample_removal`, so it is recorded, replays and is reverted by the shared Revert (previous state).
# All user-facing wording in this file is DRAFT for the owner.

#' The sample quality sub-tab's UI.
#' @param id Module id (`samples`).
#' @param config An omic GUI configuration.
#' @noRd
mod_omic_qc_samples_ui <- function(id, config) {
    ns <- shiny::NS(id)
    shiny::tabPanel(omicQcTabTitle(config, "omic_qc_samples"), shiny::br(), shiny::fluidRow(
        shiny::column(4, shiny::wellPanel(
            shiny::h4("Sample Quality"),
            shiny::p("Check how each sample compares with the others: how much was measured in it, and how closely its values follow",
                "those of the other samples."),
            shiny::helpText("A sample is flagged when its median correlation with the other samples is below the lower fence",
                "(first quartile minus 1.5 times the interquartile range) of all samples' median correlations. A flag is only a hint:",
                "nothing is removed unless you choose it. At least 4 samples are needed for the flag.",
                if (identical(config$binding$binding$omic_type, "transcriptomics"))
                    paste("The correlation is calculated on log2 counts per million of the genes that have a count in at least one sample.")
                else paste("The correlation is calculated on log2 values, separately for each assay; a sample is flagged if it is an outlier",
                    "in any assay, and the assay is named.")),
            shiny::hr(),
            shiny::actionButton(ns("check_samples"), "Check Samples", class = "btn-info", width = "100%"),
            shiny::br(), shiny::br(),
            shiny::selectizeInput(ns("samples_to_remove"), "Samples to remove (optional)", choices = NULL, multiple = TRUE,
                width = "100%"),
            shiny::helpText("The chosen samples are removed from the data and from the design for all later steps. Revert",
                "brings them back. This also brings back samples removed earlier."),
            shiny::div(
                shiny::actionButton(ns("remove_samples"), "Remove Selected Samples", class = "btn-danger", width = "48%"),
                shiny::actionButton(ns("revert_samples"), "Revert", class = "btn-warning", width = "48%", style = "margin-left: 4%")))),
        shiny::column(8,
            shiny::verbatimTextOutput(ns("sample_results")),
            shiny::uiOutput(ns("flag_notice")),
            DT::DTOutput(ns("sample_table")),
            shiny::br(),
            shinyjqui::jqui_resizable(shiny::plotOutput(ns("sample_heatmap"), height = "600px", width = "100%")))))
}

#' The sample quality sub-tab's server.
#' @inheritParams mod_omic_qc_intensity_server
#' @noRd
mod_omic_qc_samples_server <- function(id, workflow_data, omic_type, experiment_label, config) {
    shiny::moduleServer(id, function(input, output, session) {
        registerOmicQcSamples(input, output, session, workflow_data, omic_type, config)
    })
}

#' The notice above the table: the flagged samples and the cutoff, or why there is no flag. With several assays the
#' cutoff is per assay and each flagged sample names the assays it is flagged in.
#' @param outliers `omicsSampleQcFlags()`.
#' @noRd
omicQcSamplesFlagText <- function(outliers) {
    fence <- outliers$fence
    if (all(is.na(fence))) return("The outlier flag needs at least 4 samples with a correlation; none is flagged.")
    several <- length(fence) > 1L
    # G3-26: a correlation is never below -1, so such a cutoff can flag nothing.
    unreachable <- !is.na(fence) & fence < -1
    where <- if (several) sprintf(" (%s)", paste(names(fence)[unreachable], collapse = ", ")) else ""
    notice <- if (any(unreachable)) paste0("No sample can be flagged here: the samples differ too much from each other for this check",
        where, ". Look at the table and the heatmap yourself.")
    if (all(unreachable[!is.na(fence)]) && !length(outliers$flagged)) return(notice)
    shown <- format(round(fence, 3), nsmall = 3)
    cutoff <- if (several) paste(sprintf("%s %s", names(fence), shown), collapse = "; ") else shown
    if (!length(outliers$flagged)) return(paste(c(sprintf("No sample is flagged (cutoff: median correlation %s).", cutoff),
        notice), collapse = " "))
    named <- vapply(outliers$flagged, function(sample) if (several) sprintf("%s (in %s)", sample,
        paste(outliers$flagged_assays[[sample]], collapse = ", ")) else sample, "")
    paste(c(sprintf("Flagged as possible outliers: %s (median correlation below %s). This is only a flag; nothing is removed unless you choose it.",
        paste(named, collapse = ", "), cutoff), notice), collapse = " ")
}

#' The removal's result text.
#' @noRd
omicQcSamplesResultText <- function(removed, remaining) {
    sprintf("Samples removed: %d (%s)\nSamples remaining: %d", length(removed), paste(removed, collapse = ", "), length(remaining))
}

#' The sample quality sub-tab inside its module session: Check (the measures read from the head for this action only),
#' the removal of the chosen samples through the core's QC action, Revert, the table and the heat map.
#' @noRd
registerOmicQcSamples <- function(input, output, session, workflow_data, omic_type, config) {
    binding <- config$binding$binding
    working <- "omic_samples_removing"
    shown <- shiny::reactiveVal(NULL)

    refresh <- function() {
        tryCatch({
            omicQcHeadMetadata(workflow_data, config)
            # The check runs before normalisation: on a normalised (log-transformed) head it would log the data again.
            assertOmicQcHeadNotNormalised(binding, workflow_data$state_manager)
            object <- readWorkflowOmicsState(binding, workflow_data$state_manager)
            shiny::req(object)
            summary <- omicsSampleQcSummary(binding, object)
            rm(object)
            shown(summary)
            shiny::updateSelectizeInput(session, "samples_to_remove", choices = summary$table$Sample, selected = character())
        }, error = function(e) {
            message <- paste("Error checking the samples:", e$message)
            logger::log_error(message)
            shiny::showNotification(message, type = "error", duration = 15)
        })
        invisible(NULL)
    }

    check_after_start <- qcClickAfterStart(input, "check_samples")
    shiny::observeEvent(input$check_samples, {
        if (!check_after_start()) return(invisible(NULL))
        shiny::req(workflow_data$state_manager)
        refresh()
    })

    remove_after_start <- qcClickAfterStart(input, "remove_samples")
    shiny::observeEvent(input$remove_samples, {
        if (!remove_after_start()) return(invisible(NULL))
        if (workflowPressRefused(session, own = "remove_samples")) return(invisible(NULL))
        shiny::req(workflow_data$state_manager)
        chosen <- input$samples_to_remove
        if (!length(chosen)) {
            shiny::showNotification("Choose at least one sample to remove.", type = "warning")
            return(invisible(NULL))
        }
        shiny::showNotification("Removing the chosen samples...", id = working, duration = NULL)
        tryCatch({
            omicQcHeadMetadata(workflow_data, config)
            assertOmicQcHeadNotNormalised(binding, workflow_data$state_manager)
            head <- shiny::isolate(omicQcHeadMetadata(workflow_data, config))
            deliver <- function(result, figure) {
                before <- as.data.frame(head$design_matrix)
                ids <- as.character(before[[head$slots$sample_id %||% "Run"]])
                single <- daOneSampleRemovalNotice(before, before[ids %in% result$value$remaining, , drop = FALSE])
                if (length(single)) shiny::showNotification(single, type = "warning", duration = 15)
                output$sample_results <- shiny::renderText(omicQcSamplesResultText(result$value$removed, result$value$remaining))
                logger::log_info(paste("Removed samples:", paste(result$value$removed, collapse = ", ")))
                shiny::removeNotification(working)
                shiny::showNotification(sprintf("%d sample(s) removed", length(result$value$removed)), type = "message")
                refresh()
            }
            runWorkflowOmicsQcAction(binding, workflow_data, omicsSampleRemovalStep(binding, chosen), deliver,
                function(arguments) NULL,
                failed = function(error) omicQcManagedFailed(error, working, "Error removing samples:"))
        }, error = function(e) {
            message <- paste("Error removing samples:", conditionMessage(e))
            logger::log_error(message)
            shiny::showNotification(message, type = "error", duration = 15)
            shiny::removeNotification(working)
        })
    })

    registerOmicQcRevertObserver(input, output, "revert_samples", workflow_data, "sample_results", function() shown(NULL),
        "Reverted sample removal to")
    dropOmicQcOnRestart(workflow_data, output, "samples", list(shown), "sample_results") # G3-01, G1-07

    output$flag_notice <- shiny::renderUI({
        shiny::req(shown())
        shiny::div(class = if (length(shown()$outliers$flagged)) "alert alert-warning" else "alert alert-info",
            omicQcSamplesFlagText(shown()$outliers))
    })
    output$sample_table <- DT::renderDT({
        shiny::req(shown())
        table <- DT::datatable(shown()$table, rownames = FALSE, options = list(pageLength = 15, scrollX = TRUE), class = "compact stripe")
        flagged <- unique(shown()$table$Flagged[nzchar(shown()$table$Flagged)])
        if (!length(flagged)) return(table)
        # G4-02: dark text on the yellow row in both themes; the cell says "Check".
        DT::formatStyle(table, "Flagged", target = "row", backgroundColor = DT::styleEqual(flagged, rep("#fff3cd", length(flagged))),
            color = DT::styleEqual(flagged, rep("#1a1a1a", length(flagged))))
    })
    output$sample_heatmap <- shiny::renderPlot(alt = "Heatmap of the correlation between samples.", {
        shiny::req(shown())
        print(omicsSampleQcHeatmap(shown()$correlation, shown()$groups))
    })
    invisible(NULL)
}
