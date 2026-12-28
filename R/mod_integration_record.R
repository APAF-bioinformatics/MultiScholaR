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

# KIT-142: the integration workflow's Record tab. It saves the integration's analysis record, its workbook, its study
# parameters and the report (`integrationWriteRecordBundle`) into the project's study report folder, and shows the
# draft methods paragraph read from the record. It opens once the results are saved (the shell's status chain), behind
# the integration gate like every integration tab.

#' The Record tab's UI.
#' @param id Module id.
#' @noRd
mod_integration_record_ui <- function(id) {
    ns <- shiny::NS(id)
    texts <- integrationRecordTexts()
    shiny::fluidRow(shiny::column(12,
        shiny::h3(texts[["record_heading"]]),
        shiny::p(texts[["record_intro"]]),
        testid(shiny::actionButton(ns("save"), texts[["record_button"]], class = "btn-primary", icon = shiny::icon("save"),
            onclick = integrationImportOffScript(ns("save"))), "integration-record-save"),
        testid(shiny::uiOutput(ns("record_status"), role = "status"), "integration-record-status"),
        testid(shiny::uiOutput(ns("methods")), "integration-record-methods"),
        testid(shiny::uiOutput(ns("report_area")), "integration-record-report-area")))
}

#' The script that copies `text` with the browser's clipboard and tells the server whether it was taken.
#' @param text The text to copy.
#' @param id The input that receives "ok" or "failed".
#' @noRd
integrationCopyTextScript <- function(text, id) {
    sprintf(paste("var say = function(v) { Shiny.setInputValue(%s, v, {priority: 'event'}); };",
        "try { navigator.clipboard.writeText(%s).then(function() { say('ok'); }, function() { say('failed'); }); }",
        "catch (e) { say('failed'); }"), jsonlite::toJSON(id, auto_unbox = TRUE), jsonlite::toJSON(text, auto_unbox = TRUE))
}

#' The Record tab's server (KIT-142).
#' @param id Module id.
#' @param workflow_data The integration bus (`state_manager`, `integration_model`, `integration_record`, `tab_status`).
#' @param paths `project_dirs$integration` (`study_report_dir`, else `results_dir`).
#' @param texts `integrationGuiTexts()` (the refusals' words).
#' @param renderFn The report's renderer (`renderIntegrationReport`).
#' @param format The report's format.
#' @param withProgressFn The progress display around the save (`shiny::withProgress`).
#' @return The saved bundle (`integrationWriteRecordBundle`'s value) or NULL, as a reactive.
#' @noRd
mod_integration_record_server <- function(id, workflow_data, paths, texts = integrationGuiTexts(),
    renderFn = renderIntegrationReport, format = "docx", withProgressFn = shiny::withProgress) {
    shiny::moduleServer(id, function(input, output, session) {
        record_texts <- integrationRecordTexts()
        saved <- shiny::reactiveValues(bundle = NULL, error = NULL, saved_at = NULL, unsaved = FALSE,
            outdated = FALSE)
        # A new model is a new analysis: its record is not saved yet.
        shiny::observeEvent(workflow_data$integration_model, {
            saved$bundle <- NULL
            saved$error <- NULL
            saved$unsaved <- FALSE
            saved$outdated <- FALSE
            workflow_data$integration_record <- NULL
        }, ignoreNULL = FALSE, ignoreInit = TRUE)
        # Results saved again, or factors enriched after the record: the record, the report and the text no longer describe
        # them.
        clear_record <- function() {
            if (!is.null(shiny::isolate(saved$bundle))) saved$outdated <- TRUE
            saved$bundle <- NULL
            workflow_data$integration_record <- NULL
            status <- shiny::isolate(workflow_data$tab_status)
            if (identical(status$integration_record, "complete")) {
                status$integration_record <- "pending"
                workflow_data$tab_status <- status
            }
            # Nor may the status remembered while another sample table is confirmed (`integrationMarkStaleModel`) return it.
            before <- shiny::isolate(workflow_data$integration_steps_before_stale)
            if (identical(before$integration_record, "complete")) {
                before$integration_record <- "pending"
                workflow_data$integration_steps_before_stale <- before
            }
        }
        shiny::observeEvent(workflow_data$integration_results, {
            saved$unsaved <- FALSE
            clear_record()
        }, ignoreInit = TRUE)
        shiny::observeEvent(workflow_data$integration_enrichment, clear_record(), ignoreInit = TRUE)

        shiny::observeEvent(input$save, {
            if (workflowPressRefused(session)) return(invisible(NULL))
            saved$error <- NULL
            manager <- workflow_data$state_manager
            if (is.null(manager) || is.null(workflow_data$integration_model)) {
                saved$error <- list(sentence = record_texts[["record_not_ready"]], detail = NULL)
                return()
            }
            # UX review G1-25: without saved results nothing is written, and nothing says that it was.
            if (is.null(manager$.context$snapshot$exports[[INTEGRATION_MODEL_OPERATION]]$results)) {
                saved$bundle <- NULL
                saved$unsaved <- TRUE
                return()
            }
            saved$unsaved <- FALSE
            directory <- paths$study_report_dir %||% file.path(paths$results_dir, "Study_report")
            bundle <- tryCatch(withProgressFn(message = record_texts[["record_working"]], value = 0.5,
                integrationWriteRecordBundle(manager, directory, format = format, renderFn = renderFn,
                    table_changed = isTRUE(workflow_data$integration_model_stale))),
                error = function(error) {
                    saved$error <- integrationRefusalText(error, texts)
                    NULL
                })
            if (is.null(bundle)) return()
            saved$bundle <- bundle
            saved$outdated <- FALSE
            saved$saved_at <- Sys.time()
            workflow_data$integration_record <- list(directory = bundle$directory, files = bundle$files,
                methods = bundle$methods, saved_at = saved$saved_at)
            if (isTRUE(shiny::isolate(workflow_data$integration_model_stale))) return()
            tab_status <- shiny::isolate(workflow_data$tab_status)
            tab_status$integration_record <- "complete"
            workflow_data$tab_status <- tab_status
        })

        output$record_status <- shiny::renderUI({
            shiny::tagList(integrationStaleModelUi(workflow_data, texts), record_state())
        })
        record_state <- function() {
            if (!is.null(saved$error)) {
                return(integrationRefusalUi(sprintf(record_texts[["record_refused"]], saved$error$sentence), saved$error$detail,
                    texts = texts))
            }
            if (is.null(workflow_data$integration_model)) return(shiny::div(class = "alert alert-info", record_texts[["record_not_ready"]]))
            bundle <- saved$bundle
            if (is.null(bundle)) {
                if (!isTRUE(saved$unsaved) && !is.null(workflow_data$integration_results)) {
                    if (!isTRUE(saved$outdated)) return(NULL)
                    return(shiny::div(class = "alert alert-warning", role = "status", record_texts[["record_outdated"]]))
                }
                return(shiny::div(class = "alert alert-warning", role = "alert", sprintf(record_texts[["record_unsaved"]],
                    texts[["save_button"]], record_texts[["record_button"]])))
            }
            shiny::div(class = "alert alert-success",
                shiny::p(sprintf(record_texts[["record_done"]], format(saved$saved_at, "%Y-%m-%d %H:%M"), length(bundle$files),
                    bundle$directory)),
                do.call(shiny::tags$ul, lapply(basename(bundle$files), shiny::tags$li)))
        }
        output$methods <- shiny::renderUI({
            bundle <- saved$bundle
            if (is.null(bundle) || is.na(bundle$methods)) return(NULL)
            shiny::tagList(shiny::h4(record_texts[["record_methods_heading"]]), shiny::p(shiny::em(record_texts[["methods_draft_note"]])),
                shiny::p(bundle$methods),
                testid(shiny::actionButton(session$ns("copy_methods"), record_texts[["copy_button"]], icon = shiny::icon("copy"),
                    onclick = integrationCopyTextScript(bundle$methods, session$ns("copied"))), "integration-record-copy"),
                shiny::uiOutput(session$ns("copy_status"), role = "status"))
        })
        # What the browser said of the last copy; a new save starts again.
        copied <- shiny::reactiveVal(NULL)
        shiny::observeEvent(input$copied, copied(input$copied))
        shiny::observeEvent(saved$bundle, copied(NULL), ignoreNULL = FALSE)
        output$copy_status <- shiny::renderUI({
            if (is.null(copied())) return(NULL)
            shiny::p(record_texts[[if (identical(copied(), "ok")) "copy_done" else "copy_failed"]])
        })
        report_file <- function() {
            files <- saved$bundle$files %||% character()
            found <- files[startsWith(basename(files), "integration_report.")]
            if (length(found) && file.exists(found[[1L]])) found[[1L]] else NULL
        }
        output$report_area <- shiny::renderUI({
            if (is.null(report_file())) return(NULL)
            testid(shiny::downloadButton(session$ns("download_report"), record_texts[["report_button"]]),
                "integration-record-report")
        })
        output$download_report <- shiny::downloadHandler(
            filename = function() basename(report_file() %||% "integration_report.docx"),
            content = function(file) {
                found <- report_file()
                shiny::req(found)
                file.copy(found, file, overwrite = TRUE)
            })
        shiny::reactive(saved$bundle)
    })
}
