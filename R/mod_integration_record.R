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
    layout <- integrationLayoutTexts()
    shiny::tagList(
        shiny::h3(texts[["record_heading"]]),
        omicActionBarUi(ns, main = testid(shiny::actionButton(ns("save"), texts[["record_button"]], class = "btn-primary",
            icon = shiny::icon("save"), onclick = integrationImportOffScript(ns("save"))), "integration-record-save"),
            others = list(shiny::tagAppendAttributes(testid(shiny::uiOutput(ns("report_area"), inline = TRUE),
                "integration-record-report-area"), `data-button` = ns("download_report")))),
        integrationPageUi(shiny::tagList(shiny::h4(layout[["record_what_heading"]]), shiny::p(texts[["record_intro"]])),
            integrationCardUi(ns,
                testid(shiny::uiOutput(ns("record_status"), role = "status"), "integration-record-status"),
                testid(shiny::uiOutput(ns("methods")), "integration-record-methods"),
                shiny::uiOutput(ns("model_file")))))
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
        saved <- shiny::reactiveValues(bundle = NULL, error = NULL, saved_at = NULL, unsaved = FALSE, replaced = FALSE,
            outdated = FALSE, earlier = NULL, results_at = NULL)
        # The Results tab's own save (`mod_integration_results_server`), which this tab's button runs first.
        saves_results <- shiny::reactive(is.function(workflow_data$integration_save_results))
        # When the last record was saved, for the card after a later training. It is taken from the time of the save, not
        # from the page, which a later save of the results or an enrichment may have emptied. This module serves one
        # project, so a new import keeps it.
        keep_earlier <- function() {
            if (!is.null(shiny::isolate(saved$saved_at))) saved$earlier <- shiny::isolate(saved$saved_at)
        }
        # Nothing while there is no model: the page then only asks for the training.
        earlier_at <- function() {
            if (is.null(saved$bundle) && !is.null(workflow_data$integration_model)) saved$earlier
        }
        # A new model is a new analysis: its record is not saved yet.
        shiny::observeEvent(workflow_data$integration_model, {
            keep_earlier()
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
            # The results have been saved since: the failure to save them is no longer true.
            if (identical(saved$error$part, "results")) saved$error <- NULL
            # The save this tab made for the record on the page does not take that record away.
            at <- workflow_data$integration_results$saved_at
            if (!is.null(at) && identical(at, saved$results_at) && !is.null(saved$bundle)) return()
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
            # The results first: without a good save no report is written.
            save_results <- workflow_data$integration_save_results
            if (is.function(save_results)) {
                failed <- save_results()
                if (!is.null(failed)) {
                    saved$error <- c(failed[c("sentence", "detail")], part = "results")
                    return()
                }
                saved$results_at <- shiny::isolate(workflow_data$integration_results$saved_at)
            }
            # UX review G1-25: without saved results nothing is written, and nothing says that it was.
            if (is.null(manager$.context$snapshot$exports[[INTEGRATION_MODEL_OPERATION]]$results)) {
                saved$bundle <- NULL
                saved$unsaved <- TRUE
                return()
            }
            saved$unsaved <- FALSE
            directory <- paths$study_report_dir %||% file.path(paths$results_dir, "Study_report")
            earlier <- list.files(directory)
            bundle <- tryCatch(withProgressFn(message = record_texts[["record_working"]], value = 0.5,
                integrationWriteRecordBundle(manager, directory, format = format, renderFn = renderFn,
                    table_changed = isTRUE(workflow_data$integration_model_stale))),
                error = function(error) {
                    saved$error <- c(integrationRefusalText(error, texts), part = "report")
                    saved$error$old <- grep("^integration_report[.]", list.files(directory), value = TRUE)
                    NULL
                })
            if (is.null(bundle)) {
                # The results were saved again: an earlier report no longer goes with them.
                saved$results_at <- NULL
                return()
            }
            saved$replaced <- any(basename(bundle$files) %in% earlier)
            saved$bundle <- bundle
            saved$outdated <- FALSE
            saved$saved_at <- Sys.time()
            saved$earlier <- NULL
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
                said <- switch(saved$error$part %||% "", results = "record_results_failed",
                    report = "record_report_failed", "record_refused")
                # What the folder still holds: after a failed save the report of these results; after a failed report one
                # that is not of the results just saved.
                kept <- if (identical(saved$error$part, "results") && !is.null(saved$bundle)) {
                    sprintf(record_texts[["record_kept"]], integrationTimeText(saved$saved_at))
                } else if (identical(saved$error$part, "results") && !is.null(at <- earlier_at())) {
                    sprintf(record_texts[["record_earlier"]], integrationTimeText(at))
                } else if (length(saved$error$old)) {
                    sprintf(record_texts[["record_old_file"]], paste(saved$error$old, collapse = ", "))
                }
                return(integrationRefusalUi(paste(c(sprintf(record_texts[[said]], saved$error$sentence), kept), collapse = " "),
                    saved$error$detail, texts = texts))
            }
            if (is.null(workflow_data$integration_model)) return(shiny::div(class = "alert alert-info", record_texts[["record_not_ready"]]))
            bundle <- saved$bundle
            if (!is.null(at <- earlier_at())) {
                return(shiny::div(class = "alert alert-warning", role = "status",
                    sprintf(record_texts[["record_earlier"]], integrationTimeText(at)),
                    if (results_saved() || saves_results()) sprintf(record_texts[["record_earlier_save"]], record_texts[["record_button"]]) else
                        sprintf(record_texts[["record_unsaved"]], texts[["save_button"]], record_texts[["record_button"]])))
            }
            if (is.null(bundle)) {
                if (!isTRUE(saved$unsaved) && !is.null(workflow_data$integration_results)) {
                    if (!isTRUE(saved$outdated)) return(NULL)
                    return(shiny::div(class = "alert alert-warning", role = "status", record_texts[["record_outdated"]]))
                }
                # The button saves the results itself, so there is nothing to do first.
                if (saves_results()) {
                    if (!isTRUE(saved$outdated)) return(NULL)
                    return(shiny::div(class = "alert alert-warning", role = "status", record_texts[["record_outdated"]]))
                }
                return(shiny::div(class = "alert alert-warning", role = "alert", sprintf(record_texts[["record_unsaved"]],
                    texts[["save_button"]], record_texts[["record_button"]])))
            }
            shiny::div(class = "alert alert-success",
                shiny::p(sprintf(record_texts[["record_done"]], integrationTimeText(saved$saved_at), length(bundle$files),
                    bundle$directory)),
                if (isTRUE(saved$replaced)) shiny::p(integrationLayoutTexts()[["record_replaced"]]),
                do.call(shiny::tags$ul, lapply(basename(bundle$files), shiny::tags$li)))
        }
        output$methods <- shiny::renderUI({
            bundle <- saved$bundle
            if (is.null(bundle) || is.na(bundle$methods)) return(NULL)
            short <- bundle$methods_short %||% NA_character_
            shown <- if (is.na(short)) bundle$methods else short
            copy <- function(id, text, label, test) testid(shiny::actionButton(session$ns(id), record_texts[[label]],
                icon = shiny::icon("copy"), onclick = integrationCopyTextScript(text, session$ns("copied"))), test)
            shiny::tagList(shiny::h4(record_texts[["record_methods_heading"]]), shiny::p(shiny::em(record_texts[["methods_draft_note"]])),
                shiny::p(shown), copy("copy_methods", shown, "copy_button", "integration-record-copy"),
                shiny::uiOutput(session$ns("copy_status"), role = "status"),
                if (!is.na(short)) shiny::tags$details(shiny::tags$summary(record_texts[["full_details"]]),
                    shiny::p(bundle$methods), copy("copy_methods_full", bundle$methods, "copy_full_button", "integration-record-copy-full")))
        })
        # The model's file and checksum are named on this tab only.
        output$model_file <- shiny::renderUI({
            model <- workflow_data$integration_model
            manager <- workflow_data$state_manager
            if (is.null(model) || is.null(manager)) return(NULL)
            line <- tryCatch(withWorkflowStateScope(manager, function() {
                sha256 <- hydrateSavedWorkflowEntity(manager$.context$store, model$reference)$value$model_file$sha256
                if (is.character(sha256) && length(sha256) == 1L && !is.na(sha256)) sprintf(texts[["result_saved"]], sha256)
            }), error = function(error) NULL)
            if (!is.null(line)) shiny::p(line)
        })
        # The page. The record needs a trained model whose results are saved (what the press itself asks).
        layout <- integrationLayoutTexts()
        results_saved <- shiny::reactive(integrationResultsSaved(workflow_data))
        # Every button of the bar has its reason output, or the bar keeps a busy circle; this one is never off.
        output$download_report_why <- shiny::renderText(NULL)
        step_off <- registerOmicAction(session, "save", function() {
            busy <- integrationBusyReason(session)
            if (!is.null(busy)) return(busy)
            if (is.null(workflow_data$integration_model)) return(record_texts[["record_not_ready"]])
            if (!results_saved() && !saves_results()) {
                sprintf(record_texts[["record_unsaved"]], texts[["save_button"]], record_texts[["record_button"]])
            }
        }, record_texts[["record_button"]], output)
        report <- shiny::reactive({
            files <- basename(saved$bundle$files)
            grep("\\.(docx|html)$", files, value = TRUE)[1L]
        })
        page <- shiny::reactive({
            # After a press that failed the line asks for the same button, whatever an earlier report still holds.
            state <- if (!is.null(saved$bundle) && is.null(saved$error$part)) "done" else
                if (is.null(workflow_data$integration_model) || (!results_saved() && !saves_results())) "not_ready" else "ready"
            list(state = state, button = record_texts[["record_button"]],
                folder = if (state == "done") saved$bundle$directory)
        })
        bar <- shiny::reactive({
            state <- page()$state
            if (!is.null(saved$error)) return(list(state = "refused", text = layout[["bar_refused"]]))
            list(off = step_off(), state = state, text = switch(state, ready = layout[["record_bar_ready"]],
                done = layout[["record_bar_done"]]))
        })
        head <- shiny::reactive({
            if (!is.null(saved$error$part)) return(layout[["record_head_failed"]])
            if (!is.null(earlier_at())) return(layout[["record_head_earlier"]])
            if (is.null(saved$bundle) || is.na(report())) return(layout[["record_head_none"]])
            sprintf(layout[["record_head_done"]], report())
        })
        integrationRegisterPage(output, workflow_data, "integration_record", page, bar, head)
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
