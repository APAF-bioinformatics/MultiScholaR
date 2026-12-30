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

# KIT-108 W3 (D2): the shared Summary & Export tab (kit-101 design 4.10), from the lipid and metab summary modules at
# 5be34ee5 (mod_lipid_summary.R's markup; the observers of mod_lipid_summary_*_helpers.R and
# mod_metab_summary_*_helpers.R, and trx's export panel, mod_trx_summary.R; deleted by W3). `mod_omic_summary_ui(id,
# config)` renders an omic's `summary` group: today's layout (byte-identical, W1 (a)) with the group's placeholder,
# description and test ids, and each export step's panel above the parameters. `mod_omic_summary_server(...)` holds the
# tab's reactive values, today's initial outputs, the label's prefill, the template status, the save, copy, report,
# GitHub and session-export observers with today's `req` gates and F-11's refusal notices, and one panel server per
# export step. Each observer calls one core entry (utils_workflow_summary.R), which notifies through the frame's
# callbacks; the frame renders. The texts a step renders are those of the values the observer passed (the label and
# description at the click). Functions a test mocks are called by name, or read from the configuration built when the
# server starts. The module frame keeps no locals (the testServer masking rule; test-omic-design-module.R). Recorded
# divergences from conventions/R-shiny.md, kept under conventions/R.md's existing-code scope rule: the copy and the
# render are not ExtendedTasks (D3 keeps them in process); the wellPanel/fluidRow markup is kept byte-identical; the
# moved functions keep their names.

#' The Summary & Export tab's UI: the layout of an omic's `summary` group.
#' @param id The module id.
#' @param config The omic's `summary` group (`omicGuiConfig(<omic>)$summary`).
#' @return A tag list.
#' @noRd
mod_omic_summary_ui <- function(id, config) {
    ns <- shiny::NS(id)
    tp <- config$testid
    # KIT-245 (b) (VAL-244): "Push to GitHub" is not offered in the installed application, recognised by MSR_BUNDLE
    # (its Windows shell, its Linux launcher and its systemd units set it); elsewhere the panel is unchanged.
    installed_application <- nzchar(Sys.getenv("MSR_BUNDLE"))

    shiny::tagList(
        shiny::fluidPage(
            shiny::h3("Session Summary & Report Generation"),
            lapply(config$export_steps, omicSummaryExportStepUi, ns = ns),

            shiny::fluidRow(
                # Left column: Workflow Parameters
                shiny::column(6,
                    shiny::wellPanel(
                        shiny::h4("Workflow Parameters"),
                        shiny::textInput(ns("experiment_label"), "Experiment Label:",
                                        value = "", placeholder = config$placeholder),
                        shiny::uiOutput(ns("experiment_label_missing")),
                        shiny::textAreaInput(ns("description"), "Description:",
                                            value = config$description,
                                            rows = 3, resize = "vertical"),
                        shiny::br(),
                        testid(
                            shiny::actionButton(ns("save_workflow_args"), "Save Workflow Arguments",
                                               class = "btn-primary", icon = shiny::icon("save")),
                            paste0(tp, "-summary-save-args")
                        )
                    )
                ),

                # Right column: File Management
                shiny::column(6,
                    shiny::wellPanel(
                        shiny::h4("File Management"),
                        shiny::br(),
                        testid(
                            shiny::actionButton(ns("copy_to_publication"), "Copy to Publication Directory",
                                               class = "btn-info", icon = shiny::icon("copy")),
                            paste0(tp, "-summary-copy-publication")
                        ),
                        shiny::br(), shiny::br(),
                        # KIT-445 (4a): a box only its button fills is shown once the button has been clicked: an output with
                        # no value keeps Shiny's busy spinner, and this one showed it before any click.
                        shiny::conditionalPanel(
                            condition = paste0("input['", ns("copy_to_publication"), "'] > 0"),
                            omicSummaryWrappedText(shiny::verbatimTextOutput(ns("copy_status")))
                        )
                    )
                )
            ),

            shiny::fluidRow(
                # Left column: Report Generation
                shiny::column(6,
                    shiny::wellPanel(
                        shiny::h4("Report Generation"),
                        shiny::textOutput(ns("template_status")),
                        shiny::br(),
                        testid(
                            shiny::actionButton(ns("generate_report"), "Generate Report",
                                               class = "btn-success", icon = shiny::icon("file-pdf")),
                            paste0(tp, "-summary-generate-report")
                        ),
                        shiny::br(), shiny::br(),
                        shiny::conditionalPanel(
                            condition = paste0("output['", ns("report_ready"), "']"),
                            testid(
                                shiny::downloadButton(ns("download_report"), "Download Report",
                                                     class = "btn-success"),
                                paste0(tp, "-summary-download-report")
                            )
                        )
                    )
                ),

                # Right column: GitHub Integration (Optional)
                shiny::column(6,
                    shiny::wellPanel(
                        shiny::h4("Version Control (Optional)"),
                        if (installed_application) {
                            shiny::p(paste("Pushing to GitHub is not available in the installed application.",
                                "To keep this analysis under version control, use your usual Git tool; note that",
                                "the project's scripts folder holds copies of your input files and analysis data,",
                                "which you may not be allowed to share."))
                        } else {
                            shiny::checkboxInput(ns("enable_github"), "Enable GitHub Push", FALSE)
                        },
                        if (!installed_application) shiny::conditionalPanel(
                            condition = paste0("input['", ns("enable_github"), "']"),
                            shiny::textInput(ns("github_org"), "GitHub Organization:", ""),
                            shiny::textInput(ns("github_email"), "GitHub Email:", ""),
                            shiny::textInput(ns("github_username"), "GitHub Username:", ""),
                            shiny::textInput(ns("project_id"), "Project ID:", ""),
                            shiny::br(),
                            shiny::actionButton(ns("push_to_github"), "Push to GitHub",
                                               class = "btn-warning", icon = shiny::icon("github"))
                        )
                    )
                )
            ),

            shiny::fluidRow(
                shiny::column(12,
                    shiny::wellPanel(
                        shiny::h4("Session Summary"),
                        omicSummaryWrappedText(shiny::verbatimTextOutput(ns("session_summary"))),
                        shiny::br(),
                        testid(
                            shiny::actionButton(ns("export_session_state"), "Export Session State (.RDS)",
                                               class = "btn-secondary", icon = shiny::icon("download")),
                            paste0(tp, "-summary-export-state")
                        ),
                        # KIT-339 (T17): the export's result stays on screen (DRAFT wording; set by the handler)
                        shiny::conditionalPanel(
                            condition = paste0("input['", ns("export_session_state"), "'] > 0"),
                            omicSummaryWrappedText(shiny::verbatimTextOutput(ns("export_state_status")))
                        )
                    )
                )
            )
        )
    )
}

#' An export step's panel (D4; trx's `trxSummaryExportUi` at 5be34ee5, mod_trx_summary.R:43-54): its title, help text,
#' the choice's output, the Run button, the status and the figure.
#' @noRd
omicSummaryExportStepUi <- function(step, ns) {
    shiny::fluidRow(shiny::column(12, shiny::wellPanel(
        shiny::h4(step$title),
        do.call(shiny::helpText, as.list(step$help)),
        shiny::uiOutput(ns(step$choice$output)),
        testid(shiny::actionButton(ns(step$button$input), step$button$label, class = step$button$class,
            icon = shiny::icon(step$button$icon)), step$button$testid),
        shiny::br(), shiny::br(), shiny::verbatimTextOutput(ns(step$status$output)),
        shinyjqui::jqui_resizable(shiny::imageOutput(ns(step$figure$output), height = step$figure$height)))))
}

#' The Summary & Export tab's server.
#' @param id,project_dirs,omic_type,experiment_label,workflow_data The tab's arguments, as the shell's `summary` call
#'   passes them (`server(module_id, project_dirs, omic, label, data)`).
#' @param config The omic's `summary` group (`omicGuiConfig(<omic>)$summary`).
#' @return The tab's reactive values.
#' @noRd
mod_omic_summary_server <- function(id, project_dirs, omic_type, experiment_label, workflow_data, config) {
    shiny::moduleServer(id, function(input, output, session) {
        runOmicSummaryServer(input, output, session, project_dirs, omic_type, experiment_label, workflow_data, config)
    })
}

#' The tab's registrations, in today's order: the export steps' panels, the label's prefill, the reactive values, the
#' template status, the save, copy, report, GitHub and session-export observers, then the initial outputs.
#' @noRd
runOmicSummaryServer <- function(input, output, session, projectDirs, omicType, experimentLabel, workflowData, config) {
    lapply(config$export_steps, function(step) {
        registerOmicSummaryExportStep(input, output, session, step, workflowData, projectDirs[[omicType]], omicType)
    })
    if (!is.null(experimentLabel)) shiny::updateTextInput(session, "experiment_label", value = experimentLabel)
    values <- shiny::reactiveValues(workflow_args_saved = FALSE, files_copied = FALSE, report_generated = FALSE,
        report_path = NULL)
    # KIT-212 (VAL-172; implementation audit K212-I02): the DA the last successful Copy was made under, kept outside
    # `values` (whose fields the Summary captures record).
    copied <- new.env(parent = emptyenv())
    # G1-07, G3-01: nothing saved, copied or reported for an earlier analysis counts.
    onOmicAnalysisRestart(workflowData, function() {
        values$workflow_args_saved <- values$files_copied <- values$report_generated <- FALSE
        values$report_path <- NULL
        copied$da <- copied$error <- copied$status <- copied$unmade <- copied$without_da <- NULL
        output$session_summary <- shiny::renderText("Ready to save workflow parameters and generate report")
        output$copy_status <- output$export_state_status <- shiny::renderText(NULL)
        output$report_ready <- shiny::reactive(FALSE)
        shiny::outputOptions(output, "report_ready", suspendWhenHidden = FALSE)
    }, "session_summary")
    # An Undo leaves no integration input behind that the integration could take.
    shiny::observeEvent(workflowData$analysis_undone, {
        if (!"session_summary" %in% workflowData$analysis_undone$steps) return()
        paths <- projectDirs[[omicType]]
        directory <- paths$integration_dir %||% if (!is.null(paths$base_dir)) file.path(paths$base_dir, "integration")
        input <- tryCatch(removeOmicIntegrationInput(directory, omicType), error = function(e) {
            shiny::showNotification(cli::ansi_strip(conditionMessage(e)), type = "warning", duration = NULL)
            character()
        })
        aside <- attr(input, "set_aside")
        said <- c(if (length(input)) "The earlier integration input of this omic was removed.",
            if (length(aside)) workflowSummaryOlderInputText(aside, TRUE))
        if (length(said)) shiny::showNotification(paste(said, collapse = " "), type = "warning", duration = 15)
    }, ignoreInit = TRUE)
    attr(values, "copied") <- copied

    output$template_status <- shiny::renderText({
        shiny::req(projectDirs)
        workflowSummaryTemplateStatus(config, projectDirs, omicType)
    })

    shiny::observeEvent(input$save_workflow_args, {
        if (workflowPressRefused(session)) return(invisible(NULL))
        if (omicSummaryLabelMissing(output, input$experiment_label, "saved")) return(invisible(NULL))
        omicSummarySave(output, values, input$experiment_label, input$description, projectDirs, omicType, workflowData,
            config)
    })

    shiny::observeEvent(input$experiment_label, {
        if (nzchar(input$experiment_label)) output$experiment_label_missing <- shiny::renderUI(NULL)
    })

    shiny::observeEvent(input$copy_to_publication, {
        if (workflowPressRefused(session)) return(invisible(NULL))
        if (omicSummaryLabelMissing(output, input$experiment_label, "copied")) return(invisible(NULL))
        if (omicSummaryAsksWithoutDa("copy", workflowData, omicType, projectDirs[[omicType]], config$copy$required)) {
            return(omicSummaryAskWithoutDa(session, copied, "copy", omicType))
        }
        omicSummaryCopyPress(input, output, session, values, projectDirs, omicType, workflowData, config)
    }, ignoreInit = TRUE)

    shiny::observeEvent(input$without_da_cancel, {
        copied$without_da <- NULL
        shiny::removeModal()
    })

    # "Go on without it": the press as it is. The question is taken once, so a double click acts once.
    shiny::observeEvent(input$without_da_go, {
        if (workflowPressRefused(session)) return(invisible(NULL))
        action <- copied$without_da
        shiny::req(action, input$experiment_label)
        copied$without_da <- NULL
        shiny::removeModal()
        press <- if (identical(action, "report")) omicSummaryReportPress else omicSummaryCopyPress
        press(input, output, session, values, projectDirs, omicType, workflowData, config)
    })

    shiny::observeEvent(input$generate_report, {
        if (workflowPressRefused(session)) return(invisible(NULL))
        # KIT-212 (K212-I02): a DA run since the last Copy makes the copied files another analysis's; Copy is asked for again.
        if (isTRUE(values$files_copied) && !identical(copied$da, omicSummaryDaReference(workflowData))) values$files_copied <- FALSE
        # KIT-101 F-11: a refused report says why before the gate stops it.
        if (!shiny::isTruthy(input$experiment_label)) {
            shiny::showNotification("Please enter an experiment label before generating the report.", type = "warning")
        } else if (!isTRUE(values$files_copied) && !is.null(copied$error)) {
            shiny::showNotification(paste("The report was not made: the last copy to the publication directory stopped.",
                "Reason:", sub("([^.!?])$", "\\1.", trimws(copied$error)),
                # a reason that already names the button is not followed by the same instruction again
                if (grepl("'Copy to Publication Directory'", copied$error, fixed = TRUE))
                    "Do that before generating the report." else
                    "Then press 'Copy to Publication Directory' again before generating the report."), type = "warning",
                duration = 10)
        } else if (!isTRUE(values$files_copied)) {
            shiny::showNotification(paste("Please copy the results to the publication directory before generating the report",
                "(Copy to Publication Directory)."), type = "warning")
        }
        # A copy stopped by older files: its reason names a dialog, so the dialog is opened again (its button copies).
        # without a label the dialog's button could do nothing, so the dialog waits for one
        if (!isTRUE(values$files_copied) && !is.null(copied$error) && shiny::isTruthy(input$experiment_label)) {
            refused <- tryCatch(assertWorkflowSummaryDaCurrent(workflowData, omicType, projectDirs[[omicType]],
                files = TRUE), error = function(e) e)
            if (inherits(refused, "error")) omicSummaryOfferSetAside(session, copied, refused$unmade, "copy")
        }
        shiny::req(input$experiment_label)
        shiny::req(values$files_copied)
        if (omicSummaryAsksWithoutDa("report", workflowData, omicType, projectDirs[[omicType]])) {
            return(omicSummaryAskWithoutDa(session, copied, "report", omicType))
        }
        omicSummaryReportPress(input, output, session, values, projectDirs, omicType, workflowData, config)
    })

    shiny::observeEvent(input$set_aside_cancel, {
        pending <- copied$unmade
        copied$unmade <- NULL
        shiny::removeModal()
        shiny::req(pending)
        omicSummaryShowCopyStatus(output, values, paste(c(copied$status, paste0("Nothing was moved. Press '",
            omicSummaryPressName(pending$action), "' again.")), collapse = "\n"))
    })

    # The button of the older-files dialog: the listed files are moved, then the refused press is made again.
    shiny::observeEvent(input$set_aside_unmade, {
        if (workflowPressRefused(session)) return(invisible(NULL))
        pending <- copied$unmade
        shiny::req(pending, input$experiment_label)
        copied$unmade <- NULL
        shiny::removeModal()
        if (!omicSummarySetAside(pending$files, projectDirs[[omicType]], omicType, workflowData, pending$action)) {
            return(invisible(NULL))
        }
        press <- if (identical(pending$action, "report")) omicSummaryReportPress else omicSummaryCopyPress
        press(input, output, session, values, projectDirs, omicType, workflowData, config)
    })

    shiny::observeEvent(input$push_to_github, {
        if (workflowPressRefused(session)) return(invisible(NULL))
        # KIT-245 (b), audit I04: the installed application offers no push, whatever inputs a client sends.
        if (nzchar(Sys.getenv("MSR_BUNDLE"))) return(invisible(NULL))
        shiny::req(input$enable_github, input$github_org, input$github_email, input$github_username, input$project_id)
        shiny::req(values$report_generated)
        omicSummaryGithub(output, input$experiment_label, input$description, input$github_org, input$github_email,
            input$github_username, input$project_id, projectDirs, omicType,
            saved = omicSummaryArgsSaved(values, workflowData, projectDirs[[omicType]]))
    })

    shiny::observeEvent(input$export_session_state, {
        if (workflowPressRefused(session)) return(invisible(NULL))
        if (!nzchar(input$experiment_label %||% "")) {
            output$export_state_status <- shiny::renderText("Enter an experiment label before exporting the session state.")
            return(invisible(NULL))
        }
        message <- NULL
        saved <- writeWorkflowSummarySessionState(config, workflowData, projectDirs, omicType, input$experiment_label,
            input$description, values = list(workflow_args_saved = values$workflow_args_saved,
                files_copied = values$files_copied, report_generated = values$report_generated,
                report_path = values$report_path), notify = function(text, type, duration) {
                if (identical(type, "error")) message <<- text
                omicSummaryNotify(text, type, duration)
            })
        text <- if (is.null(saved)) message %||% "The session state was not saved." else
            paste0("Session state saved to: ", saved, omicSummarySessionStateNote(omicType))
        output$export_state_status <- shiny::renderText(text)
    })

    output$session_summary <- shiny::renderText({
        "Ready to save workflow parameters and generate report"
    })
    output$experiment_label_missing <- shiny::renderUI(NULL)
    output$report_ready <- shiny::reactive({ FALSE })
    shiny::outputOptions(output, "report_ready", suspendWhenHidden = FALSE)

    invisible(values)
}

#' KIT-212 (VAL-172; K212-I02): the store's current DA manifest (its entity id), or NULL without a reference-state owner or a
#' DA: what a Copy was made under, so that the Report asks for Copy again after a later DA.
#' @noRd
omicSummaryDaReference <- function(workflowData) {
    manager <- shiny::isolate(workflowData$state_manager)
    if (!usesWorkflowReferenceStates(manager)) return(NULL)
    manager$.context$snapshot$da_results$entity_id
}

#' Whether the experiment label is empty; if so it is said under the label's field (`done` is what was not done).
#' @noRd
omicSummaryLabelMissing <- function(output, label, done) {
    missing <- !shiny::isTruthy(label)
    if (missing) output$experiment_label_missing <- shiny::renderUI(shiny::p(class = "text-danger", role = "alert",
        paste0("Enter an experiment label first. Nothing was ", done, ".")))
    missing
}

#' The core's notifications, shown.
#' @noRd
omicSummaryNotify <- function(message, type, duration) {
    shiny::showNotification(message, type = type, duration = duration)
}

#' The core's progress steps, shown.
#' @noRd
omicSummaryProgress <- function(value, detail) shiny::incProgress(value, detail = detail)

#' Whether the workflow arguments are saved: a Save of this session, or a saved analysis record that describes the
#' current analysis (a session opened again).
#' @noRd
omicSummaryArgsSaved <- function(values, workflowData, paths) {
    shiny::isolate({
        status <- workflowSummarySaveStatus(workflowData$state_manager, paths$source_dir)
        # a Save of this session does not stand once the analysis has changed
        identical(status, "current") || isTRUE(values$workflow_args_saved) && !identical(status, "changed")
    })
}

#' The session summary's first line and status words on the saved arguments.
#' @noRd
omicSummaryArgsHeading <- function(saved) if (saved) "Workflow args created for:" else "Experiment:"
omicSummaryArgsWord <- function(saved) if (saved) "Arguments saved [OK]" else
    "Arguments not saved (press 'Save Workflow Arguments')"

#' The save: the core's `saveWorkflowSummaryParameters`, then the session summary.
#' @noRd
omicSummarySave <- function(output, values, label, description, projectDirs, omicType, workflowData, config) {
    # An earlier Save's success does not stand while this one runs (DRAFT wording for the owner).
    output$session_summary <- shiny::renderText("This Save is running. Its result replaces this line when it ends.")
    saveWorkflowSummaryParameters(config, workflowData, projectDirs, omicType, label, description,
        notify = omicSummaryNotify,
        done = function(saved) {
            values$workflow_args_saved <- TRUE
            output$session_summary <- shiny::renderText({
                paste(
                    "Study parameters created for:", label,
                    "\nDescription:", description,
                    "\nTimestamp:", Sys.time(),
                    "\nFile:", saved$studyParamsFile,
                    "\nSource: the settings of your final analysis",
                    "\nIntegration file:", paste(c(saved$integrationFile, saved$integrationNote), collapse = "\n"),
                    "\nStatus: Parameters saved [OK]"
                )
            })
        },
        failed = function(error) {
            values$workflow_args_saved <- FALSE
            # This Save's own result replaces what an earlier Save left on the page (DRAFT wording for the owner).
            text <- paste(c("This Save did not finish.", paste("Time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
                workflowSummaryFailureSentence(error), error$integration_note), collapse = "\n")
            output$session_summary <- shiny::renderText(text)
        })
}

#' Whether a press of Copy or Generate Report asks first (G3-43): no differential analysis has been run and nothing
#' else refuses the press (a refusal is then said by the press itself).
#' @param action `"copy"` or `"report"`.
#' @param workflowData The workflow bus.
#' @param omicType The omic.
#' @param paths The omic's project paths.
#' @param required `config$copy$required`: a copy that would lack its design matrix is refused, so nothing is asked.
#' @return TRUE or FALSE.
#' @noRd
omicSummaryAsksWithoutDa <- function(action, workflowData, omicType, paths, required = NULL) {
    manager <- workflowData$state_manager
    if (!usesWorkflowReferenceStates(manager) || !identical(workflowDaResultStatus(manager), "none")) return(FALSE)
    if (identical(action, "copy") && "Design Matrix" %in% required &&
        !file.exists(file.path(paths$source_dir, "design_matrix.tab")) &&
        length(workflowSummaryMissingRequired("Design Matrix", paths, NULL, workflowData$design_matrix, FALSE, FALSE))) {
        return(FALSE)
    }
    !inherits(tryCatch({
        if (identical(action, "report")) assertWorkflowSummaryHeadFinal(workflowData, omicType)
        assertWorkflowSummaryDaCurrent(workflowData, omicType, paths, files = TRUE)
        assertWorkflowDaPublicationComplete(paths)
        assertWorkflowSummarySaveCurrent(workflowData, paths)
        if (identical(action, "report")) assertWorkflowSummaryEnrichmentCurrent(workflowData, omicType, paths)
    }, error = function(e) e), "error")
}

#' The question itself (DRAFT wording), named as the omic's analysis page is.
#' @noRd
omicSummaryAskWithoutDa <- function(session, copied, action, omicType) {
    copied$without_da <- action
    analysis <- if (omicType %in% c("proteomics", "transcriptomics")) "differential expression analysis" else
        "differential analysis"
    shiny::showModal(shiny::modalDialog(
        title = paste("No", analysis, "has been run"),
        shiny::p(sprintf("The %s has not been run, so the %s will have no differential results. Run it first, or go on without it?",
            analysis, if (identical(action, "report")) "report" else "copied results")),
        footer = shiny::tagList(shiny::actionButton(session$ns("without_da_cancel"), "Cancel", class = "msr-cancel"),
            shiny::actionButton(session$ns("without_da_go"), "Go on without it", class = "btn-primary"))))
    invisible(NULL)
}

#' A press of Copy: the copy, what it was made under, and the offer to move older files aside when that stopped it.
#' @noRd
omicSummaryCopyPress <- function(input, output, session, values, projectDirs, omicType, workflowData, config) {
    copied <- attr(values, "copied")
    result <- omicSummaryCopy(output, values, input$experiment_label, input$description, projectDirs, omicType,
        workflowData, config)
    if (is.null(result$error)) copied$da <- omicSummaryDaReference(workflowData)
    copied$error <- result$error
    omicSummaryOfferSetAside(session, copied, result$unmade, "copy")
}

#' A press of Generate Report, after its gates: the report, and the same offer.
#' @noRd
omicSummaryReportPress <- function(input, output, session, values, projectDirs, omicType, workflowData, config) {
    report <- omicSummaryReport(output, values, input$experiment_label, input$description, projectDirs, omicType,
        workflowData, config)
    omicSummaryOfferSetAside(session, attr(values, "copied"), report$unmade, "report")
}

#' The dialog that lists the older files and offers to move them aside (DRAFT wording). Nothing without such files.
#' @noRd
omicSummaryOfferSetAside <- function(session, copied, files, action) {
    copied$unmade <- if (length(files)) list(files = files, action = action)
    if (!length(files)) return(invisible(NULL))
    shiny::showModal(shiny::modalDialog(
        title = if (length(files) == 1L) "An older results file is in the results folder" else
            "Older results files are in the results folder",
        shiny::p(sprintf(paste("Your current analysis did not make %s (for example, comparisons you have since changed).",
            "The button moves %s into a new folder in this project's scripts folder, named set_aside_before_copy_ and the",
            "date and time, then %s. Nothing is deleted."),
            if (length(files) == 1L) "this file" else sprintf("these %d files", length(files)),
            if (length(files) == 1L) "it" else "them",
            if (identical(action, "report")) "makes the report" else "copies your results")),
        shiny::tags$pre(style = "max-height: 300px; overflow: auto; white-space: pre-wrap;",
            paste(files, collapse = "\n")),
        footer = shiny::tagList(shiny::actionButton(session$ns("set_aside_cancel"), "Cancel", class = "msr-cancel"),
            shiny::actionButton(session$ns("set_aside_unmade"),
            paste("Move", if (length(files) == 1L) "this file" else "these files",
                if (identical(action, "report")) "and make the report" else "and copy"),
            class = "btn-primary")),
        size = "l"))
    invisible(NULL)
}

#' The button a press of which is made again, by its action.
#' @noRd
omicSummaryPressName <- function(action) if (identical(action, "report")) "Generate Report" else "Copy to Publication Directory"

#' Move the older files and say what happened (DRAFT wording).
#' @return TRUE when the refused press can be made again.
#' @noRd
omicSummarySetAside <- function(files, paths, omicType, workflowData, action = "copy") {
    moved <- tryCatch(setAsideWorkflowDaFiles(files, workflowData, omicType, paths), error = function(e) e)
    if (inherits(moved, "error")) {
        gone <- files[!file.exists(files)]
        said <- if (length(gone)) {
            paste0("The files were not all moved back. Look for these in the set_aside_before_copy_ folder in ",
                paths$source_dir, ": ", paste(basename(gone), collapse = ", "), ". ")
        } else {
            "No file was moved (any already moved was put back). "
        }
        press <- paste0("press '", omicSummaryPressName(action), "' again.")
        text <- paste0(said, "Reason: ", cli::ansi_strip(conditionMessage(moved)), ". ",
            if (inherits(moved, "workflow_set_aside_file")) {
                paste("Close any program that has it open, then", press)
            } else if (inherits(moved, "workflow_set_aside_folder")) {
                paste("Allow writing to that folder, then", press)
            } else paste0("P", substring(press, 2L)))
        logger::log_error(logger::skip_formatter(text))
        omicSummaryNotify(text, "error", NULL)
        return(FALSE)
    }
    if (moved$count > 0L) {
        text <- sprintf("Moved %d file%s into %s. Nothing was deleted; moved_files.txt there lists where they were.",
            moved$count, if (moved$count == 1L) "" else "s", moved$folder)
        logger::log_info(logger::skip_formatter(text))
        omicSummaryNotify(text, "message", NULL)
        # The session file written before the move still holds the files, and loading it would bring them back.
        behind <- if (identical(omicType, "proteomics")) protSummaryEnsureSessionFile(workflowData, paths$source_dir, renew = TRUE)
        if (!is.null(behind)) omicSummaryNotify(behind, "warning", NULL)
    }
    TRUE
}

#' The copy: the core's `copyWorkflowSummaryResults` under the progress display, then the copy status and the session
#' summary.
#' @noRd
omicSummaryCopy <- function(output, values, label, description, projectDirs, omicType, workflowData, config) {
    copied <- shiny::withProgress(message = "Copying files to publication directory...",
        copyWorkflowSummaryResults(config, workflowData, projectDirs, omicType, label, description,
            argsSaved = values$workflow_args_saved, notify = omicSummaryNotify))
    earlier <- values$report_path
    retired <- omicSummaryRetireReport(output, values)
    if (!is.null(copied$error)) {
        if (!is.null(retired) && file.exists(earlier)) retired <- paste(retired, "The earlier report is still in the results folder.")
        # An earlier copy of this session does not stand for this one: the report is asked for after a copy that works.
        values$files_copied <- FALSE
        omicSummaryShowCopyStatus(output, values, paste(c(paste("Error:", copied$error), retired), collapse = "\n"))
        return(invisible(copied))
    }
    values$files_copied <- TRUE
    values$files_copied_status <- omicSummaryCopyStatusWord(copied)
    # What the copy lacks because it was never made, which is not a failed file.
    status <- paste(c(omicSummaryCopyStatusText(copied),
        omicSummaryCopiedAgainText(copied$earlier, projectDirs[[omicType]]$results_summary_dir),
        workflowSummaryNotMadeText(projectDirs[[omicType]], omicType),
        retired), collapse = "\n")
    omicSummaryShowCopyStatus(output, values, status)
    saved <- omicSummaryArgsSaved(values, workflowData, projectDirs[[omicType]])
    output$session_summary <- shiny::renderText({
        paste(
            omicSummaryArgsHeading(saved), label,
            "\nDescription:", description,
            "\nTimestamp:", Sys.time(),
            paste0("\nStatus: ", omicSummaryArgsWord(saved), ", ", omicSummaryCopyStatusWord(copied))
        )
    })
    invisible(copied)
}

#' The line on a repeated copy (DRAFT wording): the files now in the copy and where the earlier one is.
#' @param earlier The backup folder the earlier copy was moved into, or NULL.
#' @return NULL without an earlier copy.
#' @noRd
omicSummaryCopiedAgainText <- function(earlier, folder) {
    if (is.null(earlier)) return(NULL)
    count <- length(list.files(folder, recursive = TRUE))
    sprintf("Copied again: %d file%s. The earlier copy is kept in %s.", count, if (count == 1L) "" else "s", earlier)
}

#' Show the copy status and keep it, so that its request for a new report can be taken out once that report is made.
#' @noRd
omicSummaryShowCopyStatus <- function(output, values, status) {
    kept <- attr(values, "copied")
    if (!is.null(kept)) kept$status <- status
    output$copy_status <- shiny::renderText(status)
}

#' A report made before a copy belongs to what that copy replaces: the copy moves the publication directory to a backup
#' folder, and may follow a new analysis. Its download button goes, and the copy status asks for the report again.
#' @return NULL without an earlier report; else one line for the copy status.
#' @noRd
omicSummaryRetireReport <- function(output, values) {
    path <- values$report_path
    if (is.null(path)) return(NULL)
    values$report_path <- NULL
    output$report_ready <- shiny::reactive({ FALSE })
    shiny::outputOptions(output, "report_ready", suspendWhenHidden = FALSE)
    paste0(if (!file.exists(path)) "The report made before this copy is now in the backup folder of the earlier results. ",
        "Generate the report again.")
}

#' KIT-339 (T05): the files that could not be copied, counted and named (DRAFT wording).
#' @param optional The copy's `optional` records (`display_name`).
#' @return A string.
#' @noRd
omicSummaryNotCopiedText <- function(optional) {
    # a record without a display name is named by its file or step (`source`, `path`, `type`)
    names <- vapply(optional, function(failure) {
        label <- failure$display_name %||% basename(as.character(failure$source %||% failure$path %||% "")[1L])
        if (!nzchar(label)) label <- as.character(failure$type %||% "a file")[1L]
        written <- as.character(failure$files %||% character())
        if (!length(written)) return(as.character(label)[1L])
        sprintf("%s (%s)", as.character(label)[1L], paste(vapply(unique(dirname(written)), function(folder)
            paste(paste(basename(written[dirname(written) == folder]), collapse = ", "), "in", folder), character(1)),
            collapse = "; "))
    }, character(1))
    text <- sprintf("%d %s could not be copied: %s.", length(names), if (length(names) == 1L) "file" else "files",
        paste(names, collapse = "; "))
    # DRAFT: the enrichment's tables are made again only by the enrichment
    if (any(vapply(optional, function(failure) identical(failure$type, "enrichment_missing"), logical(1)))) {
        text <- paste(text, "The enrichment result tables are not in this project's folder.",
            "To include them, run the enrichment analysis again.")
    }
    # no record of the figure's table (DRAFT): say why and where a file of its name is; filtering again is not advised,
    # it draws a poorer figure and puts the enrichment out of date
    unrecorded <- Filter(function(failure) !is.null(failure$unrecorded_in), optional)
    if (length(unrecorded)) {
        folders <- unrecorded[[1L]]$unrecorded_in
        return(paste(text, if (!length(folders)) {
            "This project has no record of which table the filter figure belongs to, so none is copied."
        } else {
            paste0("This project was made with an earlier version, which did not record which table the figure belongs to. ",
                if (length(folders) == 1L) paste0("The figure is in ", folders, ". Check that it belongs") else
                    paste0("Figures of that name are in ", paste(folders, collapse = " and "), ". Check which belongs"),
                " to this analysis before using it.")
        }))
    }
    # a filter figure that cannot be found is drawn again only by the filter itself
    no_figure <- any(vapply(optional, function(failure) identical(failure$display_name, "Correlation Filtered Plots") &&
        isTRUE(startsWith(as.character(failure$error)[1L], "Source file not found")), logical(1)))
    if (no_figure) text <- paste(text, "To include it, apply or skip the correlation filter again on the Normalization tab,",
        "then run the differential analysis again.")
    text
}

#' KIT-339 (T05): the copy's part of the session summary's status line: OK, a warning with the count of files not
#' copied, or the failed workbook.
#' @param copied As `omicSummaryCopyStatusText`'s.
#' @return A string.
#' @noRd
omicSummaryCopyStatusWord <- function(copied) {
    if (length(copied$failed) > 0L) return("Files copied [FAIL: combined results workbook]")
    if (length(copied$optional) > 0L) return(sprintf("Files copied [WARNING: %d not copied]", length(copied$optional)))
    "Files copied [OK]"
}

#' KIT-339 (T05): an output that wraps its text instead of cutting it off at the card's edge.
#' @noRd
omicSummaryWrappedText <- function(output) {
    shiny::tagAppendAttributes(output, style = "white-space: pre-wrap; word-break: break-word; overflow-wrap: anywhere;")
}

#' The copy status line: a failed combined results workbook (A108-04) first, then optional missing artifacts, else
#' success.
#' @param copied `copyWorkflowSummaryResults`'s value, without an `error`.
#' @return A string.
#' @noRd
omicSummaryCopyStatusText <- function(copied) {
    if (length(copied$failed) > 0L) {
        return(paste0("The copy is incomplete: the combined results workbook failed: ",
            workflowSummaryWorkbookFailureText(copied$failed),
            if (length(copied$optional) > 0L) paste0(". ", omicSummaryNotCopiedText(copied$optional)), " [FAIL]"))
    }
    if (length(copied$optional) > 0L) {
        # KIT-339 (T05): the count and the names of the files that were not copied (DRAFT wording).
        paste0(omicSummaryNotCopiedText(copied$optional), " The other files were copied. [WARNING]")
    } else {
        "Files copied to publication directory successfully [OK]"
    }
}

#' What the exported session state file is for (A42): nothing in the application reads it back. The one file that reopens the
#' analysis is written by the normalisation tab's export button, named per omic. DRAFT WORDING FOR THE OWNER.
#' @return "" or a newline and the note.
#' @noRd
omicSummarySessionStateNote <- function(omicType = "proteomics") {
    button <- switch(omicType, proteomics = "Export Filtered Data Session", lipidomics = , metabolomics = ,
        transcriptomics = "Export Normalized Data", NULL)
    tab <- if (identical(omicType, "proteomics")) "Differential Expression" else "Differential Analysis"
    reopen <- if (is.null(button)) "" else
        sprintf(paste(" To continue from the normalised data later, press '%s' on the Normalization tab; then open this",
            "project, go to '%s' and press 'Load Filtered Session'. The differential analysis must then be run again."),
            button, tab)
    paste0("\nThis file is a snapshot of your settings, for your own records or for support. The application cannot reopen it.", reopen)
}

#' The report: the core's `renderWorkflowSummaryReport` under the progress display, then the rendered report's values,
#' its download and the session summary.
#' @noRd
omicSummaryReport <- function(output, values, label, description, projectDirs, omicType, workflowData, config) {
    earlier <- values$report_path
    made <- if (!is.null(earlier)) file.mtime(earlier)
    report <- renderWorkflowSummaryReport(config, workflowData, projectDirs, omicType, label, notify = omicSummaryNotify,
        progress = omicSummaryProgress, within = function(message, code) shiny::withProgress(message = message, code),
        description = description)
    # the press may have added the template to the project
    output$template_status <- shiny::renderText(workflowSummaryTemplateStatus(config, projectDirs, omicType))
    if (is.null(report$path)) {
        if (!is.null(earlier)) omicSummaryReportNotMade(output, values, label, description, projectDirs[[omicType]],
            workflowData, earlier, made)
        return(invisible(report))
    }
    values$report_generated <- TRUE
    values$report_path <- report$path
    if (!workflowSummaryHasDaResults(projectDirs[[omicType]], omicType)) {
        shiny::showNotification(paste("The report was made without differential results: no differential analysis has",
            "been run."), type = "warning", duration = 10)
    }
    # A33: the step bar marks the Summary done once the report is made.
    status <- workflowData$tab_status
    if (!is.null(status) && "session_summary" %in% names(status)) {
        status[["session_summary"]] <- "complete"
        workflowData$tab_status <- status
    }
    asked <- "Generate the report again."
    status <- attr(values, "copied")$status
    if (isTRUE(grepl(asked, status, fixed = TRUE))) {
        lines <- trimws(sub(asked, "", strsplit(status, "\n", fixed = TRUE)[[1L]], fixed = TRUE))
        omicSummaryShowCopyStatus(output, values, paste(lines[nzchar(lines)], collapse = "\n"))
    }
    output$report_ready <- shiny::reactive({ TRUE })
    shiny::outputOptions(output, "report_ready", suspendWhenHidden = FALSE)
    output$download_report <- shiny::downloadHandler(
        filename = function() basename(report$path),
        content = function(file) file.copy(report$path, file)
    )
    saved <- omicSummaryArgsSaved(values, workflowData, projectDirs[[omicType]])
    output$session_summary <- shiny::renderText({
        paste(
            omicSummaryArgsHeading(saved), label,
            "\nDescription:", description,
            "\nTimestamp:", Sys.time(),
            paste0("\nStatus: ", omicSummaryArgsWord(saved), ", ", values$files_copied_status %||% "Files copied [OK]",
                ", Report generated [OK]"),
            "\nReport location:", report$path
        )
    })
    invisible(report)
}

#' After a press that made no report, the session summary no longer calls the earlier one the result (DRAFT wording).
#' @param earlier,made The earlier report and its time before the press.
#' @noRd
omicSummaryReportNotMade <- function(output, values, label, description, paths, workflowData, earlier, made) {
    saved <- omicSummaryArgsSaved(values, workflowData, paths)
    stands <- if (!file.exists(earlier)) {
        "\nThe earlier report is no longer in the results folder."
    } else if (identical(file.mtime(earlier), made)) {
        paste0("\nThe earlier report of ", format(made, "%Y-%m-%d %H:%M"), " is still there: ", earlier)
    } else paste0("\nThe earlier report was replaced by an incomplete file: ", earlier)
    status <- paste0("\nStatus: ", omicSummaryArgsWord(saved), ", ", values$files_copied_status %||% "Files copied [OK]",
        ", New report not made")
    text <- paste(omicSummaryArgsHeading(saved), label, "\nDescription:", description, "\nTimestamp:", Sys.time(),
        status, stands)
    output$session_summary <- shiny::renderText(text)
}

#' The GitHub push (`pushProjectToGithubFromDirs`), then the session summary.
#' @noRd
omicSummaryGithub <- function(output, label, description, org, email, username, projectId, projectDirs, omicType,
    saved = FALSE) {
    shiny::withProgress(message = "Pushing to GitHub...", tryCatch({
        options(github_org = org, github_user_email = email, github_user_name = username)
        pushProjectToGithubFromDirs(project_dirs = projectDirs, omic_type = omicType, experiment_label = label,
            project_id = projectId)
        shiny::showNotification("Successfully pushed to GitHub", type = "message")
        output$session_summary <- shiny::renderText({
            paste(
                omicSummaryArgsHeading(saved), label,
                "\nDescription:", description,
                "\nTimestamp:", Sys.time(),
                paste0("\nStatus: ", omicSummaryArgsWord(saved),
                    ", Files copied [OK], Report generated [OK], GitHub pushed [OK]")
            )
        })
        invisible(TRUE)
    }, error = function(e) {
        shiny::showNotification(paste("GitHub push failed:", conditionMessage(e)), type = "error", duration = 10)
        logger::log_error(logger::skip_formatter(paste("Failed to push to GitHub:", conditionMessage(e))))
        invisible(NULL)
    }))
}

#' An export step's panel server (D4; trx's `trxSummaryServer` at 5be34ee5, mod_trx_summary.R:96-117): the choice's
#' radio buttons (with the unavailable text when the head's design does not offer the alternative), the Run (the core's
#' `runWorkflowSummaryExportStep`; a failure notified with the step's error prefix), the status and the figure.
#' @noRd
registerOmicSummaryExportStep <- function(input, output, session, step, workflowData, experimentPaths, omicType) {
    shown <- shiny::reactiveVal(NULL)
    onOmicAnalysisRestart(workflowData, function() shown(NULL), "session_summary") # G1-07, G3-01
    choice <- step$choice
    output[[choice$output]] <- shiny::renderUI({
        workflowData$tab_status
        available <- choice$available(workflowData$state_manager)
        shiny::tagList(shiny::radioButtons(session$ns(choice$input), choice$label, choices = choice$choices(available),
            selected = choice$selected), if (!available) do.call(shiny::helpText, as.list(choice$unavailable)))
    })
    shiny::observeEvent(input[[step$button$input]], {
        if (workflowPressRefused(session, own = "_export$")) return(invisible(NULL))
        shiny::req(workflowData$state_manager)
        runWorkflowSummaryExportStep(step, workflowData, experimentPaths, input[[choice$input]] %||% choice$selected,
            done = shown, binding = omicGuiConfig(omicType)$binding$binding, failed = function(error) {
                message <- paste(step$error$prefix, trxConditionText(error))
                logger::log_error(message)
                shiny::showNotification(message, type = step$error$type, duration = step$error$duration)
            })
    })
    output[[step$status$output]] <- shiny::renderText(if (is.null(shown())) step$status$idle else shown()$text)
    output[[step$figure$output]] <- shiny::renderImage({
        shown()
        path <- file.path(experimentPaths[[step$figure$dir]] %||% "", step$figure$file)
        if (!is.null(shown()) && file.exists(path)) list(src = path, contentType = step$figure$image[["content_type"]],
            width = step$figure$image[["width"]], height = step$figure$image[["height"]], alt = step$figure$alt) else
            list(src = "", alt = step$figure$alt_idle)
    }, deleteFile = FALSE)
    invisible(shown)
}
