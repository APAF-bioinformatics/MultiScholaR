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
            shiny::h3("Summary and report"),
            omicSummaryBarUi(ns, tp),
            shiny::p(shiny::textOutput(ns("comparisons_note"), inline = TRUE)),
            # RNA: the RUVIII export comes before part 1, because the integration file needs it
            if (length(config$export_steps)) shiny::tagList(
                shiny::div(id = ns("export_steps_box"), lapply(config$export_steps, omicSummaryExportStepUi, ns = ns)),
                shinyjs::hidden(shiny::p(id = ns("export_not_needed"),
                    shiny::textOutput(ns("export_not_needed_why"), inline = TRUE)))),
            omicSummaryPartUi(ns, "save", "1. Save the analysis settings",
                shiny::textInput(ns("experiment_label"), "Experiment Label:",
                    value = "", placeholder = config$placeholder),
                shiny::uiOutput(ns("experiment_label_missing")),
                shiny::textAreaInput(ns("description"), "Description:", value = "",
                    placeholder = "One or two sentences describing the study; saved with the study parameters.",
                    rows = 3, resize = "vertical")),
            omicSummaryPartUi(ns, "copy", "2. Collect the results",
                # KIT-445 (4a): a box only its button fills is shown once the button has been clicked: an output with
                # no value keeps Shiny's busy spinner, and this one showed it before any click.
                shiny::conditionalPanel(
                    condition = paste0("input['", ns("copy_to_publication"), "'] > 0"),
                    omicSummaryWrappedText(shiny::verbatimTextOutput(ns("copy_status"))))),
            omicSummaryPartUi(ns, "report", "3. Make the report",
                shiny::textOutput(ns("template_status")),
                desktopResultsFolderButton("btn btn-default")), # NULL outside the installed app
            omicSummaryOptionalUi("Optional: export the session snapshot",
                shiny::uiOutput(ns("part_export")),
                testid(
                    shiny::actionButton(ns("export_session_state"), "Export Session State (.RDS)",
                        class = "btn-default", icon = shiny::icon("download")),
                    paste0(tp, "-summary-export-state")),
                omicSummaryWhyLine(ns("export_session_state")),
                # KIT-339 (T17): the export's result stays on screen (DRAFT wording; set by the handler)
                shiny::conditionalPanel(
                    condition = paste0("input['", ns("export_session_state"), "'] > 0"),
                    omicSummaryWrappedText(shiny::verbatimTextOutput(ns("export_state_status"))))),
            omicSummaryOptionalUi("Optional: push to GitHub",
                if (installed_application) {
                    shiny::p(paste("Pushing to GitHub is not available in the installed application.",
                        "To keep this analysis under version control, use your usual Git tool; note that",
                        "the project's scripts folder holds copies of your input files and analysis data,",
                        "which you may not be allowed to share."))
                } else {
                    shiny::tagList(
                        shiny::p(paste("Creates a private repository named after the Project ID in your GitHub",
                            "organisation and pushes this project's scripts folder to it. That folder holds copies",
                            "of your input files and analysis data, which you may not be allowed to share.",
                            "Needs a GitHub token already configured on this computer.")),
                        shiny::checkboxInput(ns("enable_github"), "Enable GitHub Push", FALSE))
                },
                if (!installed_application) shiny::conditionalPanel(
                    condition = paste0("input['", ns("enable_github"), "']"),
                    shiny::textInput(ns("github_org"), "GitHub Organisation:", ""),
                    shiny::textInput(ns("github_email"), "GitHub Email:", ""),
                    shiny::textInput(ns("github_username"), "GitHub Username:", ""),
                    shiny::textInput(ns("project_id"), "Project ID:", ""),
                    shiny::br(),
                    shiny::actionButton(ns("push_to_github"), "Push to GitHub",
                        class = "btn-default", icon = shiny::icon("github")),
                    omicSummaryWhyLine(ns("push_to_github")),
                    shiny::uiOutput(ns("part_github"))
                )),
            shiny::tags$details(shiny::tags$summary(style = "display: list-item;", "Details"),
                omicSummaryWrappedText(shiny::verbatimTextOutput(ns("session_summary"))))
        )
    )
}

#' An export step's panel (D4; trx's `trxSummaryExportUi` at 5be34ee5, mod_trx_summary.R:43-54): its title, help text,
#' the choice's output, the Run button, the status and the figure.
#' @noRd
omicSummaryExportStepUi <- function(step, ns) {
    # in view: the first sentence and what the integration file needs; the rest unchanged under "Why these defaults?"
    sentences <- strsplit(paste(step$help, collapse = " "), "(?<=[.]) ", perl = TRUE)[[1L]]
    open <- seq_along(sentences) == 1L | grepl("integration file", sentences, fixed = TRUE)
    first <- paste(sentences[open], collapse = " ")
    rest <- paste(sentences[!open], collapse = " ")
    shiny::fluidRow(shiny::column(12, shiny::wellPanel(
        shiny::h4(step$title),
        shiny::helpText(first),
        if (nzchar(rest)) shiny::tags$details(shiny::tags$summary(style = "display: list-item;", "Why these defaults?"), shiny::helpText(rest)),
        shiny::uiOutput(ns(step$choice$output)),
        # outlined until the next line asks for it: one filled button at a time
        testid(shiny::actionButton(ns(step$button$input), step$button$label, class = "btn-default",
            icon = shiny::icon(step$button$icon)), step$button$testid),
        omicSummaryWhyLine(ns(step$button$input)),
        shiny::br(), shiny::br(), shiny::verbatimTextOutput(ns(step$status$output)),
        shinyjs::hidden(shiny::div(id = ns(paste0(step$figure$output, "_box")),
            shinyjqui::jqui_resizable(shiny::imageOutput(ns(step$figure$output), height = "auto")))))))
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
    exports <- lapply(config$export_steps, function(step) {
        registerOmicSummaryExportStep(input, output, session, step, workflowData, projectDirs[[omicType]], omicType)
    })
    if (!is.null(experimentLabel)) shiny::updateTextInput(session, "experiment_label", value = experimentLabel)
    values <- shiny::reactiveValues(workflow_args_saved = FALSE, files_copied = FALSE, report_generated = FALSE,
        report_path = NULL)
    # KIT-212 (VAL-172; implementation audit K212-I02): the DA the last successful Copy was made under, kept outside
    # `values` (whose fields the Summary captures record).
    copied <- new.env(parent = emptyenv())
    # What the page shows of the parts (when each was done, what was refused), kept outside `values` likewise.
    marks <- shiny::reactiveValues(generation = 0L)
    attr(values, "marks") <- marks
    attr(values, "exports") <- exports
    # G1-07, G3-01: nothing saved, copied or reported for an earlier analysis counts.
    onOmicAnalysisRestart(workflowData, function() {
        values$workflow_args_saved <- values$files_copied <- values$report_generated <- FALSE
        values$report_path <- NULL
        copied$da <- copied$error <- copied$status <- copied$unmade <- copied$without_da <- NULL
        marks$refused <- marks$save_at <- marks$copy_at <- marks$report_at <- marks$export_at <- marks$github_at <- NULL
        marks$report_of <- marks$export_of <- marks$record_file <- marks$save_notes <- marks$report_notes <- NULL
        marks$retired <- marks$report_failed <- marks$integration_written <- marks$save_without_da <- NULL
        marks$report_incomplete <- marks$copy_failed <- marks$report_mtime <- NULL
        marks$generation <- shiny::isolate(marks$generation) + 1L
        workflowData$summary_moved <- NULL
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
        # read again after a report press has ended, which may have added the template to the project
        marks$report_presses
        # nothing once a report is made: the page then names the report itself
        if (!is.null(values$report_path)) return("")
        omicSummaryTemplateWords(workflowSummaryTemplateStatus(config, projectDirs, omicType))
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
        workflowData$summary_moved <- NULL # the note on moved files belongs to the copy that moved them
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
        # as a press of Copy does: the note on moved files belongs to the copy that moved them
        if (!identical(action, "report")) workflowData$summary_moved <- NULL
        press(input, output, session, values, projectDirs, omicType, workflowData, config)
    })

    shiny::observeEvent(input$generate_report, {
        if (workflowPressRefused(session)) return(invisible(NULL))
        # KIT-212 (K212-I02): a DA run since the last Copy makes the copied files another analysis's; Copy is asked for again.
        if (isTRUE(values$files_copied) && !omicSummaryCopyCurrent(workflowData, copied)) values$files_copied <- FALSE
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
        closed <- function(text) if (!is.null(text)) gsub("[[:space:]]*The dialog lists [^.]*[.]", "", text)
        copied$status <- closed(copied$status)
        copied$error <- closed(copied$error)
        omicSummaryShowCopyStatus(output, values, paste(c(copied$status, paste0("Nothing was moved. Press '",
            omicSummaryPressName(pending$action), "' again.")), collapse = "\n"))
        # the bar no longer speaks of a window that is gone
        omicSummaryRecord(values, pending$action, workflowData, refused = paste(
            if (identical(pending$action, "report")) "The report was not made:" else "The results were not copied:",
            "older files are still in the results folder and nothing was moved. Press",
            paste0("'", omicSummaryPressName(pending$action), "' again to see them.")))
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
        pushed <- omicSummaryGithub(output, input$experiment_label, input$description, input$github_org,
            input$github_email, input$github_username, input$project_id, projectDirs, omicType,
            saved = omicSummaryArgsSaved(values, workflowData, projectDirs[[omicType]]))
        omicSummaryRecord(values, "github", workflowData, refused = if (is.null(pushed))
            "The push to GitHub did not finish. The message and the log say why.")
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
        omicSummaryRecord(values, "export", workflowData, refused = if (is.null(saved)) text)
    })

    output$session_summary <- shiny::renderText({
        "Ready to save workflow parameters and generate report"
    })
    output$experiment_label_missing <- shiny::renderUI(NULL)
    output$report_ready <- shiny::reactive({ FALSE })
    shiny::outputOptions(output, "report_ready", suspendWhenHidden = FALSE)

    registerOmicSummaryPage(input, output, session, values, projectDirs, omicType, workflowData, config)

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
omicSummaryArgsHeading <- function(saved) if (saved) "Settings saved for:" else "Experiment:"
omicSummaryArgsWord <- function(saved) if (saved) "Settings saved" else
    "Settings not saved (press 'Save Workflow Arguments')"

#' The save: the core's `saveWorkflowSummaryParameters`, then the session summary.
#' @noRd
omicSummarySave <- function(output, values, label, description, projectDirs, omicType, workflowData, config) {
    # An earlier Save's success does not stand while this one runs (DRAFT wording for the owner).
    output$session_summary <- shiny::renderText("This Save is running. Its result replaces this line when it ends.")
    # Nor its "Saved for integration" mark: only this Save's own result sets it again.
    marks <- attr(values, "marks")
    if (!is.null(marks)) marks$integration_written <- NULL
    saveWorkflowSummaryParameters(config, workflowData, projectDirs, omicType, label, description,
        notify = omicSummaryKeeping(values, "save"),
        done = function(saved) {
            values$workflow_args_saved <- TRUE
            omicSummarySaved(values, workflowData, saved, projectDirs[[omicType]], omicType)
            kept <- attr(values, "copied")
            if (!is.null(kept$error)) {
                kept$error <- kept$status <- NULL
                output$copy_status <- shiny::renderText("")
            }
            output$session_summary <- shiny::renderText({
                paste(
                    "Study parameters created for:", label,
                    "\nDescription:", description,
                    "\nTime:", omicSummaryTime(Sys.time()),
                    "\nFile:", saved$studyParamsFile,
                    "\nSource: the settings of your final analysis",
                    "\nIntegration file:", paste(c(saved$integrationFile, saved$integrationNote), collapse = "\n"),
                    "\nStatus: Parameters saved"
                )
            })
        },
        failed = function(error) {
            values$workflow_args_saved <- FALSE
            # This Save's own result replaces what an earlier Save left on the page (DRAFT wording for the owner).
            text <- paste(c("This Save did not finish.", paste("Time:", omicSummaryTime(Sys.time())),
                workflowSummaryFailureSentence(error), error$integration_note), collapse = "\n")
            output$session_summary <- shiny::renderText(text)
            omicSummaryRecord(values, "save", workflowData, refused = paste("This Save did not finish:",
                cli::ansi_strip(conditionMessage(error))))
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
    analysis <- if (identical(omicType, "transcriptomics")) "differential expression analysis" else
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
    omicSummaryRecord(values, "copy", workflowData, refused = if (!is.null(result$error))
        paste("The results were not copied:", result$error))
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
        workflowData$summary_moved <- list(omic = omicType, text = c(text, behind)) # the page keeps saying it
    }
    TRUE
}

#' The copy: the core's `copyWorkflowSummaryResults` under the progress display, then the copy status and the session
#' summary.
#' @noRd
omicSummaryCopy <- function(output, values, label, description, projectDirs, omicType, workflowData, config) {
    copied <- shiny::withProgress(message = "Collecting the results...",
        copyWorkflowSummaryResults(config, workflowData, projectDirs, omicType, label, description,
            argsSaved = values$workflow_args_saved, notify = omicSummaryNotify))
    earlier <- values$report_path
    retired <- omicSummaryRetireReport(output, values)
    marks <- attr(values, "marks")
    if (!is.null(marks) && !is.null(retired)) marks$retired <- if (is.null(copied$error)) "moved" else "kept"
    # a copy that works after one that did not takes that report away too
    if (!is.null(marks) && is.null(copied$error) && identical(shiny::isolate(marks$retired), "kept")) marks$retired <- "moved"
    if (!is.null(marks) && is.null(copied$error)) marks$report_incomplete <- NULL # the file went to the backup folder
    if (!is.null(copied$error)) {
        if (!is.null(retired) && file.exists(earlier)) retired <- paste(retired, "The earlier report is still in the results folder.")
        # An earlier copy of this session does not stand for this one: the report is asked for after a copy that works.
        values$files_copied <- FALSE
        omicSummaryShowCopyStatus(output, values, paste(c(paste("Error:", copied$error), retired), collapse = "\n"))
        return(invisible(copied))
    }
    values$files_copied <- TRUE
    noteOmicMade(workflowData, "copy")
    values$files_copied_status <- omicSummaryCopyStatusWord(copied)
    # What the copy lacks because it was never made, which is not a failed file.
    # a repeated copy says "Copied again" with the count, so the first line is not said a second time
    said <- omicSummaryCopyStatusText(copied, if (is.null(copied$earlier)) projectDirs[[omicType]]$results_summary_dir)
    if (!is.null(copied$earlier) && !length(copied$failed) && !length(copied$optional)) said <- NULL
    status <- paste(c(said,
        omicSummaryCopiedAgainText(copied$earlier, projectDirs[[omicType]]$results_summary_dir),
        workflowSummaryNotMadeText(projectDirs[[omicType]], omicType),
        retired), collapse = "\n")
    omicSummaryShowCopyStatus(output, values, status)
    saved <- omicSummaryArgsSaved(values, workflowData, projectDirs[[omicType]])
    output$session_summary <- shiny::renderText({
        paste(
            omicSummaryArgsHeading(saved), label,
            "\nDescription:", description,
            "\nTime:", omicSummaryTime(Sys.time()),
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

#' The number of files the copy's `optional` records name: one record can name several (`files`, `missing_files`).
#' @noRd
omicSummaryNotCopiedCount <- function(optional) {
    sum(vapply(optional, function(failure) {
        files <- as.character(failure$files %||% failure$missing_files)
        # one figure left in two earlier runs' folders is one figure
        if (identical(failure$type, "earlier_run_figures")) files <- basename(files)
        max(1L, length(unique(files)))
    }, integer(1)))
}

#' KIT-339 (T05): the files that could not be copied, counted and named (DRAFT wording).
#' @param optional The copy's `optional` records (`display_name`).
#' @return A string.
#' @noRd
omicSummaryNotCopiedText <- function(optional) {
    # figures of an earlier run were not tried, so they are said apart from the files that could not be copied
    earlier <- vapply(optional, function(failure) identical(failure$type, "earlier_run_figures"), logical(1))
    if (any(earlier)) {
        return(paste(c(if (!all(earlier)) omicSummaryNotCopiedText(optional[!earlier]),
            omicSummaryEarlierFiguresText(optional[earlier])), collapse = " "))
    }
    # a record without a display name is named by its file or step (`source`, `path`, `type`)
    names <- vapply(optional, function(failure) {
        label <- failure$display_name %||% basename(as.character(failure$source %||% failure$path %||% "")[1L])
        if (!nzchar(label)) label <- as.character(failure$type %||% "a file")[1L]
        written <- as.character(failure$files %||% character())
        if (!length(written)) return(as.character(label)[1L])
        sprintf("%s (%s)", as.character(label)[1L], omicSummaryFilesByFolder(written))
    }, character(1))
    count <- omicSummaryNotCopiedCount(optional)
    text <- sprintf("%d %s could not be copied: %s.", count, if (count == 1L) "file" else "files",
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
        # why there is no record (an earlier version, a session file without it) is not known here, so none is named
        return(paste(c(text, "This project has no record of which table the filter figure belongs to, so none is copied.",
            if (length(folders)) paste0(if (length(folders) == 1L) paste0("The figure is in ", folders, ". Check that it belongs")
                else paste0("Figures of that name are in ", paste(folders, collapse = " and "), ". Check which belongs"),
                " to this analysis before using it.")), collapse = " "))
    }
    # a filter figure that cannot be found is drawn again only by the filter itself
    no_figure <- any(vapply(optional, function(failure) identical(failure$display_name, "Correlation Filtered Plots") &&
        isTRUE(startsWith(as.character(failure$error)[1L], "Source file not found")), logical(1)))
    if (no_figure) text <- paste(text, "To include it, apply or skip the correlation filter again on the Normalisation tab,",
        "then run the differential analysis again.")
    text
}

#' File names with the folder each is in: "a, b in F1; a in F2".
#' @noRd
omicSummaryFilesByFolder <- function(files) {
    paste(vapply(unique(dirname(files)), function(folder)
        paste(paste(basename(files[dirname(files) == folder]), collapse = ", "), "in", folder), character(1)),
        collapse = "; ")
}

#' The figures of earlier app runs that are left out, with their folders (DRAFT wording).
#' @param records The `earlier_run_figures` records.
#' @return A string.
#' @noRd
omicSummaryEarlierFiguresText <- function(records) {
    files <- unlist(lapply(records, function(record) record$files))
    count <- omicSummaryNotCopiedCount(records)
    words <- if (count == 1L) c("figure was", "It was", "it belongs", "it belongs", "it") else
        c("figures were", "They were", "they belong", "they belong", "them")
    sprintf(paste("%d %s not copied. %s made in an earlier run of the app, and the project does not record whether",
        "%s to this analysis: %s. Check that %s to this analysis before using %s."), count, words[1L], words[2L],
        words[3L], omicSummaryFilesByFolder(files), words[4L], words[5L])
}

#' KIT-339 (T05): the copy's part of the session summary's status line: OK, a warning with the count of files not
#' copied, or the failed workbook.
#' @param copied As `omicSummaryCopyStatusText`'s.
#' @return A string.
#' @noRd
omicSummaryCopyStatusWord <- function(copied) {
    if (length(copied$failed) > 0L) return("Files copied, but the combined results workbook failed")
    if (length(copied$optional) > 0L) return(sprintf("Files copied, but %d not copied",
        omicSummaryNotCopiedCount(copied$optional)))
    "Files copied"
}

#' KIT-339 (T05): an output that wraps its text instead of cutting it off at the card's edge.
#' @noRd
omicSummaryWrappedText <- function(output) {
    shiny::tagAppendAttributes(output, style = "white-space: pre-wrap; word-break: break-word; overflow-wrap: anywhere;")
}

#' The copy status line: a failed combined results workbook (A108-04) first, then optional missing artifacts, else
#' success.
#' @param copied `copyWorkflowSummaryResults`'s value, without an `error`.
#' @param folder The folder the results were collected in, to count its files.
#' @return A string.
#' @noRd
omicSummaryCopyStatusText <- function(copied, folder = NULL) {
    if (length(copied$failed) > 0L) {
        return(paste0("The copy is incomplete: the combined results workbook failed: ",
            workflowSummaryWorkbookFailureText(copied$failed),
            if (length(copied$optional) > 0L) paste0(". ", omicSummaryNotCopiedText(copied$optional))))
    }
    if (length(copied$optional) > 0L) {
        # KIT-339 (T05): the count and the names of the files that were not copied (DRAFT wording).
        paste("Warning:", omicSummaryNotCopiedText(copied$optional), "The other files were copied.")
    } else {
        count <- if (!is.null(folder)) length(list.files(folder, recursive = TRUE)) else 0L
        if (count > 0L) sprintf("Copied %d file%s to %s.", count, if (count == 1L) "" else "s", folder) else
            "The results were collected."
    }
}

#' What the exported session state file is for (A42): nothing in the application reads it back. The one file that reopens the
#' analysis is written by the normalisation tab's export button, named per omic. DRAFT WORDING FOR THE OWNER.
#' @return "" or a newline and the note.
#' @noRd
omicSummarySessionStateNote <- function(omicType = "proteomics") {
    button <- switch(omicType, proteomics = "Export Filtered Data Session", lipidomics = , metabolomics = ,
        transcriptomics = "Export Normalised Data", NULL)
    tab <- if (identical(omicType, "transcriptomics")) "Differential expression" else "Differential abundance"
    reopen <- if (is.null(button)) "" else
        sprintf(paste(" To continue from the normalised data later, press '%s' on the Normalisation tab; then open this",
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
    pressed <- attr(values, "marks")
    if (!is.null(pressed)) on.exit(pressed$report_presses <- (shiny::isolate(pressed$report_presses) %||% 0L) + 1L)
    keep <- omicSummaryKeeping(values, "report")
    said <- new.env(parent = emptyenv()) # the error the report gave, if any
    report <- renderWorkflowSummaryReport(config, workflowData, projectDirs, omicType, label,
        notify = function(message, type, duration) {
            if (identical(type, "error")) said$error <- message
            keep(message, type, duration)
        }, progress = omicSummaryProgress, within = function(message, code) shiny::withProgress(message = message, code),
        description = description)
    if (is.null(report$path)) {
        # an incomplete report is this session's, not an earlier one's; where it took the earlier file's place, that
        # one is no longer offered
        if (isTRUE(startsWith(as.character(said$error)[1L], "The report is not complete"))) {
            workflowData$report_incomplete <- TRUE
            marks <- attr(values, "marks")
            if (!is.null(marks)) marks$report_incomplete <- TRUE
            if (!is.null(values$report_path) && grepl(basename(values$report_path), said$error, fixed = TRUE)) {
                values$report_path <- NULL
                output$report_ready <- shiny::reactive({ FALSE })
                shiny::outputOptions(output, "report_ready", suspendWhenHidden = FALSE)
            }
        }
        # a reason that already says the report was not made is not told that twice
        omicSummaryRecord(values, "report", workflowData, refused = paste(c(
            if (!isTRUE(grepl("^The report (was not made|is not complete)", as.character(said$error)[1L])))
                "The report was not made.",
            said$error), collapse = " "))
        if (!is.null(earlier)) omicSummaryReportNotMade(output, values, label, description, projectDirs[[omicType]],
            workflowData, earlier, made)
        return(invisible(report))
    }
    values$report_generated <- TRUE
    noteOmicMade(workflowData, "report")
    values$report_path <- report$path
    if (!is.null(pressed)) pressed$report_mtime <- file.mtime(report$path)
    omicSummaryRecord(values, "report", workflowData)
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
            "\nTime:", omicSummaryTime(Sys.time()),
            paste0("\nStatus: ", omicSummaryArgsWord(saved), ", ", values$files_copied_status %||% "Files copied",
                ", Report generated"),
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
    status <- paste0("\nStatus: ", omicSummaryArgsWord(saved), ", ", values$files_copied_status %||% "Files copied",
        ", New report not made")
    text <- paste(omicSummaryArgsHeading(saved), label, "\nDescription:", description, "\nTime:", omicSummaryTime(Sys.time()),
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
                "\nTime:", omicSummaryTime(Sys.time()),
                paste0("\nStatus: ", omicSummaryArgsWord(saved),
                    ", Files copied, Report generated, GitHub pushed")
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
    refused <- shiny::reactiveVal(NULL) # why the last press wrote nothing, kept on the page
    onOmicAnalysisRestart(workflowData, function() {
        shown(NULL)
        refused(NULL)
    }, "session_summary") # G1-07, G3-01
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
            done = function(result) {
                refused(NULL)
                shown(result)
            }, binding = omicGuiConfig(omicType)$binding$binding, failed = function(error) {
                # an export with nothing to correct is told in plain words, without the condition's code
                unneeded <- if (inherits(error, "trx_ruviii_no_ruv")) omicSummaryNoRuvText(workflowData)
                message <- paste(step$error$prefix, if (is.null(unneeded)) trxConditionText(error) else
                    cli::ansi_strip(conditionMessage(error)))
                logger::log_error(logger::skip_formatter(message))
                refused(unneeded %||% paste("No export was written.", message))
                shiny::showNotification(message, type = step$error$type, duration = step$error$duration)
            })
    })
    output[[step$status$output]] <- shiny::renderText(if (is.null(shown())) refused() %||% step$status$idle else
        omicSummaryExportWords(shown()$text))
    shiny::observe(shinyjs::toggle(paste0(step$figure$output, "_box"), condition = !is.null(shown())))
    output[[step$figure$output]] <- shiny::renderImage({
        shown()
        path <- file.path(experimentPaths[[step$figure$dir]] %||% "", step$figure$file)
        if (!is.null(shown()) && file.exists(path)) list(src = path, contentType = step$figure$image[["content_type"]],
            width = step$figure$image[["width"]], height = step$figure$image[["height"]], alt = step$figure$alt) else
            list(src = "", alt = step$figure$alt_idle)
    }, deleteFile = FALSE)
    invisible(shown)
}

# ------------------------------------------------------------------------------------------------
# The page's layout on the shared page parts (utils_page_frame.R): the action bar, the numbered parts and what each
# says. ALL WORDING IS A PROPOSAL FOR THE OWNER.
# ------------------------------------------------------------------------------------------------

#' The bar with the three numbered buttons and, once a report is made, its download. Each button has its own slot,
#' which is filled when it is the next thing to do (`registerOmicSummaryPage()`), so at most one button is filled.
#' @noRd
omicSummaryBarUi <- function(ns, tp) {
    omicActionBarUi(ns, slots = TRUE, others = list(
        testid(shiny::actionButton(ns("save_workflow_args"), "Save Workflow Arguments",
            class = "btn-default", icon = shiny::icon("save")), paste0(tp, "-summary-save-args")),
        testid(shiny::actionButton(ns("copy_to_publication"), "Copy to Publication Directory",
            class = "btn-default", icon = shiny::icon("copy")), paste0(tp, "-summary-copy-publication")),
        testid(shiny::actionButton(ns("generate_report"), "Generate Report",
            class = "btn-default", icon = shiny::icon("file-word")), paste0(tp, "-summary-generate-report")),
        shiny::tagAppendAttributes(shiny::conditionalPanel(
            condition = paste0("output['", ns("report_ready"), "']"),
            testid(shiny::downloadButton(ns("download_report"), "Download Report", class = "btn-default"),
                paste0(tp, "-summary-download-report"))), `data-button` = ns("download_report"))))
}

#' One part of the page: its heading, what it writes and when it was done (`part_<key>`), then its own controls.
#' @noRd
omicSummaryPartUi <- function(ns, key, title, ...) {
    shiny::wellPanel(shiny::h4(title), shiny::uiOutput(ns(paste0("part_", key))), ...)
}

#' An optional part, closed until the user opens it.
#' @noRd
omicSummaryOptionalUi <- function(title, ...) {
    shiny::wellPanel(shiny::tags$details(shiny::tags$summary(style = "display: list-item;", shiny::strong(title)), ...))
}

#' The sentence beside a button outside the bar that says why it is off.
#' @noRd
omicSummaryWhyLine <- function(id) {
    shiny::tags$p(class = "help-block", omicActionWhyUi(id))
}

#' The bracket words of an older status line, said in words.
#' @noRd
omicSummaryPlainWords <- function(text) {
    if (is.null(text)) return(NULL)
    text <- gsub("[[:space:]]*\\[OK\\]", "", text)
    text <- sub("^[[:space:]]*", "", text)
    text <- gsub("\\[WARNING\\]", "Warning:", text)
    gsub("\\[(ERROR|FAIL)\\]", "Error:", text)
}

#' The template's status without a warning before the report: the template is added when the report is made.
#' @noRd
omicSummaryTemplateWords <- function(text) {
    if (grepl("not in your project yet", text, fixed = TRUE)) {
        return("The report template is added to your project when you make the report.")
    }
    if (grepl("will be downloaded", text, fixed = TRUE)) {
        return("The report template is downloaded when you make the report.")
    }
    gsub("[missing]", "(missing)", omicSummaryPlainWords(text), fixed = TRUE)
}

#' The export step's result: the RUVIII figures in one sentence, other texts in plain words.
#' @noRd
omicSummaryExportWords <- function(text) {
    found <- regmatches(text, regexec("M = ([^\n]*)\nk = ([0-9]+), ([0-9]+) inferred negative controls", text))[[1L]]
    if (!length(found)) return(omicSummaryPlainWords(text))
    sprintf(paste("Export written: %s unwanted-variation factor%s removed, estimated from %s control genes. Replicates used:",
        "%s. Your differential expression results are unchanged."), found[[3L]],
        if (found[[3L]] == "1") "" else "s", found[[4L]],
        switch(found[[2L]], group = "groups of the design", technical_replicate = "technical replicates", found[[2L]]))
}

#' Records that a part was done, or why it was not. A part done takes the earlier refusal away.
#' @param part `save`, `copy`, `report`, `export` or `github`.
#' @param refused The sentence, or NULL when it was done.
#' @noRd
omicSummaryRecord <- function(values, part, workflowData, refused = NULL) {
    marks <- attr(values, "marks")
    if (is.null(marks)) return(invisible(NULL))
    if (is.null(refused)) {
        marks$refused <- NULL
        marks[[paste0(part, "_at")]] <- Sys.time()
        marks[[paste0(part, "_of")]] <- shiny::isolate(marks$generation)
        if (part == "report") marks$retired <- marks$report_failed <- marks$report_incomplete <- NULL
        if (part == "copy") marks$copy_failed <- NULL
        if (part == "export") noteOmicMade(workflowData, "snapshot")
    } else {
        marks$refused <- list(part = part, text = cli::ansi_strip(as.character(refused)[[1L]]))
        if (part == "report") marks$report_failed <- TRUE
        if (part == "copy") marks$copy_failed <- TRUE
    }
    invisible(NULL)
}

#' A notify callback that also keeps a part's warnings on the page, since a notification vanishes.
#' @noRd
omicSummaryKeeping <- function(values, part) {
    marks <- attr(values, "marks")
    name <- paste0(part, "_notes")
    if (!is.null(marks)) marks[[name]] <- NULL
    function(message, type, duration) {
        if (!is.null(marks) && identical(type, "warning")) {
            marks[[name]] <- unique(c(shiny::isolate(marks[[name]]), cli::ansi_strip(as.character(message))))
        }
        omicSummaryNotify(message, type, duration)
    }
}

#' What a Save that worked leaves on the page: the record's file and whether the integration input was written.
#' @param saved `saveWorkflowSummaryParameters`' `done` value.
#' @noRd
omicSummarySaved <- function(values, workflowData, saved, paths, omicType) {
    omicSummaryRecord(values, "save", workflowData)
    marks <- attr(values, "marks")
    if (is.null(marks)) return(invisible(NULL))
    record <- file.path(paths$source_dir %||% "", "analysis_record.json")
    marks$record_file <- if (file.exists(record)) record else saved$studyParamsFile
    integration <- paths$integration_dir %||% if (!is.null(paths$base_dir)) file.path(paths$base_dir, "integration")
    # this Save's own answer: a Save that wrote none leaves earlier files, and their manifest, in place
    marks$integration_written <- isTRUE(saved$integrationWritten) && !is.null(integration) &&
        file.exists(file.path(integration, omicType, INTEGRATION_INPUT_MANIFEST))
    marks$save_without_da <- !omicSummaryDaDone(shiny::isolate(omicSummaryFacts(workflowData)))
    invisible(NULL)
}

#' A time as the page writes it.
#' @noRd
omicSummaryTime <- function(at) trimws(format(at, "%e %b %Y, %H:%M"))

#' The three numbered parts, each "done", "outdated" (done before, not for the current analysis) or "open".
#' @noRd
omicSummaryParts <- function(saved, saved_before, copied, copied_before, reported, reported_before) {
    part <- function(current, before) if (isTRUE(current)) "done" else if (isTRUE(before)) "outdated" else "open"
    c(save = part(saved, saved_before), copy = part(copied, copied_before), report = part(reported, reported_before))
}

#' The next part to do: the first that is not done for the current analysis, else "done".
#' @noRd
omicSummaryStep <- function(parts) c(names(parts)[parts != "done"], "done")[[1L]]

#' The page's state for the next line. Without differential results the page is not ready, and the line follows the
#' step list, unless the user went on without them: a Save of this session, made without them, that still holds.
#' @noRd
omicSummaryPageState <- function(step, da_done, goes_on) {
    if (!da_done && !goes_on) return("not_ready")
    c(save = "ready", copy = "collect", report = "report", done = "done")[[step]]
}

#' What the step list knows (`omicSavedFacts()`); only the statuses where the rest cannot be read.
#' @noRd
omicSummaryFacts <- function(workflowData) {
    tryCatch(omicSavedFacts(workflowData), error = function(error) list(tab_status = workflowData$tab_status))
}

#' Whether the differential analysis is done, as the step list judges it.
#' @noRd
omicSummaryDaDone <- function(facts) {
    any(vapply(c("differential_expression", "differential_analysis"),
        function(key) identical(facts$tab_status[[key]], "complete"), logical(1)))
}

#' Whether the copied files are still of the present analysis: by what the analysis record holds, so that a run again
#' with the same result changes nothing; by the run's identifier where the record cannot tell.
#' @noRd
omicSummaryCopyCurrent <- function(workflowData, copied) {
    made <- shiny::isolate(workflowData$made_from[["copy"]])
    present <- if (length(made)) omicResultIdentity(workflowData)
    if (!is.null(present)) return(identical(made$record, present$record))
    identical(copied$da, omicSummaryDaReference(workflowData))
}

#' Whether the last Save wrote no integration file although the RUVIII export it needs now exists (RNA with
#' correction).
#' @noRd
omicSummaryIntegrationOwed <- function(workflowData, omicType, written) {
    if (!identical(omicType, "transcriptomics") || !isFALSE(written) || is.null(workflowData$state_manager)) return(FALSE)
    requires <- tryCatch(trxSummaryIntegrationRequires(workflowData), error = function(error) NULL)
    !is.null(requires) && !omicSummaryRuviiiNeeded(workflowData, omicType)
}

#' The buttons of the numbered parts, by step.
#' @noRd
omicSummaryStepButtons <- function() {
    c(save = "Save Workflow Arguments", copy = "Copy to Publication Directory", report = "Generate Report",
        done = "Download Report")
}

#' Whether the RNA integration file still needs the RUVIII export of this analysis.
#' @noRd
omicSummaryRuviiiNeeded <- function(workflowData, omicType) {
    if (!identical(omicType, "transcriptomics")) return(FALSE)
    manager <- workflowData$state_manager
    if (is.null(manager)) return(FALSE)
    isTRUE(tryCatch({
        requires <- trxSummaryIntegrationRequires(workflowData)
        export <- if (!is.null(requires) && usesWorkflowReferenceStates(manager)) manager$.context$snapshot$exports[[requires]]
        !is.null(requires) && (is.null(export) || !workflowRecordExportIsCurrent(manager$.context$snapshot, export))
    }, error = function(error) FALSE))
}

#' Why the RNA page offers no RUVIII export: the analysis applied no correction for unwanted variation. The condition is
#' the refusal's own (`trxRuvNotApplied()`, which `trxAssertRuviiiExportApplied()` asks), so the two cannot disagree.
#' @return The sentence, or NULL when the export is offered.
#' @noRd
omicSummaryNoRuvText <- function(workflowData) {
    manager <- workflowData$state_manager
    if (!inherits(manager, "DIAStateAdapter")) return(NULL)
    state <- withWorkflowStateScope(manager, function() trxRuvNotApplied(manager))
    if (is.null(state)) return(NULL)
    reason <- state$ruvs$outcomes$ruv_not_applied_reason
    if (!checkmate::test_string(reason, min.chars = 1L)) reason <- "no reason was recorded"
    sprintf(paste("No RUVIII export is made here: this analysis applied no correction for unwanted variation (k = 0; %s),",
        "so RUVIII would return the TMM logCPM unchanged. Nothing is lost: the integration uses the TMM logCPM and does",
        "not need this file, and neither does the report."), reason)
}

#' Why a press would be turned away because a step is running, or NULL.
#' @noRd
omicSummaryBusyReason <- function(session) {
    running <- workflowSessionRunningStep(session)
    if (is.null(running) || workflowManagedQuietStale(running$operation %||% "")) return(NULL)
    "Another step is still running. You can press it when that step has finished."
}

#' What a part writes and where.
#' @noRd
omicSummaryWrites <- function(part, paths, omicType) {
    where <- function(folder) folder %||% "the project folder"
    integration <- paths$integration_dir %||% if (!is.null(paths$base_dir)) file.path(paths$base_dir, "integration")
    switch(part,
        save = sprintf(paste("Writes the study parameters and the analysis record (methods and every setting) to %s,",
            "and the file for combining omics to %s. Press again after any change to the analysis."),
            where(paths$source_dir), where(if (!is.null(integration)) file.path(integration, omicType))),
        copy = sprintf(paste("Collects the final tables, figures and results workbooks in one folder, for your paper or",
            "collaborators: %s. Files already there are moved to a backup folder first."),
            where(paths$results_summary_dir)),
        report = paste(c(sprintf("Builds a Word (.docx) draft report with methods, figures and results in %s.",
            where(paths$results_summary_dir)), if (!identical(omicType, "transcriptomics"))
            "Places marked [to be completed by the analyst] are for you to fill in."), collapse = " "),
        export = sprintf("Writes session_state_<date>.RDS to %s, for your own records or for support.",
            where(paths$source_dir)))
}

#' The words of one part: the state tag, when it was done, whether it is out of date, and what was refused or warned.
#' @param state `done`, `outdated` or `open`.
#' @param at The time, or NULL when it was done in an earlier session.
#' @param note Further sentences, or NULL.
#' @noRd
omicSummaryPartNodes <- function(state, at, writes, note = NULL, refused = NULL, warnings = NULL,
                                 cause = "the analysis changed") {
    when <- if (!is.null(at)) omicSummaryTime(at)
    made <- if (is.null(when)) "Done in an earlier session" else paste("Done", when)
    words <- switch(state,
        done = c("done", "Done", if (is.null(when)) "Done in an earlier session." else paste0("Done ", when, ".")),
        outdated = c("attention", "Out of date", paste0(made, ", before ", cause, ". Do it again.")),
        moved = c("attention", "Make it again", paste0(made,
            ". Only the earlier report was moved to the backup folder of the earlier results.")),
        kept = c("attention", "Make it again", paste0(made,
            ". The copy after it did not finish; that report is still in the results folder.")),
        failed = c("attention", "Not done", paste0("The last try made no report. The one ", tolower(substring(made, 1L, 1L)),
            substring(made, 2L), " is the earlier report.")),
        # the report's own message, while it stands below, says it already
        incomplete = c("attention", "Incomplete", if (!is.null(refused)) NA else paste("The report just made is",
            "incomplete: its methods, results and discussion could not be written, and the file says why.")),
        stopped = c("attention", "Not done", paste0("The last copy did not finish. The one ",
            tolower(substring(made, 1L, 1L)), substring(made, 2L), " is the earlier copy.")),
        closed = c("not_ready", "Not done in this session",
            "Saved in an earlier session; that analysis is not open now."),
        open = c("not_ready", "Not done", NA),
        earlier = c("not_ready", "Not done in this session", NA))
    shiny::tagList(
        shiny::tags$p(shiny::tags$span(class = paste("omic-tag", paste0("omic-tag-", words[[1L]])), words[[2L]]),
            if (!is.na(words[[3L]])) paste0(" ", words[[3L]])),
        lapply(note, shiny::tags$p),
        if (!is.null(refused)) shiny::tags$div(class = "omic-card omic-card-refused", shiny::tags$p(refused)),
        if (!is.null(warnings)) shiny::tags$div(class = "omic-card omic-card-attention", lapply(warnings, shiny::tags$p)),
        shiny::tags$p(class = "help-block", writes))
}

#' The page's bar, button owners, parts and filled button, and what the shell's next line reads
#' (`setOmicPageState()`, key `session_summary`).
#' @noRd
registerOmicSummaryPage <- function(input, output, session, values, projectDirs, omicType, workflowData, config,
                                    toggle = shinyjs::toggleState) {
    marks <- attr(values, "marks")
    copied <- attr(values, "copied")
    exports <- attr(values, "exports")
    paths <- projectDirs[[omicType]]
    steps <- omicSummaryStepButtons()

    parts <- shiny::reactive({
        workflowData$state_update_trigger
        status <- workflowData$tab_status
        marks$copy_at
        marks$refused
        lapply(exports, function(shown) shown())
        facts <- omicSummaryFacts(workflowData)
        da_done <- omicSummaryDaDone(facts)
        saved <- isTRUE(tryCatch(omicSummaryArgsSaved(values, workflowData, paths), error = function(error) FALSE))
        record <- if (!is.null(paths$source_dir)) file.path(paths$source_dir, "analysis_record.json")
        earlier_record <- !saved && !is.null(record) && file.exists(record)
        # the project is open again and nothing of the saved analysis is loaded
        closed <- is.null(marks$save_at) && !da_done && !isTRUE(facts$normalised) &&
            !identical(status[["setup_import"]], "complete") && !is.null(record) && file.exists(record)
        current <- isTRUE(values$files_copied) && omicSummaryCopyCurrent(workflowData, copied)
        made <- current && isTRUE(values$report_generated) && !is.null(values$report_path)
        out <- omicOutdated(workflowData, paths) # the one rule for "Out of date"
        states <- omicSummaryParts(saved && !"save" %in% out,
            !is.null(marks$save_at) || earlier_record || "save" %in% out, current && !"copy" %in% out,
            !is.null(marks$copy_at), made && !"report" %in% out && !isTRUE(marks$report_failed),
            !is.null(marks$report_at))
        owed <- states[["save"]] == "done" &&
            omicSummaryIntegrationOwed(workflowData, omicType, marks$integration_written)
        if (owed) states[["save"]] <- "open"
        since_copy <- isTRUE(values$files_copied) && !current
        comparisons <- isTRUE(facts$comparisons_changed)
        changed <- if (comparisons && !since_copy) "comparisons" else "analysis"
        # the report's own results: a new enrichment is a change too, so then more than the file is at stake
        reported <- shiny::isolate(workflowData$made_from[["report"]])
        present <- if (!is.null(reported$record)) omicResultIdentity(workflowData)
        same_analysis <- is.null(reported$record) || identical(reported$record, present$record) &&
            identical(reported$enrichment, present$enrichment)
        cause <- list(copy = if (isTRUE(marks$copy_failed) && !"copy" %in% out) "stopped" else changed,
            # why the report does not stand: what happened to the file, unless the analysis itself changed
            report = if (!is.null(marks$retired) && (same_analysis || !"report" %in% out)) marks$retired else
                if (isTRUE(marks$report_failed) && !"report" %in% out) "failed" else changed)
        list(states = states, record = record, out = out, cause = cause, da_done = da_done, owed = owed, closed = closed,
            goes_on = !da_done && states[["save"]] == "done" && isTRUE(marks$save_without_da) &&
                identical(marks$save_of, marks$generation),
            table = isTRUE(facts$normalised) || identical(status[["normalization"]], "complete"),
            comparisons = comparisons, since_copy = since_copy,
            incomplete = isTRUE(marks$report_incomplete),
            # a report in the folder that was not made in this session
            earlier = is.null(marks$report_of) && isTRUE(omicEarlierReport(workflowData, status, paths)))
    })
    page <- shiny::reactive({
        value <- parts()
        step <- omicSummaryStep(value$states)
        ruviii <- omicSummaryRuviiiNeeded(workflowData, omicType)
        state <- if (value$closed) "not_ready" else omicSummaryPageState(step, value$da_done, value$goes_on)
        list(step = step, state = if (is.null(omicSummaryBusyReason(session))) state else "running", shown = state,
            ruviii = ruviii, without_da = value$goes_on,
            variant = if (value$closed) "closed" else if (value$owed && step == "save") "integration" else
                if (value$incomplete && step == "report") "incomplete")
    })
    # The step list's Done follows the same parts as the cards and the next line: not while one of them is owed or the
    # report is not in the folder. What the shared rule calls out of date stays for it to say.
    shiny::observe({
        value <- parts()
        status <- workflowData$tab_status
        if (!"session_summary" %in% names(status)) return()
        done <- omicSummaryStep(value$states) == "done"
        word <- if (done) "complete" else if (identical(status[["session_summary"]], "complete") &&
            !is.null(marks$report_at) && !any(c("copy", "report") %in% value$out)) "pending"
        if (is.null(word) || identical(status[["session_summary"]], word)) return()
        status[["session_summary"]] <- word
        workflowData$tab_status <- status
    })
    shiny::observe({
        value <- page()
        setOmicPageState(workflowData, "session_summary", c(list(state = value$state,
            button = unname(steps[[value$step]]), without_da = value$without_da, variant = value$variant,
            folder = paths$results_summary_dir %||% "the project folder"),
            if (identical(omicType, "transcriptomics")) list(ruviii_needed = value$ruviii)))
    })

    # One filled button: the next line's when it holds the button (not ready), else the next thing to do.
    shiny::observe({
        value <- page()
        first <- value$ruviii && !value$shown %in% c("not_ready", "done")
        target <- if (value$shown == "not_ready") "" else if (first) "ruviii" else value$step
        slots <- c(save = "save_workflow_args-slot", copy = "copy_to_publication-slot",
            report = "generate_report-slot", done = "download_report-slot")
        shiny::withReactiveDomain(session, {
            for (name in names(slots)) {
                shinyjs::toggleClass(id = slots[[name]], class = "omic-main", condition = target == name)
            }
            for (step in config$export_steps) {
                shinyjs::toggleClass(id = step$button$input, class = "btn-primary", condition = target == "ruviii")
            }
        })
    })

    # RNA without RUV: the export would refuse, so its panel gives way to the reason, for as long as it is true
    no_ruv <- shiny::reactive({
        workflowData$state_update_trigger
        workflowData$tab_status
        if (!length(config$export_steps)) return(NULL)
        tryCatch(omicSummaryNoRuvText(workflowData), error = function(error) NULL)
    })
    output$export_not_needed_why <- shiny::renderText(no_ruv() %||% "")
    shiny::observe({
        unneeded <- !is.null(no_ruv())
        shiny::withReactiveDomain(session, {
            shinyjs::toggle("export_steps_box", condition = !unneeded)
            shinyjs::toggle("export_not_needed", condition = unneeded)
        })
    })

    output$comparisons_note <- shiny::renderText(if (parts()$comparisons) paste("The comparisons were changed after",
        "this run: these results are for the earlier list. The copy and the report describe that run.") else "")
    # a refusal does not outlast a step that runs or is undone after it
    steps_status <- shiny::reactive({
        status <- workflowData$tab_status
        status[setdiff(names(status), "session_summary")]
    })
    seen <- new.env(parent = emptyenv())
    shiny::observe({
        now <- steps_status()
        if (!is.null(seen$status) && !identical(seen$status, now)) marks$refused <- NULL
        seen$status <- now
    })

    busy <- function() omicSummaryBusyReason(session)
    label <- function() if (!shiny::isTruthy(input$experiment_label)) "Enter an experiment label in part 1 first."
    off <- new.env(parent = emptyenv())
    off$save <- registerOmicAction(session, "save_workflow_args", function() busy() %||% label(), steps[["save"]], output, toggle)
    off$copy <- registerOmicAction(session, "copy_to_publication", function() busy() %||% label(), steps[["copy"]], output,
        toggle)
    off$report <- registerOmicAction(session, "generate_report", function() {
        value <- parts()
        # After a copy that stopped, the press stays on: it gives the reason and reopens the older-files question.
        busy() %||% label() %||% if (value$since_copy) {
            paste("The analysis has changed since the copy.",
                if (value$states[["save"]] == "done") "Do part 2 again." else "Do part 1, then part 2 again.")
        } else if (!isTRUE(values$files_copied) && is.null(copied$error)) {
            "Do part 2 first: press 'Copy to Publication Directory'."
        }
    }, steps[["report"]], output, toggle)
    registerOmicAction(session, "export_session_state", function() busy() %||% label(),
        "Export Session State (.RDS)", output, toggle)
    # An empty label turns three buttons of the bar off for one reason, which the bar says once.
    shiny::observe({
        repeated <- !shiny::isTruthy(input$experiment_label) && is.null(busy())
        shiny::withReactiveDomain(session, for (id in c("copy_to_publication_why", "generate_report_why")) {
            shinyjs::toggle(id, condition = !repeated)
        })
    })
    if (!nzchar(Sys.getenv("MSR_BUNDLE"))) {
        registerOmicAction(session, "push_to_github", function() {
            busy() %||% if (!isTRUE(values$report_generated)) {
                "Make the report first (part 3)."
            } else if (!all(vapply(c("github_org", "github_email", "github_username", "project_id"),
                function(field) shiny::isTruthy(input[[field]]), logical(1)))) {
                "Fill in the four GitHub boxes."
            }
        }, "Push to GitHub", output, toggle)
    }
    for (step in config$export_steps) {
        registerOmicAction(session, step$button$input, busy, step$button$label, output, toggle)
    }

    output$bar_status <- shiny::renderUI({
        value <- page()
        refused <- marks$refused
        if (identical(value$state, "running")) {
            return(omicBarStatusUi("running", "Other buttons are paused until it has finished."))
        }
        now <- parts()
        if (!is.null(refused)) {
            # only while the file is there as it was made
            earlier <- if (refused$part == "report" && !is.null(values$report_path) &&
                identical(file.mtime(values$report_path), marks$report_mtime)) "Download Report gives the earlier report."
            return(omicBarStatusUi("refused", paste(c(refused$text, earlier), collapse = " ")))
        }
        if (value$shown == "done") {
            at <- marks$report_at
            return(omicBarStatusUi("done", if (!is.null(at)) paste0("Report made ", omicSummaryTime(at), ".")))
        }
        if (value$shown == "not_ready") {
            return(omicBarStatusUi("not_ready", if (now$closed) {
                "Saved in an earlier session; that analysis is not open now."
            } else if (!now$table) {
                "There is no final table to report yet."
            } else {
                "There are no differential results yet. You can go on without them."
            }))
        }
        if (now$owed && value$step == "save") {
            return(omicBarStatusUi("attention", "The integration file is not written yet. Save again.", "Save again"))
        }
        if (value$ruviii) {
            return(omicBarStatusUi("ready", "The integration file needs the RUVIII export before the settings are saved."))
        }
        # the sentence is about the step the next line names, and gives its own cause
        if (now$states[[value$step]] == "outdated") {
            why <- if (value$step == "save") {
                "The analysis changed after it was saved. Save it again."
            } else if (value$step == "copy") {
                switch(now$cause$copy, stopped = "The last copy did not finish. Collect the results again.",
                    comparisons = "The comparisons were changed after the copy. Collect the results again.",
                    paste(if (now$since_copy) "The analysis was run again after the copy." else
                        "The analysis changed after the copy.", "Collect the results again."))
            } else {
                switch(now$cause$report,
                    moved = "Only the earlier report was moved to the backup folder. Generate it again.",
                    kept = paste("The copy after the report did not finish.",
                        "Generate the report again after a copy that works."),
                    failed = "The last try made no report. Generate it again.",
                    comparisons = "The comparisons were changed after the report was made. Generate it again.",
                    "The analysis changed after the report was made. Generate it again.")
            }
            return(omicBarStatusUi("attention", why, "Out of date"))
        }
        omicBarStatusUi("ready", switch(value$step, save = "Nothing is saved for the report yet.",
            copy = "The analysis is saved.", report = "The results are copied."),
            off = if (value$step %in% c("save", "copy", "report")) off[[value$step]]())
    })

    refusedOf <- function(part) if (identical(marks$refused$part, part)) marks$refused$text
    output$part_save <- shiny::renderUI({
        value <- parts()
        at <- marks$save_at
        if (is.null(at) && value$states[["save"]] != "open" && !is.null(value$record) && file.exists(value$record)) {
            at <- file.mtime(value$record)
        }
        state <- if (value$closed) "closed" else value$states[["save"]]
        done <- state == "done" && !is.null(marks$record_file)
        omicSummaryPartNodes(state, at, omicSummaryWrites("save", paths, omicType),
            note = c(if (value$owed) "The integration file is not written yet: press Save again.",
                if (done) c(paste0("Settings saved. Analysis record: ", marks$record_file, "."),
                    if (isTRUE(marks$integration_written)) paste("Saved for integration. To combine this omic with others,",
                        "save at least one more omic, then open Integration in the menu on the left."))),
            # once the export exists, the warning that asked for it is past
            refused = refusedOf("save"), warnings = if (!value$owed) marks$save_notes)
    })
    output$part_copy <- shiny::renderUI({
        now <- parts()
        state <- now$states[["copy"]]
        word <- values$files_copied_status
        if (state == "outdated" && now$cause$copy == "stopped") state <- "stopped"
        omicSummaryPartNodes(state, marks$copy_at, omicSummaryWrites("copy", paths, omicType),
            cause = if (now$cause$copy == "comparisons") "the comparisons changed" else "the analysis changed",
            note = c(if (state == "done" && !is.null(word) && word != "Files copied") paste0(word, ". See below."),
                if (identical(workflowData$summary_moved$omic, omicType)) workflowData$summary_moved$text),
            refused = refusedOf("copy"))
    })
    output$part_report <- shiny::renderUI({
        now <- parts()
        state <- if (now$incomplete) "incomplete" else if (now$earlier) "earlier" else now$states[["report"]]
        if (state == "outdated" && now$cause$report %in% c("moved", "kept", "failed")) state <- now$cause$report
        done <- state == "done" && !is.null(values$report_path)
        omicSummaryPartNodes(state, marks$report_at, omicSummaryWrites("report", paths, omicType),
            cause = if (now$cause$report == "comparisons") "the comparisons changed" else "the analysis changed",
            note = if (done) c(paste("Report created:", values$report_path),
                if (!workflowSummaryHasDaResults(paths, omicType)) "Report made without differential results.")
            else if (state == "earlier") paste("A report from an earlier session is in the folder. Generate it again if",
                "the analysis has changed since."),
            refused = refusedOf("report"), warnings = marks$report_notes)
    })
    output$part_export <- shiny::renderUI({
        out <- parts()$out
        at <- marks$export_at
        state <- if (is.null(at)) "open" else
            if (identical(marks$export_of, marks$generation) && !"snapshot" %in% out) "done" else "outdated"
        omicSummaryPartNodes(state, at, omicSummaryWrites("export", paths, omicType), refused = refusedOf("export"))
    })
    output$part_github <- shiny::renderUI({
        at <- marks$github_at
        shiny::tagList(if (!is.null(at)) shiny::tags$p(paste0("Pushed ", omicSummaryTime(at), ".")),
            if (!is.null(refusedOf("github"))) shiny::tags$p(refusedOf("github")))
    })
    # the download is never off; its reason line needs a value too, or the browser shows a busy circle in the bar
    output$download_report_why <- shiny::renderText("")
    # read where "Details" and the optional parts are closed too
    output$export_state_status <- shiny::renderText(NULL)
    for (name in c("session_summary", "export_state_status")) {
        tryCatch(shiny::outputOptions(output, name, suspendWhenHidden = FALSE), error = function(error) NULL)
    }
    invisible(NULL)
}
