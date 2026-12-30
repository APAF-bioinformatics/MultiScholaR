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

# KIT-140: the integration workflow's Model tab. The MOFA2 settings built from the model's parameter table
# (`integrationMofaParameterSpec`: every default is the table's, each marked with its status), the software check
# (`integrationMofaCapability`), the training on the confirmed sample table (KIT-139) through KIT-062's model step, and
# what the trained model is in a few lines: whether training settled, the factors kept, the variance explained per data
# set, the saved model's checksum. Under a managed application the training is a managed-worker action (the omics'
# runner, `installWorkflowOmicsActions`, installed by the shell); without one it runs in process
# (`runIntegrationModel`). Both run the one declaration and accept the model on the head the same way. Each model is
# kept in the project's integration store; a run with other settings is a new model, one with the same settings reuses
# the saved one. Anything richer about the model (plots, weights, factors against the design) is KIT-063's.

#' The Model tab's UI. The settings are built here from the parameter table, so a default changed in the table changes
#' the screen with no edit to this file.
#' @param id Module id.
#' @noRd
mod_integration_model_ui <- function(id) {
    ns <- shiny::NS(id)
    texts <- integrationGuiTexts()
    layout <- integrationLayoutTexts()
    # The two settings in view; the others keep their ids under "More settings". The long text of the support check
    # moves under its own "Details".
    spec <- integrationMofaParameterSpec()
    in_view <- c("num_factors", "support_check")
    short <- texts
    short[c("help_num_factors", "help_support_check")] <- unname(layout[c("model_help_factors", "model_help_support")])
    short[c("help_input_matrix", "help_scaling")] <- unname(layout[c("model_help_input_matrix", "model_help_scaling")])
    simulations <- list(input_matrix = texts[["help_input_matrix"]], scaling = texts[["help_scaling"]])
    settings <- function(names, note) integrationModelSettingsUi(ns, spec[c(names, INTEGRATION_GUI_MATCHING_PARAMETERS[
        INTEGRATION_GUI_MATCHING_PARAMETERS %in% names(spec)])], short, note = note, details = simulations)
    shiny::tagList(
        shiny::h3(texts[["model_heading"]]),
        shiny::p(texts[["model_intro"]]),
        omicActionBarUi(ns, main = testid(shiny::actionButton(ns("run"), texts[["run_button"]], class = "btn-primary",
            icon = shiny::icon("play"), onclick = integrationTrainingScript(ns("run"), layout[["model_training_line"]],
                layout[["model_bar_training"]])),
            "integration-model-run"),
            others = list(shiny::tagAppendAttributes(testid(shiny::uiOutput(ns("cancel_area"), inline = TRUE),
                "integration-model-cancel-area"), `data-button` = ns("cancel")))),
        integrationPageUi(shiny::tagList(
            shiny::h4(texts[["settings_heading"]]),
            testid(shiny::div(
                settings(in_view, texts[["settings_provisional"]]),
                shiny::tags$details(shiny::tags$summary(layout[["model_support_details"]]),
                    shiny::p(texts[["help_support_check"]])),
                shiny::tags$details(shiny::tags$summary(layout[["model_more"]]),
                    settings(setdiff(names(spec), c(in_view, INTEGRATION_GUI_MATCHING_PARAMETERS)), NULL))),
                "integration-model-settings"),
            shiny::tags$details(shiny::tags$summary(texts[["settings_matching_heading"]]),
                testid(shiny::uiOutput(ns("matching_settings")), "integration-model-matching")),
            shiny::h5(texts[["readiness_heading"]]),
            testid(shiny::uiOutput(ns("readiness"), role = "status"), "integration-model-readiness"),
            testid(shiny::actionButton(ns("recheck"), texts[["readiness_recheck"]], icon = shiny::icon("sync")),
                "integration-model-recheck")),
            integrationCardUi(ns,
                testid(shiny::uiOutput(ns("model_status"), role = "status"), "integration-model-status"),
                testid(shiny::uiOutput(ns("factors_notice")), "integration-model-factors-notice"),
                testid(shiny::uiOutput(ns("run_status"), role = "status"), "integration-model-run-status"),
                testid(shiny::uiOutput(ns("result")), "integration-model-result"),
                testid(shiny::tableOutput(ns("variance_table")), "integration-model-variance"))))
}

#' The Model tab's server (KIT-140).
#' @param id Module id.
#' @param workflow_data The integration bus (`state_manager`, `integration_alignment`, `integration_model`, `tab_status`).
#' @param paths `project_dirs$integration` (unused; the shell's signature).
#' @param texts `integrationGuiTexts()`.
#' @param probe The software check (`integrationMofaCapability`; a test may pass its own).
#' @param trainer NULL for MOFA2, or a stand-in with `integrationTrainMofa`'s form (tests; in process only).
#' @param withProgressFn The progress display around an in-process training (`shiny::withProgress`).
#' @return The tab's last model (`list(value, reference, status, parameters, trained_at)`) as a reactive.
#' @noRd
mod_integration_model_server <- function(id, workflow_data, paths, texts = integrationGuiTexts(),
    probe = integrationMofaCapability, trainer = NULL, withProgressFn = shiny::withProgress) {
    shiny::moduleServer(id, function(input, output, session) {
        spec <- integrationMofaParameterSpec()
        method <- setdiff(names(spec), INTEGRATION_GUI_MATCHING_PARAMETERS)
        model <- shiny::reactiveValues(result = NULL, error = NULL, running = FALSE, cancelled = FALSE, references = character())
        settings_values <- shiny::reactive(lapply(stats::setNames(method, method), function(name) input[[paste0("param_", name)]]))
        # The software is checked once the tab can train (a confirmed sample table) and again on request, not at start.
        capability <- shiny::reactive({
            input$recheck
            if (is.null(workflow_data$integration_alignment)) return(NULL)
            probe()
        })
        # A new import is a new integration: its models are counted afresh and an earlier one is no longer shown.
        shiny::observeEvent(workflow_data$state_manager, {
            model$result <- NULL
            model$error <- NULL
            model$running <- FALSE
            model$cancelled <- FALSE
            model$references <- character()
            workflow_data$integration_model <- NULL
            workflow_data$integration_steps_before_stale <- NULL
            workflow_data$integration_model_stale <- FALSE
        }, ignoreInit = TRUE)

        deliver <- function(value, reference, status, parameters, samples) {
            model$references <- unique(c(model$references, reference$entity_id))
            model$result <- list(value = value, reference = reference, status = status, parameters = parameters,
                trained_at = Sys.time())
            model$running <- FALSE
            workflow_data$integration_model <- list(reference = reference, parameters = parameters, status = status,
                trained_at = model$result$trained_at, models = model$references, samples = samples)
            # UX review G1-23: the steps are those of this model again, then compared with the table confirmed now.
            workflow_data$integration_steps_before_stale <- NULL
            workflow_data$integration_model_stale <- FALSE
            tab_status <- shiny::isolate(workflow_data$tab_status)
            tab_status$integration_model <- "complete"
            workflow_data$tab_status <- tab_status
            integrationMarkStaleModel(workflow_data)
        }
        refuse <- function(error) {
            model$running <- FALSE
            model$error <- integrationRefusalText(error, texts)
        }
        # The few-samples warning (D7) was shown at Sample Matching; the trained model keeps it as a note.
        quiet <- function(expr) withCallingHandlers(expr, integration_few_samples = function(warning) invokeRestart("muffleWarning"))

        shiny::observeEvent(input$run, {
            if (workflowPressRefused(session, own = "integration")) return(invisible(NULL))
            model$error <- NULL
            model$cancelled <- FALSE
            confirmed <- workflow_data$integration_alignment
            manager <- workflow_data$state_manager
            if (is.null(confirmed) || is.null(manager)) {
                model$error <- list(sentence = texts[["model_not_confirmed"]], detail = NULL)
                return()
            }
            tryCatch({
                parameters <- integrationModelParameters(confirmed$parameters, integrationModelSettings(settings_values(), spec, texts))
                # KIT-142: the confirmation of the sample table is kept with the model, for the record.
                confirmation <- integrationConfirmationRecord(confirmed)
                what <- integrationModelRunningText(integrationModelSettings(settings_values(), spec, texts))
                runner <- workflowOmicsManagedActions("integration")
                if (is.null(runner)) {
                    run <- withProgressFn(message = texts[["run_working"]], detail = what, value = 0.5,
                        quiet(runIntegrationModel(manager, parameters, probe = probe, trainer = trainer, confirmation = confirmation)))
                    export <- manager$.context$snapshot$exports[[INTEGRATION_MODEL_OPERATION]]
                    deliver(run$value, run$reference, run$status, export$parameters, confirmed$samples)
                    return(invisible(NULL))
                }
                checked <- integrationModelPrecheck(manager, parameters, probe)
                model$what <- what
                model$running <- TRUE
                # KIT-148: the worker is handed the sample match as its table in the store (`checked$request`).
                runner$run(list(omicsManagedProduct(INTEGRATION_MODEL_OPERATION, checked$request, function(result) {
                    acceptIntegrationModel(manager, checked$source, list(reference = result$reference, value = result$value),
                        checked$parameters, confirmation)
                    deliver(result$value, result$reference, result$display$status %||% "computed", checked$parameters,
                        confirmed$samples)
                })), failed = refuse)
            }, error = refuse)
        })

        # UX review G4-18: while a model trains on the worker, Train is off and the training can be stopped. In process
        # (`run_app()`) the app is busy until the training ends, so there is nothing to press.
        shiny::observeEvent(model$running, shiny::updateActionButton(session, "run", disabled = isTRUE(model$running)),
            ignoreInit = TRUE)
        output$cancel_area <- shiny::renderUI({
            if (!isTRUE(model$running)) return(NULL)
            testid(shiny::actionButton(session$ns("cancel"), texts[["cancel_button"]], icon = shiny::icon("stop")),
                "integration-model-cancel")
        })
        shiny::observeEvent(input$cancel, {
            runner <- workflowOmicsManagedActions("integration")
            if (is.null(runner) || !isTRUE(model$running)) return(invisible(NULL))
            stopped <- tryCatch({
                runner$cancel()
                TRUE
            }, error = function(error) {
                refuse(error)
                FALSE
            })
            if (!stopped) return(invisible(NULL))
            model$running <- FALSE
            model$cancelled <- TRUE
        })

        output$model_status <- shiny::renderUI({
            if (is.null(workflow_data$integration_alignment)) {
                return(shiny::div(class = "alert alert-info", texts[["model_not_confirmed"]]))
            }
            NULL
        })
        output$readiness <- shiny::renderUI({
            value <- capability()
            if (is.null(value)) return(NULL)
            if (isTRUE(value$available)) return(shiny::div(class = "alert alert-success", texts[["readiness_ok"]]))
            # KIT-240: the missing piece named, and how to get it; a check that does not name one gives the general sentence.
            key <- paste0("readiness_missing_", tolower(value$missing %||% ""))
            sentence <- if (key %in% names(texts)) texts[[key]] else texts[["refusal_mofa_unavailable"]]
            integrationRefusalUi(sentence, value$reason, class = "alert alert-warning", texts = texts)
        })
        output$matching_settings <- shiny::renderUI({
            confirmed <- workflow_data$integration_alignment
            if (is.null(confirmed)) return(NULL)
            do.call(shiny::tags$ul, lapply(integrationModelMatchingSettings(confirmed$parameters, spec, texts), shiny::tags$li))
        })
        # VAL-1214: MOFA2's warning that the factors are many for the samples, shown before training; training stays possible.
        output$factors_notice <- shiny::renderUI({
            confirmed <- workflow_data$integration_alignment
            if (is.null(confirmed)) return(NULL)
            factors <- tryCatch(integrationModelSettings(settings_values(), spec, texts)$num_factors, integration_parameters_invalid = function(error) NULL)
            limit <- integrationFactorSampleLimit(nrow(confirmed$samples), factors)
            if (is.null(limit)) return(NULL)
            shiny::div(class = "alert alert-warning", sprintf(texts[["factors_many_for_samples"]],
                limit$factors, limit$samples, limit$limit))
        })
        output$run_status <- shiny::renderUI({
            error <- model$error
            if (!is.null(error)) {
                return(integrationRefusalUi(sprintf(texts[["run_refused"]], error$sentence), error$detail, texts = texts))
            }
            if (isTRUE(model$running)) return(shiny::div(class = "alert alert-info", shiny::p(texts[["run_working"]]), shiny::p(model$what)))
            stopped <- if (isTRUE(model$cancelled)) shiny::div(class = "alert alert-info", texts[["run_cancelled"]])
            result <- model$result
            if (is.null(result)) return(if (is.null(stopped)) shiny::p(texts[["run_none"]]) else stopped)
            changed <- tryCatch({
                settings <- integrationModelSettings(settings_values(), spec, texts)
                !all(vapply(names(settings), function(name) identical(settings[[name]], result$parameters[[name]]), logical(1)))
            }, error = function(error) TRUE)
            shiny::tagList(stopped, integrationStaleModelUi(workflow_data, texts), shiny::div(class = "alert alert-success",
                shiny::p(sprintf(texts[["run_done"]], integrationTimeText(result$trained_at))),
                if (identical(result$status, "hit")) shiny::p(texts[["run_reused"]]),
                shiny::p(sprintf(texts[["run_count"]], length(model$references))),
                shiny::p("The model stays in the app until you close it. Save the results and the record to keep them."),
                if (changed) shiny::p(shiny::strong(texts[["run_settings_changed"]]))))
        })
        output$result <- shiny::renderUI({
            result <- model$result
            if (is.null(result)) return(NULL)
            summary <- integrationModelSummary(result$value, result$parameters, texts)
            shiny::tagList(shiny::h4(texts[["result_heading"]]),
                shiny::p(class = if (summary$converged) NULL else "text-danger", summary$convergence),
                shiny::p(summary$factors), shiny::p(summary$samples),
                # KIT-239: where the limitations of the model are stated.
                shiny::p(texts[["model_limits_pointer"]]),
                if (length(result$value$notes)) shiny::div(class = "alert alert-warning",
                    sprintf(texts[["few_samples"]], as.integer(result$value$shared_samples), INTEGRATION_FEW_SAMPLES)),
                shiny::h5(texts[["result_variance_heading"]]))
        })
        output$variance_table <- shiny::renderTable({
            result <- model$result
            shiny::req(result)
            integrationModelSummary(result$value, result$parameters, texts)$variance
        }, rownames = FALSE)

        # The page. The reason of the button is what the press itself refuses.
        layout <- integrationLayoutTexts()
        # Why the settings cannot be used, or NULL.
        settings_problem <- shiny::reactive(tryCatch({
            integrationModelSettings(settings_values(), spec, texts)
            NULL
        }, integration_gui_refusal = function(error) conditionMessage(error)))
        software_problem <- shiny::reactive({
            value <- capability()
            if (is.null(value) || isTRUE(value$available)) return(NULL)
            key <- paste0("readiness_missing_", tolower(value$missing %||% ""))
            if (key %in% names(texts)) texts[[key]] else texts[["refusal_mofa_unavailable"]]
        })
        # Every button of the bar has its reason output, or the bar keeps a busy circle; Cancel is never off.
        output$cancel_why <- shiny::renderText(NULL)
        step_off <- registerOmicAction(session, "run", function() {
            busy <- integrationBusyReason(session)
            if (isTRUE(model$running)) return(layout[["model_off_running"]])
            if (!is.null(busy)) return(busy)
            if (is.null(workflow_data$integration_alignment)) return(texts[["model_not_confirmed"]])
            software_problem() %||% settings_problem()
        }, texts[["run_button"]], output)
        changed <- shiny::reactive({
            result <- model$result
            if (is.null(result)) return(FALSE)
            tryCatch({
                settings <- integrationModelSettings(settings_values(), spec, texts)
                !all(vapply(names(settings), function(name) identical(settings[[name]], result$parameters[[name]]), logical(1)))
            }, error = function(error) TRUE)
        })
        standard <- shiny::reactive(identical(integrationModelSettings(settings_values(), spec, texts),
            integrationModelSettings(lapply(spec[method], function(entry) entry$default), spec, texts)))
        # The step list: a model of other settings than those shown is not Done, and nothing after it is while one trains.
        shiny::observe({
            workflow_data$integration_model_changed <- !is.null(workflow_data$integration_model) && changed()
        })
        shiny::observe(workflow_data$integration_training <- isTRUE(model$running))
        started <- NULL
        page <- shiny::reactive({
            confirmed <- !is.null(workflow_data$integration_alignment)
            trained <- !is.null(workflow_data$integration_model)
            software <- software_problem()
            setting <- settings_problem()
            remedy <- if (!is.null(software)) layout[["model_remedy_software"]] else
                if (!is.null(setting)) layout[["model_remedy_setting"]]
            if (isTRUE(model$running)) {
                started <<- started %||% format(Sys.time(), "%H:%M")
                return(list(state = "running", button = texts[["run_button"]], step = layout[["model_running_step"]],
                    started = started))
            }
            started <<- NULL
            state <- if (!confirmed) "not_ready" else if (!is.null(remedy)) "refused" else
                if (trained && !changed() && !isTRUE(workflow_data$integration_model_stale)) "done" else "ready"
            # "The standard values are filled in" only where they are, and not after a training that failed.
            variant <- if (state == "ready") {
                if (trained && changed()) "changed" else if (!is.null(model$error) || !standard()) "own"
            }
            list(state = state, button = texts[["run_button"]], variant = variant, remedy = if (state == "refused") remedy)
        })
        summary <- shiny::reactive({
            result <- model$result
            if (!is.null(result)) integrationModelSummary(result$value, result$parameters, texts)
        })
        bar <- shiny::reactive({
            state <- page()$state
            if (!is.null(model$error)) return(list(state = "refused", text = layout[["bar_refused"]]))
            if (state == "done" && !isTRUE(summary()$converged)) {
                return(list(state = "attention", text = layout[["model_bar_not_converged"]]))
            }
            if (state == "ready" && isTRUE(workflow_data$integration_model_stale)) {
                return(list(off = step_off(), state = "ready", text = sprintf(texts[["model_stale"]], texts[["run_button"]])))
            }
            list(off = step_off(), state = state, text = switch(state, ready = layout[["model_bar_ready"]], done = layout[["model_bar_done"]],
                running = layout[["model_bar_training"]]))
        })
        head <- shiny::reactive({
            result <- model$result
            if (is.null(result)) return(layout[["model_head_none"]])
            sprintf(layout[["model_head_done"]], ncol(result$value$factors) - 1L, nrow(result$value$samples))
        })
        integrationRegisterPage(output, workflow_data, "integration_model", page, bar, head)
        shiny::outputOptions(output, "matching_settings", suspendWhenHidden = FALSE)

        shiny::reactive(model$result)
    })
}
