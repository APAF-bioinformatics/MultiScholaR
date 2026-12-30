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

# KIT-141: the integration workflow's Enrichment tab, behind the integration gate like every integration tab. For the
# model the Model tab trained last, it ranks every measured feature of a chosen data set by its correlation with a
# chosen factor and enriches the ranked list: STRING for proteins and genes (the user's key, used for this query only
# and never kept), KEGG or Reactome for metabolites and lipids (tables downloaded in the app, their release and
# SHA-256 kept). KEGG and Reactome tests run in the app process (`runIntegrationEnrichment`, bounded by the 120 s limit of
# the permutation test). KIT-361: while the application runs, the STRING query and the pathway-table download are
# background tasks with a Cancel (`R/utils_integration_enrichment_background.R`); the key reaches only the child that
# queries STRING, on its standard input; never the managed worker, an environment variable, a command line, a file or a
# log. Where the query or the download is an injected stand-in, or test mode is on, the call stays in process. The step is
# optional: the tab opens the Record tab as soon as the Results tab is complete. Recorded divergence from
# conventions/R-shiny.md (module function names, fluidRow layout; `actionButton` with `shinyjs` instead of
# `input_task_button`): the integration tabs' existing pattern is kept, under the existing-code rule of conventions/R.md.

#' The Enrichment settings whose default is the human one (KIT-267, VAL-310): they carry the organism mark.
#' @noRd
INTEGRATION_ENRICHMENT_ORGANISM_SETTINGS <- c("string_species", "kegg_organism", "reactome_organism")

#' A setting's label on the Enrichment tab (KIT-240, R1-04; KIT-267): the label, and, for a default that awaits
#' confirmation (`integrationParameterProvisional`: its `settled_by` says so; none today), the mark in brackets after it,
#' or, for an organism setting, the organism mark (the default is human).
#' @param texts `integrationGuiTexts()`.
#' @param key The label's key in the wording table.
#' @param entry The setting's entry of `integrationEnrichmentParameterSpec()`.
#' @param organism Whether the setting is an organism setting.
#' @return One string.
#' @noRd
integrationEnrichmentLabel <- function(texts, key, entry, organism = FALSE) {
    if (integrationParameterProvisional(entry)) return(sprintf("%s (%s)", texts[[key]], texts[["mark_provisional"]]))
    if (organism) sprintf("%s (%s)", texts[[key]], texts[["mark_organism"]]) else texts[[key]]
}

#' The Enrichment tab's UI.
#' @param id Module id.
#' @noRd
mod_integration_enrichment_ui <- function(id) {
    ns <- shiny::NS(id)
    texts <- integrationGuiTexts()
    spec <- integrationEnrichmentParameterSpec()
    # KIT-240 (R1-04): a default that awaits confirmation carries the mark in its label; KIT-267: so does an organism default.
    label <- function(key, name) integrationEnrichmentLabel(texts, key, spec[[name]],
        organism = name %in% INTEGRATION_ENRICHMENT_ORGANISM_SETTINGS)
    layout <- integrationLayoutTexts()
    # Only the settings of the chosen database show; the ids are those of before.
    chosen <- function(databases, ...) {
        shiny::conditionalPanel(paste(sprintf("input['%s'] == '%s'", ns("database"), databases), collapse = " || "), ...)
    }
    shiny::tagList(
        shiny::h3(texts[["enrich_heading"]]),
        shiny::p(texts[["enrich_intro"]]),
        shiny::p(shiny::em(texts[["enrich_optional"]])),
        omicActionBarUi(ns, main = testid(shiny::actionButton(ns("run"), texts[["enrich_run"]], class = "btn-primary",
            icon = shiny::icon("play")), "integration-enrichment-run"),
            others = list(
                testid(shiny::actionButton(ns("download"), texts[["enrich_download"]], icon = shiny::icon("download")),
                    "integration-enrichment-download"),
                testid(shiny::actionButton(ns("save"), texts[["enrich_save"]], icon = shiny::icon("floppy-disk")),
                    "integration-enrichment-save"))),
        integrationPageUi(shiny::tagList(
            shiny::h4(layout[["enrich_step_what"]]),
            shiny::selectInput(ns("factor"), texts[["enrich_factor"]], choices = character()),
            shiny::selectInput(ns("view"), texts[["enrich_view"]], choices = character()),
            shiny::selectInput(ns("database"), texts[["enrich_database"]], choices = character()),
            testid(shiny::uiOutput(ns("id_column_ui")), "integration-enrichment-id-column"),
            shiny::uiOutput(ns("id_matches")),
            # KIT-433: the reference organism route's control exists only when the reference mapping tool is on; with the
            # option off the tab is as it was.
            if (referenceMappingEnabled()) testid(shiny::uiOutput(ns("reference_ui")), "integration-enrichment-reference"),
            testid(shiny::div(chosen("string",
                shiny::numericInput(ns("string_species"), label("enrich_string_species", "string_species"),
                    spec$string_species$default, step = 1L),
                shiny::numericInput(ns("string_fdr"), texts[["enrich_string_fdr"]], spec$string_fdr$default,
                    min = 0, max = 1, step = 0.01),
                shiny::passwordInput(ns("string_key"), texts[["enrich_key"]], value = ""),
                shiny::p(shiny::em(texts[["enrich_key_note"]])))), "integration-enrichment-string"),
            testid(shiny::div(chosen(c("kegg", "reactome"),
                chosen("kegg", shiny::textInput(ns("kegg_organism"), label("enrich_kegg_organism", "kegg_organism"),
                    spec$kegg_organism$default)),
                chosen("reactome", shiny::textInput(ns("reactome_organism"), label("enrich_reactome_organism",
                    "reactome_organism"), spec$reactome_organism$default)),
                shiny::h4(layout[["enrich_step_tables"]]),
                testid(shiny::uiOutput(ns("download_status"), role = "status"), "integration-enrichment-download-status"),
                shiny::p(shiny::em(texts[["enrich_kegg_terms"]])))), "integration-enrichment-pathways"),
            shiny::h4(layout[["enrich_step_run"]]),
            # KIT-183: the test, pre-selected with the test of record for the chosen data set, and its sentence.
            chosen(c("kegg", "reactome"),
                testid(shiny::uiOutput(ns("test_ui")), "integration-enrichment-test"),
                # KIT-191 (D1): the number of reorderings, for the permutation test only.
                testid(shiny::conditionalPanel(sprintf("input['%s'] == 'permutation'", ns("test")),
                    shiny::selectInput(ns("permutations"), texts[["enrich_permutations"]],
                        choices = stats::setNames(as.character(INTEGRATION_ENRICHMENT_PERMUTATIONS),
                            unname(texts[paste0("enrich_permutations_", INTEGRATION_ENRICHMENT_PERMUTATIONS)])),
                        selected = as.character(spec$permutations$default))), "integration-enrichment-permutations"),
                # KIT-184 (VAL-62): "Adjust for removed RUV factors", for the tests that have a design.
                testid(shiny::uiOutput(ns("adjust_ui")), "integration-enrichment-adjust"),
                testid(shiny::uiOutput(ns("test_note")), "integration-enrichment-test-note")),
            shiny::tags$details(shiny::tags$summary(texts[["enrich_settings_heading"]]),
                shiny::selectInput(ns("correlation_method"), label("enrich_correlation_method", "correlation_method"),
                    choices = stats::setNames(c("pearson", "spearman"), unname(texts[c("enrich_correlation_pearson",
                        "enrich_correlation_spearman")])), selected = spec$correlation_method$default),
                shiny::numericInput(ns("min_samples"), label("enrich_min_samples", "min_samples"), spec$min_samples$default,
                    min = 3L, step = 1L),
                # KIT-191: the seed is shown for the tests that use one (the pre-ranked and permutation tests).
                testid(shiny::conditionalPanel(sprintf(paste("(input['%s'] == 'kegg' || input['%s'] ==",
                    "'reactome') && (input['%s'] == 'gsea' || input['%s'] == 'permutation')"), ns("database"), ns("database"),
                    ns("test"), ns("test")),
                    shiny::numericInput(ns("seed"), label("enrich_seed", "seed"), spec$seed$default, step = 1L)),
                    "integration-enrichment-seed"),
                chosen(c("kegg", "reactome"),
                    shiny::numericInput(ns("min_set_size"), label("enrich_min_set", "min_set_size"),
                        spec$min_set_size$default, min = 5L, step = 1L),
                    shiny::numericInput(ns("max_set_size"), label("enrich_max_set", "max_set_size"),
                        spec$max_set_size$default, min = 5L, step = 1L)))),
            integrationCardUi(ns,
                testid(shiny::uiOutput(ns("status"), role = "status"), "integration-enrichment-status"),
                testid(shiny::uiOutput(ns("result"), role = "status"), "integration-enrichment-result"),
                testid(shiny::uiOutput(ns("save_status"), role = "status"), "integration-enrichment-save-status"),
                shiny::uiOutput(ns("need_tables")),
                shiny::h4(texts[["enrich_plot_heading"]]),
                testid(shiny::uiOutput(ns("plot_note")), "integration-enrichment-plot-note"),
                testid(shiny::plotOutput(ns("plot"), height = "auto"), "integration-enrichment-plot"),
                shiny::h4(texts[["enrich_terms_heading"]]),
                shiny::div(`data-testid` = "integration-enrichment-terms", DT::DTOutput(ns("terms"))),
                # KIT-191 (D6 (a)): how each test behaved, for the data set's kind.
                chosen(c("kegg", "reactome"), shiny::tags$details(shiny::tags$summary(layout[["enrich_reliable"]]),
                    testid(shiny::uiOutput(ns("evidence")), "integration-enrichment-evidence"))))))
}

#' The Enrichment tab's settings as the request `runIntegrationEnrichment` takes (KIT-141): the chosen factor, data set
#' and database, the identifier column for metabolites and lipids, and every setting. The key is not among them.
#' @param input The tab's inputs (a list or Shiny's input).
#' @param has_reference KIT-433: whether the chosen data set has a usable reference mapping; a ticked reference route box
#'   left over from another data set is ignored when it has not (I433-07).
#' @return Named list.
#' @noRd
integrationEnrichmentRequest <- function(input, has_reference = TRUE) {
    out <- list(factor = input$factor, view = input$view, database = input$database,
        correlation_method = input$correlation_method, min_samples = input$min_samples, seed = input$seed,
        string_species = input$string_species, string_fdr = input$string_fdr, kegg_organism = input$kegg_organism,
        reactome_organism = input$reactome_organism, min_set_size = input$min_set_size, max_set_size = input$max_set_size)
    # KIT-433: STRING with the reference organism mapping, only while the reference mapping tool is on.
    if (identical(input$database, "string") && isTRUE(input$reference_route) && referenceMappingEnabled() &&
        isTRUE(has_reference)) {
        out$id_column <- INTEGRATION_ENRICHMENT_REFERENCE_COLUMN
    }
    if (isTRUE(input$database %in% c("kegg", "reactome"))) {
        out$id_column <- input$id_column
        # KIT-183: the test for KEGG and Reactome only; STRING ignores it.
        out$test <- input$test
        # KIT-191: the number of reorderings, for the permutation test only.
        if (identical(input$test, "permutation") && !is.null(input$permutations)) {
            out$permutations <- as.integer(input$permutations)
        }
        # KIT-184 (VAL-62): the adjustment for removed RUV factors, for a test that has a design only (the control is
        # hidden for the others, so a hidden control never causes a refusal).
        if (isTRUE(input$test %in% INTEGRATION_ENRICHMENT_DESIGN_TESTS) && !is.null(input$adjust_ruv_factors)) {
            out$adjust_ruv_factors <- isTRUE(input$adjust_ruv_factors)
        }
    }
    Filter(Negate(is.null), out)
}

#' The Enrichment tab's server (KIT-141).
#' @param id Module id.
#' @param workflow_data The integration bus (`state_manager`, `integration_model`, `integration_enrichment`, `tab_status`).
#' @param paths `project_dirs$integration` (unused; the results are kept in the integration store).
#' @param texts `integrationGuiTexts()`.
#' @param query The STRING client (`integrationStringRankedEnrichment`; tests pass a stand-in).
#' @param download The downloader of the pathway tables (`integrationEnrichmentDownload`; tests pass a stand-in).
#' @param withProgressFn The progress display around the download and the run (`shiny::withProgress`).
#' @return The latest run's display, as a reactive.
#' @noRd
mod_integration_enrichment_server <- function(id, workflow_data, paths, texts = integrationGuiTexts(),
    query = integrationStringRankedEnrichment, download = integrationEnrichmentDownload, withProgressFn = shiny::withProgress) {
    shiny::moduleServer(id, function(input, output, session) {
        state <- shiny::reactiveValues(model = NULL, run = NULL, error = NULL, mapping = NULL, download_error = NULL, saved = NULL)
        # KIT-361: the tab's background tasks (one at a time: the STRING query or the download).
        bg <- integrationEnrichBackgroundState(session)
        shiny::observeEvent(input$enrich_cancel, endIntegrationEnrich(bg), ignoreInit = TRUE)
        # The Record tab does not wait for this optional step.
        shiny::observeEvent(workflow_data$tab_status$integration_results, {
            status <- workflow_data$tab_status
            if (identical(status$integration_results, "complete") && identical(status$integration_record, "disabled")) {
                status$integration_record <- "pending"
                workflow_data$tab_status <- status
            }
        }, ignoreNULL = TRUE)
        # A new model (or none): its factors and data sets; no earlier result is shown.
        shiny::observeEvent(workflow_data$integration_model, {
            # KIT-361: a STRING query for the old model is stopped; its answer is not kept.
            endIntegrationEnrich(bg, "stale", kind = "run")
            state$run <- NULL
            state$saved <- NULL
            state$error <- NULL
            workflow_data$integration_enrichment <- NULL
            model <- workflow_data$integration_model
            manager <- workflow_data$state_manager
            state$model <- NULL
            if (is.null(model) || is.null(manager)) return()
            facts <- tryCatch(withWorkflowStateScope(manager, function() {
                value <- hydrateSavedWorkflowEntity(manager$.context$store, model$reference)$value
                object <- integrationImportedObject(manager, fields = c("features", "design_matrix", "inputs"))
                parameters <- manager$.context$snapshot$exports[[INTEGRATION_MODEL_OPERATION]]$parameters
                list(factors = setdiff(names(value$factors), "biological_sample"), views = names(value$weights),
                    omics = integrationViewOmics(object)[names(value$weights)],
                    columns = lapply(object@features[names(value$weights)], function(f) setdiff(names(f), "feature_id")),
                    # KIT-183: each data set's biological samples (the test of record and the few-samples sentence)
                    # and the values the model was trained on (the RUV note).
                    samples = vapply(names(value$weights), function(view) length(integrationEnrichmentViewSamples(object,
                        value, parameters, view)), integer(1)),
                    input_matrix = as.character(parameters$input_matrix %||% "uncorrected"),
                    identifiers = integrationIdentifierMatches(object@features[names(value$weights)],
                        integrationViewOmics(object)[names(value$weights)]),
                    # KIT-433: per data set, the reference organism of its mapping (NULL where it has none).
                    reference = if (referenceMappingEnabled()) lapply(object@features[names(value$weights)],
                        function(features) tryCatch(integrationEnrichmentReferenceOrganism(features),
                            error = function(condition) NULL)),
                    # I433-06: where the mapping's columns are there but the route is refused, the refusal's sentence.
                    reference_reason = if (referenceMappingEnabled()) lapply(object@features[names(value$weights)],
                        function(features) if (all(INTEGRATION_ENRICHMENT_REFERENCE_COLUMNS %in% names(features))) {
                            tryCatch({
                                integrationEnrichmentReferenceOrganism(features)
                                NULL
                            }, error = function(condition) conditionMessage(condition))
                        }))
            }), error = function(error) NULL)
            state$model <- facts
            if (is.null(facts)) return()
            shiny::updateSelectInput(session, "factor", choices = facts$factors, selected = facts$factors[[1L]])
            shiny::updateSelectInput(session, "view", choices = facts$views, selected = facts$views[[1L]])
        }, ignoreNULL = FALSE)
        # The databases of the chosen data set's omic.
        shiny::observe({
            facts <- state$model
            view <- input$view
            if (is.null(facts) || is.null(view) || !view %in% facts$views) return()
            databases <- INTEGRATION_ENRICHMENT_DATABASES[[facts$omics[[view]]]]
            shiny::updateSelectInput(session, "database", choices = stats::setNames(databases,
                unname(texts[paste0("enrich_database_", databases)])), selected = databases[[1L]])
        })
        output$id_column_ui <- shiny::renderUI({
            facts <- state$model
            if (is.null(facts) || !isTRUE(input$database %in% c("kegg", "reactome")) || !isTRUE(input$view %in% facts$views)) {
                return(NULL)
            }
            columns <- facts$columns[[input$view]]
            # The column whose values look like the database's identifiers is chosen first.
            found <- facts$identifiers[[input$view]][[input$database]]
            selected <- if (length(found) && max(found$matching) > 0L) found$column[[which.max(found$matching)]]
            shiny::tagList(shiny::selectInput(session$ns("id_column"), texts[["enrich_id_column"]],
                choices = columns, selected = selected), shiny::p(shiny::em(texts[[paste0("enrich_id_column_", input$database)]])))
        })
        output$id_matches <- shiny::renderUI({
            facts <- state$model
            if (is.null(facts) || !isTRUE(input$database %in% c("kegg", "reactome")) || !isTRUE(input$view %in% facts$views)) {
                return(NULL)
            }
            found <- facts$identifiers[[input$view]][[input$database]]
            at <- match(input$id_column %||% "", found$column)
            if (is.na(at)) return(NULL)
            shiny::p(sprintf(layout[["enrich_identifiers"]], found$matching[[at]], found$values[[at]],
                if (input$database == "kegg") "KEGG" else "ChEBI"))
        })
        # KIT-433: the reference organism route, for STRING on a data set whose features carry the reference mapping.
        output$reference_ui <- shiny::renderUI({
            facts <- state$model
            reference <- if (!is.null(facts) && isTRUE(input$view %in% facts$views)) facts$reference[[input$view]]
            if (!identical(input$database, "string")) return(NULL)
            if (is.null(reference)) {
                reason <- if (!is.null(facts) && isTRUE(input$view %in% facts$views)) facts$reference_reason[[input$view]]
                return(if (!is.null(reason)) shiny::p(shiny::em(reason)))
            }
            shiny::tagList(shiny::checkboxInput(session$ns("reference_route"), texts[["enrich_reference_label"]], value = FALSE),
                shiny::p(shiny::em(sprintf(texts[["enrich_reference_help"]], reference$name, reference$string_species))),
                shiny::p(shiny::em(texts[["enrich_reference_manual"]])))
        })
        # The mapping's species is the reference's: it is set when the route is chosen.
        shiny::observeEvent(input$reference_route, {
            facts <- state$model
            reference <- if (!is.null(facts) && isTRUE(input$view %in% facts$views)) facts$reference[[input$view]]
            if (isTRUE(input$reference_route) && !is.null(reference)) {
                shiny::updateNumericInput(session, "string_species", value = as.integer(reference$string_species))
            }
        }, ignoreInit = TRUE)
        # KIT-183: the test selector, for KEGG and Reactome only (STRING has its own test).
        output$test_ui <- shiny::renderUI({
            facts <- state$model
            if (is.null(facts) || !isTRUE(input$database %in% c("kegg", "reactome")) || !isTRUE(input$view %in% facts$views)) {
                return(NULL)
            }
            integrationEnrichmentTestInput(session$ns("test"), facts$samples[[input$view]], texts)
        })
        # KIT-184 (VAL-62, VAL-160): the adjustment's control, shown for a test that has a design; off unless the user
        # switches it on, whatever the model was trained on.
        output$adjust_ui <- shiny::renderUI({
            facts <- state$model
            if (is.null(facts) || !isTRUE(input$database %in% c("kegg", "reactome")) || !isTRUE(input$view %in% facts$views) ||
                !isTRUE(input$test %in% INTEGRATION_ENRICHMENT_DESIGN_TESTS)) {
                return(NULL)
            }
            shiny::tagList(shiny::checkboxInput(session$ns("adjust_ruv_factors"), texts[["enrich_adjust_ruv"]], value = FALSE),
                {
                    # T-3: the caution is the sentence in view.
                    help <- strsplit(texts[["enrich_adjust_ruv_help"]], "(?<=[.])\\s+(?=[A-Z0-9])", perl = TRUE)[[1L]]
                    caution <- startsWith(help, "Because the unwanted factors are estimated")
                    shiny::tagList(shiny::p(shiny::em(help[caution])),
                        simulationDetails(paste(help[!caution], collapse = " ")))
                })
        })
        simulationDetails <- function(text) {
            if (!is.null(text)) shiny::tags$details(
                shiny::tags$summary(integrationLayoutTexts()[["model_support_details"]]), shiny::p(shiny::em(text)))
        }
        output$test_note <- shiny::renderUI({
            facts <- state$model
            if (is.null(facts) || !isTRUE(input$database %in% c("kegg", "reactome")) || !isTRUE(input$view %in% facts$views) ||
                is.null(input$test)) {
                return(NULL)
            }
            notes <- integrationEnrichmentTestNotes(input$test, facts$samples[[input$view]], facts$input_matrix,
                facts$omics[[input$view]], texts, permutations = as.integer(input$permutations %||% "1000"))
            if (!length(notes)) return(NULL)
            # T-3: the test's own note shows one sentence of simulation results; the warnings after it stay whole.
            main <- integrationEnrichmentNoteSplit(notes[[1L]], input$test, facts$omics[[input$view]])
            shiny::tagList(lapply(c(main$shown, notes[-1L]), function(sentence) shiny::p(shiny::em(sentence))),
                simulationDetails(main$rest))
        })
        output$evidence <- shiny::renderUI({
            facts <- state$model
            if (is.null(facts) || !isTRUE(input$database %in% c("kegg", "reactome")) || !isTRUE(input$view %in% facts$views)) {
                return(NULL)
            }
            integrationEnrichmentEvidenceUi(facts$omics[[input$view]], texts)
        })
        layout <- integrationLayoutTexts()
        # KIT-361 keeps the task's state outside Shiny: it is looked at while a task runs, so that the reasons follow it.
        working <- shiny::reactiveVal(NULL)
        follow <- function() if (isTRUE(bg$active)) working(working() %||% format(Sys.time(), "%H:%M"))
        shiny::observe({
            if (is.null(working())) return()
            shiny::invalidateLater(500, session)
            if (!isTRUE(bg$active)) working(NULL)
        })
        shiny::observeEvent(input$download, {
            # KIT-361 (A361-06): a click while a task runs is ignored on the server (the browser's disabling is not enough).
            if (isTRUE(bg$active)) return()
            state$download_error <- NULL
            database <- input$database
            if (!isTRUE(database %in% c("kegg", "reactome"))) return()
            if (integrationEnrichBackgroundRoute(download, integrationEnrichmentDownload)) {
                integrationDownloadRunBackground(session, bg, database, input$kegg_organism, texts,
                    accept = function(mapping) state$mapping[[database]] <- mapping,
                    fail = function(refusal) state$download_error <- refusal)
                follow()
                return()
            }
            mapping <- tryCatch(withProgressFn(message = texts[["enrich_downloading"]], value = 0.5,
                if (database == "kegg") integrationDownloadKeggMapping(input$kegg_organism, download) else
                    integrationDownloadReactomeMapping(download)),
                error = function(error) {
                    state$download_error <- integrationRefusalText(error, texts)
                    NULL
                })
            if (!is.null(mapping)) state$mapping[[database]] <- mapping
        })
        output$download_status <- shiny::renderUI({
            if (!is.null(state$download_error)) {
                return(integrationRefusalUi(state$download_error$sentence, state$download_error$detail, texts = texts))
            }
            mapping <- state$mapping[[input$database %||% ""]]
            if (is.null(mapping)) return(NULL)
            shiny::div(class = "alert alert-info", sprintf(texts[["enrich_downloaded"]], mapping$database, mapping$release,
                nrow(mapping$table)))
        })
        # The run's acceptance: what the tab keeps of a finished run, for the synchronous and the background route alike.
        accept <- function(run) {
            state$run <- run
            state$saved <- NULL
            workflow_data$integration_enrichment <- list(model = workflow_data$integration_model$reference$entity_id,
                entry = integrationEnrichmentKey(run$entry$factor, run$entry$view, run$entry$database, run$entry$settings$test,
                    run$entry$settings$adjust_ruv_factors),
                # any new run, also with the same choices, makes an earlier record out of date
                run_at = Sys.time())
            # Audit M3: an enrichment of an earlier table's model does not tick the step.
            if (isTRUE(shiny::isolate(workflow_data$integration_model_stale))) return()
            status <- shiny::isolate(workflow_data$tab_status)
            status$integration_enrichment <- "complete"
            workflow_data$tab_status <- status
        }
        shiny::observeEvent(input$run, {
            if (workflowPressRefused(session)) return(invisible(NULL))
            # KIT-361 (A361-06): ignored while a task runs, before the key is read.
            if (isTRUE(bg$active)) return()
            state$error <- NULL
            manager <- workflow_data$state_manager
            if (is.null(manager) || is.null(workflow_data$integration_model)) {
                state$error <- list(sentence = texts[["enrich_not_trained"]], detail = NULL)
                return()
            }
            request <- integrationEnrichmentRequest(shiny::reactiveValuesToList(input),
                has_reference = !is.null(state$model$reference[[input$view %||% ""]]))
            # KIT-361: STRING goes to a background task. The key is read in `integrationStringLaunch`, not here.
            if (identical(request$database, "string") && integrationEnrichBackgroundRoute(query, integrationStringRankedEnrichment)) {
                integrationStringRunBackground(session, input, bg, workflow_data, manager, request,
                    mapping = state$mapping[[request$database %||% ""]], texts = texts, withProgressFn = withProgressFn,
                    accept = accept, fail = function(refusal) state$error <- refusal,
                    time_limit = INTEGRATION_ENRICHMENT_TAB_SECONDS)
                follow()
                return()
            }
            # The key is read here and handed to this call only; the field is emptied straight after.
            key <- input$string_key
            shiny::updateTextInput(session, "string_key", value = "")
            # KIT-364: STRING is the call that can take many minutes; KEGG and Reactome run locally and are short.
            running <- texts[[if (identical(request$database, "string")) "enrich_running_string" else "enrich_running"]]
            run <- tryCatch(withProgressFn(message = running, value = 0.5,
                runIntegrationEnrichment(manager, request, api_key = if (identical(request$database, "string")) key,
                    mapping = state$mapping[[request$database %||% ""]], query = query,
                    time_limit = INTEGRATION_ENRICHMENT_TAB_SECONDS)),
                error = function(error) {
                    state$error <- integrationRefusalText(error, texts)
                    NULL
                })
            key <- NULL
            if (is.null(run)) return()
            accept(run)
        })
        output$status <- shiny::renderUI({
            if (is.null(workflow_data$integration_model)) return(shiny::div(class = "alert alert-info", texts[["enrich_not_trained"]]))
            integrationStaleModelUi(workflow_data, texts)
        })
        output$result <- shiny::renderUI({
            if (!is.null(state$error)) {
                return(integrationRefusalUi(sprintf(texts[["enrich_refused"]], state$error$sentence), state$error$detail,
                    texts = texts))
            }
            run <- state$run
            if (is.null(run)) return(NULL)
            shiny::tagList(integrationStaleModelUi(workflow_data, texts), shiny::div(class = "alert alert-success",
                lapply(integrationEnrichmentSummary(run$run$value, texts, run$entry), shiny::p)))
        })
        output$terms <- DT::renderDT({
            run <- state$run
            shiny::req(!is.null(run))
            DT::datatable(as.data.frame(run$run$value$terms), rownames = FALSE, options = list(pageLength = 15, scrollX = TRUE))
        })
        # VAL-1215 (3): the plot of the stored answer (no service call) and its save with the table.
        output$plot_note <- shiny::renderUI({
            run <- state$run
            if (is.null(run)) return(NULL)
            table <- integrationEnrichmentPlotTable(run$run$value)
            unplaced <- if (is.null(table)) 0L else attr(table, "unplaced")
            shiny::tagList(
                shiny::p(shiny::em(if (is.null(table)) texts[["enrich_plot_none"]] else
                    sprintf(texts[["enrich_plot_note"]], INTEGRATION_ENRICHMENT_PLOT_TOP_TERMS))),
                if (unplaced > 0L) shiny::p(shiny::em(sprintf(texts[["enrich_plot_unplaced"]], unplaced))))
        })
        # The height follows the bars, as the saved file's does.
        output$plot <- shiny::renderPlot(alt = "Bar chart of the enriched terms. The values are in the table on this page.", {
            run <- state$run
            shiny::req(!is.null(run))
            plot <- integrationEnrichmentPlot(run$run$value, texts)
            shiny::req(!is.null(plot))
            plot
        }, height = function() {
            table <- if (!is.null(state$run)) integrationEnrichmentPlotTable(state$run$run$value)
            as.integer(72 * integrationEnrichmentPlotHeight(if (is.null(table)) 0L else nrow(table)))
        })
        shiny::observeEvent(input$save, {
            if (workflowPressRefused(session)) return(invisible(NULL))
            state$saved <- NULL
            run <- state$run
            manager <- workflow_data$state_manager
            if (is.null(run) || is.null(manager)) return()
            state$saved <- tryCatch(c(integrationSaveEnrichment(manager, run, paths, texts), list(failed = FALSE)),
                error = function(error) c(integrationRefusalText(error, texts), list(failed = TRUE)))
        })
        output$save_status <- shiny::renderUI({
            saved <- state$saved
            if (is.null(saved)) return(NULL)
            if (isTRUE(saved$failed)) {
                return(integrationRefusalUi(sprintf(texts[["save_refused"]], saved$sentence), saved$detail, texts = texts))
            }
            note <- saveFigurePdfNote(saved$figures)
            shiny::div(class = "alert alert-success", sprintf(texts[["enrich_saved"]], length(saved$tables), length(saved$figures),
                saved$tables_dir, saved$plots_dir), if (!is.null(note)) shiny::p(note),
                if (isTRUE(workflow_data$integration_model_stale)) shiny::p(texts[["enrich_saved_stale"]]))
        })
        # The page. The reasons are what each press itself refuses, or does nothing on.
        pathways <- shiny::reactive(isTRUE(input$database %in% c("kegg", "reactome")))
        missing_tables <- shiny::reactive({
            if (!pathways()) return(FALSE)
            mapping <- state$mapping[[input$database]]
            !(is.list(mapping) && identical(tolower(mapping$database), input$database) && is.data.frame(mapping$table))
        })
        running <- function() if (!is.null(working())) layout[["enrich_running"]]
        step_off <- registerOmicAction(session, "run", function() {
            busy <- running() %||% integrationBusyReason(session)
            if (!is.null(busy)) return(busy)
            if (is.null(workflow_data$integration_model)) return(texts[["enrich_not_trained"]])
            if (missing_tables()) layout[["enrich_need_tables"]]
        }, texts[["enrich_run"]], output)
        registerOmicAction(session, "download", function() {
            running() %||% if (!pathways()) layout[["enrich_string_no_tables"]]
        }, texts[["enrich_download"]], output)
        registerOmicAction(session, "save", function() {
            if (is.null(state$run)) layout[["enrich_need_run"]]
        }, texts[["enrich_save"]], output)
        output$need_tables <- shiny::renderUI({
            if (missing_tables() && !is.null(workflow_data$integration_model)) {
                shiny::div(class = "integration-need-tables", shiny::p(layout[["enrich_need_tables"]]))
            }
        })
        page <- shiny::reactive({
            state_name <- if (!is.null(working())) "running" else
                if (is.null(workflow_data$integration_model)) "not_ready" else
                if (!is.null(state$error)) "refused" else
                if (!is.null(state$run) && !isTRUE(workflow_data$integration_model_stale)) "done" else
                if (missing_tables()) "not_ready" else "ready"
            list(state = state_name, button = texts[["enrich_run"]],
                variant = if (state_name == "not_ready" && !is.null(workflow_data$integration_model)) "pathways",
                step = if (state_name == "running") texts[["tab_enrichment"]], started = working())
        })
        bar <- shiny::reactive({
            state_name <- page()$state
            if (state_name == "refused") return(list(state = "refused", text = layout[["bar_refused"]]))
            list(off = step_off(), state = state_name, text = switch(state_name, ready = layout[["enrich_bar_ready"]],
                done = layout[["enrich_bar_done"]], running = layout[["enrich_running"]]))
        })
        head <- shiny::reactive({
            run <- state$run
            if (is.null(run)) return(layout[["enrich_head_none"]])
            sprintf(layout[["enrich_head_done"]], run$entry$factor, run$entry$view)
        })
        integrationRegisterPage(output, workflow_data, "integration_enrichment", page, bar, head)

        shiny::reactive(state$run)
    })
}

#' For each metabolite or lipid data set, how many values of each annotation column are KEGG or ChEBI identifiers, by
#' the parser the enrichment itself uses.
#' @param features The data sets' feature annotations, named by data set.
#' @param omics The omic of each data set, named by data set.
#' @return Per data set a list by database (`kegg`, `reactome`) of `data.frame(column, matching, values)`; NULL for the
#'   other omics.
#' @noRd
integrationIdentifierMatches <- function(features, omics) {
    stats::setNames(lapply(names(features), function(view) {
        if (!isTRUE(omics[[view]] %in% c("metabolomics", "lipidomics"))) return(NULL)
        columns <- setdiff(names(features[[view]]), "feature_id")
        count <- function(type) data.frame(column = columns,
            matching = vapply(columns, function(column) {
                sum(!is.na(integrationEnrichmentParseIdentifier(features[[view]][[column]], type)))
            }, integer(1)),
            values = rep(nrow(features[[view]]), length(columns)), row.names = NULL)
        list(kegg = count("kegg"), reactome = count("chebi"))
    }), names(features))
}

#' KIT-183: the test selector, pre-selected with the test of record for a data set of `n_samples` biological samples.
#' @param id The input's (namespaced) id.
#' @param n_samples The data set's biological samples.
#' @noRd
integrationEnrichmentTestInput <- function(id, n_samples, texts = integrationGuiTexts()) {
    shiny::selectInput(id, texts[["enrich_test"]], choices = stats::setNames(INTEGRATION_ENRICHMENT_TESTS_OFFERED,
        unname(texts[paste0("enrich_test_", INTEGRATION_ENRICHMENT_TESTS_OFFERED)])),
        selected = integrationEnrichmentTestOfRecord(n_samples))
}

#' KIT-183: the sentences beside the test selector: the selected test's note; for a data set with fewer biological
#' samples than the check covered, the few-samples sentence; for a model trained on RUV-corrected values, the RUV note
#' (KIT-184: for the tests that have no design, the pre-ranked and permutation tests; the others have the setting
#' "Adjust for removed RUV factors" and their own sentences with each result).
#' KIT-191: the note and the few-samples sentence of the test and of the data set's kind (lipids: the metabolites').
#' @param test The selected test (one of `INTEGRATION_ENRICHMENT_TESTS_OFFERED`).
#' @param n_samples The data set's biological samples.
#' @param input_matrix The values the model was trained on (`uncorrected` or `ruv_corrected`).
#' @param omic The data set's omic.
#' @param permutations VAL-115 (4): the number of reorderings chosen, named in the permutation test's note.
#' @noRd
integrationEnrichmentTestNotes <- function(test, n_samples, input_matrix, omic, texts = integrationGuiTexts(),
    permutations = INTEGRATION_ENRICHMENT_PERMUTATIONS[[1L]]) {
    if (!isTRUE(test %in% INTEGRATION_ENRICHMENT_TESTS_OFFERED)) return(character())
    kind <- integrationEnrichmentEvidenceKind(omic)
    note <- texts[[paste0("enrich_test_", test, "_note_", kind)]]
    if (identical(test, "permutation")) {
        note <- sprintf(note, format(as.numeric(permutations), big.mark = ",", scientific = FALSE, trim = TRUE))
    }
    c(note,
        if (isTRUE(n_samples < INTEGRATION_ENRICHMENT_CHECKED_SAMPLES))
            sprintf(texts[[paste0("enrich_test_few_samples_", test, "_", kind)]], as.integer(n_samples)),
        if (identical(input_matrix, "ruv_corrected") && !test %in% INTEGRATION_ENRICHMENT_DESIGN_TESTS)
            texts[["enrich_values_ruv_note"]])
}

#' KIT-191 (5.4, D6 (a)): the evidence table beside the selector: the four tests' figures at 12 biological samples for
#' the data set's kind (metabolite and lipid data sets: rows A, B, D, E, C3, I; gene and protein data sets: A, B, D, E,
#' G, H), with, for a lipid data set, the line saying no lipid data were simulated.
#' @param omic The data set's omic.
#' @noRd
integrationEnrichmentEvidenceUi <- function(omic, texts = integrationGuiTexts()) {
    kind <- integrationEnrichmentEvidenceKind(omic)
    tests <- INTEGRATION_ENRICHMENT_TESTS_OFFERED
    header <- shiny::tags$tr(shiny::tags$th(texts[["enrich_evidence_measure"]]),
        lapply(tests, function(test) shiny::tags$th(texts[[paste0("enrich_test_", test)]])))
    rows <- lapply(integrationEnrichmentEvidenceRows(kind), function(measure) {
        label <- if (measure == "E") paste0("enrich_evidence_E_", kind) else paste0("enrich_evidence_", measure)
        shiny::tags$tr(shiny::tags$td(texts[[label]]), lapply(tests, function(test)
            shiny::tags$td(integrationEnrichmentEvidenceValue(kind, test, measure))))
    })
    shiny::div(shiny::h5(sprintf(texts[["enrich_evidence_heading"]], texts[[paste0("enrich_evidence_kind_", kind)]])),
        if (identical(omic, "lipidomics")) shiny::p(shiny::em(texts[["enrich_evidence_lipids"]])),
        shiny::tags$table(class = "table table-condensed table-bordered", shiny::tags$thead(header), shiny::tags$tbody(rows)))
}

#' KIT-433: the reference organism route's result sentences: what matched, was ambiguous, had no match or was set aside,
#' and (once) the warning when fewer than the floor's share resolved.
#' @param route The product's `reference_route`.
#' @noRd
integrationEnrichmentReferenceSentences <- function(route, texts = integrationGuiTexts()) {
    c(sprintf(texts[["enrich_reference"]], as.integer(route$resolved), as.integer(route$features), 100 * route$share,
        as.character(route$name), as.integer(route$ambiguous),
        integrationReferenceNoMatchText(route, texts[["enrich_reference_no_match"]], texts[["enrich_reference_no_match_split"]]),
        as.integer(route$duplicated)),
        if (isTRUE(route$below_floor)) sprintf(texts[["enrich_reference_floor"]], 100 * route$share))
}

#' KIT-429: the sentence on what the database holds of the identifiers sent: STRING's name look-up counts (three states),
#' or, for KEGG and Reactome, the identifiers found in the organism's downloaded pathway table (or "not recorded").
#' @noRd
integrationEnrichmentFoundSentence <- function(value, texts = integrationGuiTexts()) {
    m <- value$mapping_counts
    if (identical(value$database, "string")) {
        lookup <- if (is.null(value$service$identifier_lookup)) list(state = "not_recorded") else value$service$identifier_lookup
        sent <- as.integer(lookup$sent %||% value$service$identifiers)
        return(switch(lookup$state,
            recorded = sprintf(texts[["enrich_string_lookup"]], sent, as.integer(lookup$recognised),
                as.integer(lookup$unrecognised)),
            unavailable = sprintf(texts[["enrich_string_lookup_unavailable"]], sent),
            texts[["enrich_string_lookup_not_recorded"]]))
    }
    if (is.null(m$in_table)) return(texts[["enrich_in_table_not_recorded"]])
    sprintf(texts[["enrich_in_table"]], integrationEnrichmentDatabaseName(value$database), as.integer(m$in_table),
        as.integer(m$mapped), as.integer(m$not_in_table))
}

#' An enrichment's facts in words (KIT-141): what was enriched against which release, the counts, the mapping, the
#' direction and the number of tests. KIT-183: for a correlated test the counts it used and the relative direction;
#' for KEGG and Reactome, whatever the test, the caution and, with the accepted entry, the factor's strength and the
#' RUV note for a model trained on RUV-corrected values.
#' KIT-184 (5.5): for a test that has a design, the label of its form (from the product) and that form's sentences
#' (`integrationEnrichmentAdjustmentSentences()`); the RUV note stays with the pre-ranked and permutation tests.
#' @param value The enrichment product.
#' @param entry The entry accepted on the head (`runIntegrationEnrichment()$entry`), or NULL: the factor-strength
#'   sentence and the sentences that depend on the values the model was trained on are left out.
#' @return A character vector of sentences.
#' @noRd
integrationEnrichmentSummary <- function(value, texts = integrationGuiTexts(), entry = NULL) {
    service <- value$service
    release <- if (identical(value$database, "string")) sprintf("STRING %s", service$version$string_version %||% "?") else
        as.character(service$release)
    r <- value$ranking_counts
    m <- value$mapping_counts
    d <- value$direction
    # AUDIT-KIT-191-impl I04: exactly `test` (a pre-ranked product has `tests`, the count, and no `test`).
    test <- value[["test", exact = TRUE]]
    correlated <- isTRUE(test %in% INTEGRATION_ENRICHMENT_CORRELATED_TESTS)
    permutation <- identical(test, "permutation")
    pathways <- !identical(value$database, "string")
    counts <- value$test_counts
    c(sprintf(texts[["enrich_done"]], value$factor, value$view, integrationEnrichmentDatabaseName(value$database), release),
        sprintf(texts[["enrich_counts"]], as.integer(r$features), as.integer(r$ranked), as.integer(r$too_few_samples),
            as.integer(r$no_variation), as.integer(r$internal_standard)),
        if (is.null(value$reference_route)) sprintf(texts[["enrich_mapping"]], as.integer(m$mapped), as.integer(m$unmapped),
            as.integer(m$duplicated)),
        # KIT-433: the reference organism route's own counts, and the floor warning, once.
        if (!is.null(value$reference_route)) integrationEnrichmentReferenceSentences(value$reference_route, texts),
        integrationEnrichmentFoundSentence(value, texts),
        if (correlated) sprintf(texts[[if (permutation) "enrich_test_counts_permutation" else "enrich_test_counts"]],
            as.integer(counts$universe), as.integer(counts$samples), as.integer(counts$incomplete),
            as.integer(counts$collapsed)),
        if (correlated) paste(sprintf(texts[["enrich_direction_oriented"]], as.character(d$feature_id), as.character(d$view),
            as.integer(d$sign)), texts[["enrich_direction_camera"]]) else
            sprintf(texts[["enrich_direction"]], as.character(d$feature_id), as.character(d$view), as.integer(d$sign)),
        if (as.integer(value$tests) <= 0L) texts[["enrich_none"]] else if (!pathways) {
            publications <- sum(as.character(value$terms$category) %in% "Publications")
            sprintf(texts[["enrich_string_tests"]], format(as.integer(value$tests), big.mark = ",", trim = TRUE),
                format(as.integer(publications), big.mark = ",", trim = TRUE))
        } else sprintf(texts[["enrich_tests"]], as.integer(value$tests)),
        # KIT-191 (5.2 step 8): the permutation test's floor of p-values and of BH.
        if (permutation) integrationEnrichmentPermutationFloorText(value$permutation, as.integer(value$tests), texts),
        # KIT-429: STRING carries the same caution, with its own sentence, in one paragraph.
        if (pathways) texts[["enrich_caution"]] else paste(texts[["enrich_caution"]], texts[["enrich_string_caution"]]),
        if (pathways && !is.null(entry)) {
            strength <- integrationEnrichmentStrengthText(entry, texts)
            if (nzchar(strength)) strength
        },
        if (pathways && isTRUE(test %in% INTEGRATION_ENRICHMENT_DESIGN_TESTS))
            integrationEnrichmentAdjustmentSentences(value, entry, texts),
        if (pathways && !isTRUE(test %in% INTEGRATION_ENRICHMENT_DESIGN_TESTS) &&
            identical(entry$input_matrix, "ruv_corrected")) texts[["enrich_values_ruv_note"]])
}

#' KIT-184 (5.5; VAL-58 (5), (6), VAL-62): the sentences of a result of a test that has a design, by its form. The form
#' is read from the product (`integrationEnrichmentEntryForm()`), the values the model was trained on from the entry.
#' Always the label. With the removed RUV factors in the design: the note for the model's input; the design, the features
#' measured in every run and the share of the factor the removed factors explain beside the share expected by chance; for
#' an approximate set of factors the share of what was removed that lies within them, and no sentence claiming an exact
#' match; the overlap sentence when the adjusted share is at least 0.5; the few-degrees sentence below the smallest
#' count checked; for `camera_floor` its own sentence. Without them (the default) on a model trained on RUV-corrected
#' values: the note of that form.
#' @param value The enrichment product of a test that has a design.
#' @param entry The entry accepted on the head (`input_matrix`), or NULL.
#' @return A character vector of sentences.
#' @noRd
integrationEnrichmentAdjustmentSentences <- function(value, entry = NULL, texts = integrationGuiTexts()) {
    form <- integrationEnrichmentEntryForm(value, texts)
    trained_corrected <- identical(entry$input_matrix, "ruv_corrected")
    if (!form$adjusted) {
        return(c(form$label, if (trained_corrected) texts[["enrich_values_ruv_unadjusted_note"]]))
    }
    detail <- value$design_detail
    q <- form$factors
    n <- as.integer(value$test_counts$samples)
    residual_df <- as.integer(detail$residual_df)
    exact <- identical(as.character(detail$status), "exact")
    percent <- function(x) integrationEnrichmentPercent(100 * as.numeric(x))
    share <- sprintf(texts[["enrich_test_covariates_share"]], percent(detail$factor_r2), percent(q / (n - 1L)))
    design <- sprintf(texts[["enrich_test_covariates_design"]], q, n, residual_df)
    c(form$label,
        if (is.null(entry)) NULL else if (!trained_corrected) sprintf(texts[["enrich_values_adjusted_default_note"]], q) else
            if (exact) sprintf(texts[["enrich_values_ruv_covariates_note"]], q, q, residual_df) else
                sprintf(texts[["enrich_values_ruv_covariates_note_approximate"]], q, residual_df),
        if (!exact) sprintf(texts[["enrich_removed_approximate"]], as.integer(detail$k_declared), percent(detail$share)),
        if (exact) paste(design, sprintf(texts[["enrich_test_covariates_runs"]], as.integer(detail$run_complete),
            as.integer(value$test_counts$universe)), share) else paste(design, share),
        if (isTRUE(integrationEnrichmentAdjustedShare(as.numeric(detail$factor_r2), n, q) >= 0.5))
            texts[["enrich_factor_removed_overlap"]],
        if (isTRUE(as.integer(detail$n_eq) < INTEGRATION_ENRICHMENT_CHECKED_N_EQ)) sprintf(texts[["enrich_test_few_df"]], q,
            residual_df, INTEGRATION_ENRICHMENT_CHECKED_N_EQ - 2L),
        if (identical(value[["test", exact = TRUE]], "camera_floor")) texts[["enrich_floor_covariates_note"]])
}

#' KIT-191 (5.2 steps 7 and 8, corrected by AUDIT-KIT-193 A05): the permutation test's floor. With d reorderings that
#' left the factor unchanged no p-value is below p_min = (1 + d) / (1 + B), printed exactly as a fraction
#' (`integrationEnrichmentFloorFraction()`; AUDIT-KIT-191-impl I01: a decimal rounded to nearest can exceed it); with m
#' terms tested, BH at 5 % calls none unless it calls at least k_min = ceiling(m p_min / 0.05) together (it calls k*
#' terms with p_(k*) <= 0.05 k* / m, and p_(k*) >= p_min), k_min computed in whole numbers as
#' ceiling(20 m (1 + d) / (1 + B)).
#' @param permutation The product's `permutation` (`permutations`, `identity_draws`, `samples`).
#' @param terms The number of terms tested (m).
#' @return `enrich_test_permutation_floor`, or `enrich_test_permutation_floor_none` when p_min > 0.05 (no term can be
#'   called); NULL without terms.
#' @noRd
integrationEnrichmentPermutationFloorText <- function(permutation, terms, texts = integrationGuiTexts()) {
    if (is.null(permutation) || !isTRUE(terms > 0L) || is.na(permutation$identity_draws)) return(NULL)
    reorderings <- as.numeric(permutation$permutations)
    unchanged <- as.numeric(permutation$identity_draws)
    floor_text <- integrationEnrichmentFloorFraction(unchanged, reorderings)
    if (20 * (1 + unchanged) > 1 + reorderings) {
        return(sprintf(texts[["enrich_test_permutation_floor_none"]], as.integer(reorderings),
            as.integer(permutation$samples), floor_text))
    }
    k_min <- integrationEnrichmentFloorMinimum(unchanged, reorderings, terms)
    sprintf(texts[["enrich_test_permutation_floor"]], as.integer(reorderings), as.integer(permutation$samples), floor_text,
        as.integer(terms), k_min)
}
