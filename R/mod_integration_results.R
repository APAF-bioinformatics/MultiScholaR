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

# KIT-063: the integration workflow's Results tab. It shows the standard results of the model the Model tab trained
# last (`workflow_data$integration_model`), read from the model's saved product (`integrationResults`): MOFA2's
# warnings in words, the variance explained, the factors against the groups with the claim limit beside them (KIT-060
# D10), the features with the largest weights, the factors' correlation; and saves them to the project on request
# (`integrationSaveResults`). It opens once a model is trained (the shell's status chain) and follows the latest model:
# a new model, or a new import, shows that model's results or none. Enrichment on the weights is KIT-141.

#' The number boxes of the results' settings (each must be above 0); TRUE where a whole number is needed.
#' @noRd
integrationResultsNumberBoxes <- c(top_features = TRUE, figure_width = FALSE, figure_height = FALSE, figure_dpi = TRUE,
    umap_n_neighbors = TRUE, tsne_perplexity = FALSE, map_seed = TRUE)

#' The Results tab's UI.
#' @param id Module id.
#' @noRd
mod_integration_results_ui <- function(id) {
    ns <- shiny::NS(id)
    texts <- integrationGuiTexts()
    layout <- integrationLayoutTexts()
    spec <- integrationResultsParameterSpec()
    # Every setting keeps its id and stands beside the figure or table it changes.
    settings <- function(names) lapply(names, function(name) shiny::tagList(
        integrationModelSettingsUi(ns, spec[name], texts, exclude = character(), testid = "integration-results-param-",
            note = NULL),
        # A number that cannot be used is refused at its box.
        if (name %in% base::names(integrationResultsNumberBoxes)) shiny::uiOutput(ns(paste0("problem_", name)), role = "alert")))
    details <- function(key, ...) shiny::tags$details(shiny::tags$summary(layout[[key]]), ...)
    sections <- c("limits", "variance", "groups", "top", "concordance", "support", "correlation", "files")
    titles <- c(texts[["limits_heading"]], texts[["variance_heading"]], texts[["association_heading"]],
        texts[["weights_heading"]], texts[["concordance_heading"]], texts[["support_heading"]],
        texts[["correlation_heading"]], layout[["results_files"]])
    anchor <- function(name) ns(paste0("section_", name))
    section <- function(name, look, beside, ...) {
        shiny::tags$section(id = anchor(name), class = "integration-section", tabindex = "-1",
            if (name != "limits") shiny::h4(titles[[match(name, sections)]]),
            if (!is.null(look)) shiny::p(shiny::em(layout[[look]])),
            if (is.null(beside)) shiny::tagList(...) else {
                shiny::fluidRow(shiny::column(3, shiny::div(class = "integration-settings", beside)), shiny::column(9, ...))
            })
    }
    links <- shiny::tags$nav(class = "integration-links", `aria-label` = "Sections of this page",
        layout[["results_links"]], " ", lapply(seq_along(sections), function(i) shiny::tags$a(href = "#",
            onclick = sprintf("var e = document.getElementById('%s'); e.scrollIntoView(); e.focus(); return false;",
                anchor(sections[[i]])), layout[[paste0("link_", sections[[i]])]])))
    map <- function(method, ...) {
        shiny::conditionalPanel(sprintf("input['%s']", ns(paste0("param_", method))), ...)
    }
    shiny::tagList(
        # the page's style rules travel with it (a singleton: in the app they are there once)
        integrationLayoutHead(),
        shiny::h3(texts[["results_heading"]]),
        shiny::p(texts[["results_intro"]]),
        omicActionBarUi(ns, main = testid(shiny::actionButton(ns("save"), texts[["save_button"]], class = "btn-primary",
            icon = shiny::icon("save"), onclick = integrationImportOffScript(ns("save"))), "integration-results-save")),
        # The summary: figures only, and the support check as it is.
        integrationCardUi(ns,
            testid(shiny::uiOutput(ns("results_status"), role = "status"), "integration-results-status"),
            testid(shiny::uiOutput(ns("save_status"), role = "status"), "integration-results-saved"),
            testid(shiny::uiOutput(ns("advisories")), "integration-results-advisories"),
            testid(shiny::uiOutput(ns("summary_intro")), "integration-results-summary-intro"),
            # one column per data set: the scroll bar stays under the table, not at the foot of the card
            shiny::div(style = "overflow-x: auto;", tabindex = "0", role = "region",
                `aria-label` = integrationLayoutTexts()[["results_summary_scroll"]],
                testid(shiny::tableOutput(ns("summary_table")), "integration-results-summary-table")),
            testid(shiny::uiOutput(ns("summary")), "integration-results-summary")),
        shinyjs::hidden(testid(shiny::div(id = ns("body"), links,
            # KIT-239 (INT-28): the limitations of the model, with this model's own numbers.
            section("limits", NULL, NULL,
                testid(shiny::uiOutput(ns("limitations")), "integration-results-limitations")),
            section("variance", "results_look_variance", settings("factors_shown"),
                shiny::p(texts[["variance_intro"]], texts[["variance_not_additive"]]),
                testid(shiny::plotOutput(ns("variance_plot"), height = "420px"), "integration-results-variance-plot"),
                shiny::h5(texts[["variance_total_heading"]]),
                testid(shiny::plotOutput(ns("variance_total_plot"), height = "320px"),
                    "integration-results-variance-total-plot"),
                # KIT-349 (S5): each data set's share of the model.
                testid(shiny::uiOutput(ns("balance_text")), "integration-results-balance"),
                details("results_details_table",
                    testid(shiny::tableOutput(ns("variance_table")), "integration-results-variance-table"))),
            section("groups", "results_look_groups", settings(c("design_covariate", "association_test", "p_adjust_method")),
                testid(shiny::uiOutput(ns("association_intro")), "integration-results-association-intro"),
                testid(shiny::uiOutput(ns("claim")), "integration-results-claim"),
                testid(shiny::plotOutput(ns("factors_plot"), height = "520px"), "integration-results-factors-plot"),
                details("results_details_groups",
                    testid(shiny::tableOutput(ns("association_table")), "integration-results-association-table"),
                    # KIT-443 (PRE-2, VAL-1076): the factors against the declared pairs; empty when no batch is declared.
                    testid(shiny::uiOutput(ns("pairing_intro")), "integration-results-pairing-intro"),
                    testid(shiny::tableOutput(ns("pairing_table")), "integration-results-pairing-table"),
                    shiny::h5(texts[["factor_values_heading"]]),
                    testid(shiny::div(DT::DTOutput(ns("factor_values"))), "integration-results-factor-values"),
                    # KIT-152: the factor pair plot.
                    shiny::h5(texts[["pairs_heading"]]),
                    shiny::p(texts[["pairs_intro"]]),
                    testid(shiny::plotOutput(ns("pairs_plot"), height = "620px"), "integration-results-pairs-plot"))),
            section("top", "results_look_top", shiny::tagList(
                    shiny::selectInput(ns("weights_factor"), texts[["weights_factor"]], choices = character()),
                    shiny::selectInput(ns("weights_view"), texts[["weights_view"]], choices = character()),
                    settings(c("top_features", "weight_scale", "feature_values", "heatmap_scaling"))),
                testid(shiny::uiOutput(ns("weights_intro")), "integration-results-weights-intro"),
                testid(shiny::plotOutput(ns("weights_plot"), height = "420px"), "integration-results-weights-plot"),
                # KIT-152: the top features' values against the factor, and their heatmap (same factor and data set).
                details("results_details_top",
                    shiny::h5(texts[["scatter_heading"]]),
                    testid(shiny::uiOutput(ns("scatter_intro")), "integration-results-scatter-intro"),
                    testid(shiny::plotOutput(ns("scatter_plot"), height = "620px"), "integration-results-scatter-plot"),
                    shiny::h5(texts[["heatmap_heading"]]),
                    testid(shiny::uiOutput(ns("heatmap_intro")), "integration-results-heatmap-intro"),
                    testid(shiny::plotOutput(ns("heatmap_plot"), height = "520px"), "integration-results-heatmap-plot"),
                    testid(shiny::tableOutput(ns("weights_table")), "integration-results-weights-table"))),
            # KIT-349 (S9): protein against RNA, gene by gene.
            section("concordance", NULL, NULL,
                testid(shiny::uiOutput(ns("concordance_text")), "integration-results-concordance-text")),
            # KIT-349 (S1, S2): which factors the data support; KIT-151 (INT-14): agreement across the training seeds.
            section("support", "results_look_support", NULL,
                testid(shiny::uiOutput(ns("support_intro")), "integration-results-support-intro"),
                testid(shiny::tableOutput(ns("support_table")), "integration-results-support-table"),
                details("results_details_seeds",
                    shiny::h5(texts[["stability_heading"]]),
                    testid(shiny::uiOutput(ns("stability_intro")), "integration-results-stability-intro"),
                    testid(shiny::tableOutput(ns("stability_table")), "integration-results-stability-table"))),
            section("correlation", "results_look_correlation", settings(c("umap", "tsne")),
                shiny::p(texts[["correlation_intro"]]),
                testid(shiny::plotOutput(ns("correlation_plot"), height = "380px"), "integration-results-correlation-plot"),
                details("results_details_table",
                    testid(shiny::tableOutput(ns("correlation_table")), "integration-results-correlation-table")),
                # KIT-152: the UMAP and t-SNE maps, when chosen, with their caution.
                shiny::h5(texts[["maps_heading"]]),
                testid(shiny::uiOutput(ns("maps_status")), "integration-results-maps-status"),
                map("umap", settings("umap_n_neighbors")),
                map("tsne", settings("tsne_perplexity")),
                shiny::conditionalPanel(sprintf("input['%s'] || input['%s']", ns("param_umap"), ns("param_tsne")),
                    settings("map_seed")),
                shiny::div(id = ns("umap_box"),
                    testid(shiny::plotOutput(ns("umap_plot"), height = "480px"), "integration-results-umap-plot")),
                shiny::div(id = ns("tsne_box"),
                    testid(shiny::plotOutput(ns("tsne_plot"), height = "480px"), "integration-results-tsne-plot"))),
            section("files", NULL, NULL,
                shiny::p(shiny::em(texts[["results_provisional"]])),
                shiny::fluidRow(lapply(c("figure_format", "figure_width", "figure_height", "figure_dpi"), function(name) {
                    shiny::column(3, shiny::div(class = "integration-settings", settings(name)))
                })))), "integration-results-settings")))
}

#' The Results tab's server (KIT-063).
#' @param id Module id.
#' @param workflow_data The integration bus (`state_manager`, `integration_model`, `integration_results`, `tab_status`).
#' @param paths `project_dirs$integration` (`mofa_tables_dir`, `mofa_plots_dir`, `source_dir`).
#' @param texts `integrationGuiTexts()`.
#' @param parameters The Results parameters (absent ones take `integrationResultsParameterSpec()`'s defaults); KIT-152:
#'   the tab's settings inputs, once drawn, take their place.
#' @return The results shown (`integrationResults`'s value, NULL, or a refusal), as a reactive.
#' @noRd
mod_integration_results_server <- function(id, workflow_data, paths, texts = integrationGuiTexts(), parameters = list()) {
    shiny::moduleServer(id, function(input, output, session) {
        layout <- integrationLayoutTexts()
        saved <- shiny::reactiveValues(display = NULL, error = NULL)
        spec <- integrationResultsParameterSpec()
        # KIT-152: the settings as the inputs give them (an input not yet drawn: the caller's value, else the default).
        # A number box holding a value that cannot be used keeps the last one that could; a sentence at the box says so.
        usable_numbers <- new.env(parent = emptyenv())
        number_problem <- function(name) {
            value <- input[[paste0("param_", name)]]
            if (is.null(value)) return(NULL)
            whole <- integrationResultsNumberBoxes[[name]]
            omicNumberProblem(value, above = 0, whole = whole, at_most = if (whole) .Machine$integer.max)
        }
        setting <- function(name) {
            value <- input[[paste0("param_", name)]]
            if (name %in% names(integrationResultsNumberBoxes) && !is.null(value)) {
                if (is.null(number_problem(name))) usable_numbers[[name]] <- value else value <- usable_numbers[[name]]
            }
            value %||% parameters[[name, exact = TRUE]]
        }
        settings <- shiny::reactive(lapply(stats::setNames(names(spec), names(spec)), setting))
        lapply(names(integrationResultsNumberBoxes), function(name) {
            output[[paste0("problem_", name)]] <- shiny::renderUI({
                problem <- number_problem(name)
                if (is.null(problem)) return(NULL)
                used <- shiny::isolate(setting(name)) %||% spec[[name]]$default
                shiny::div(class = "alert alert-warning",
                    problem, " ", sprintf(layout[["results_number_kept"]], omicNumberWords(used)))
            })
        })
        results <- shiny::reactive({
            model <- workflow_data$integration_model
            manager <- workflow_data$state_manager
            if (is.null(model) || is.null(manager)) return(NULL)
            values <- settings()
            tryCatch({
                chosen_parameters <- integrationModelSettings(values, spec, texts, exclude = character())
                value <- withWorkflowStateScope(manager, function()
                    hydrateSavedWorkflowEntity(manager$.context$store, model$reference)$value)
                # KIT-152 correction: factors picked for an earlier model that this model lacks: all factors, said in words.
                factors <- setdiff(names(value$factors), "biological_sample")
                shown <- chosen_parameters$factors_shown
                reset <- !identical(shown, "all") && !all(shown %in% factors)
                if (reset) chosen_parameters$factors_shown <- "all"
                out <- integrationResults(value, integrationImportedObject(manager), chosen_parameters, texts, manager = manager,
                    model_parameters = model$parameters)
                if (reset) out$settings_note <- sprintf(texts[["factors_shown_reset"]], length(factors))
                out
            }, error = function(error) structure(list(refusal = integrationRefusalText(error, texts)),
                class = "integration_results_refused"))
        })
        known_factors <- shiny::reactiveVal(NULL)
        fresh_model <- FALSE
        usable <- function(value) !is.null(value) && !inherits(value, "integration_results_refused")
        # A new model (or none, after a new import): its results are not saved yet.
        shiny::observeEvent(workflow_data$integration_model, {
            saved$display <- NULL
            saved$error <- NULL
            workflow_data$integration_results <- NULL
            # Audit N3: a new model shows all its factors; a choice made for the earlier one is not carried over.
            fresh_model <<- TRUE
            known_factors(NULL)
            shiny::updateSelectInput(session, "param_factors_shown", selected = "all")
        }, ignoreNULL = FALSE, ignoreInit = TRUE)
        # A box is sent again only when what it offers changed: the value the server holds is one a pick on its way
        # would be overwritten by.
        offered <- new.env(parent = emptyenv())
        offer <- function(id, choices, selected) {
            if (identical(offered[[id]], choices)) return(invisible(NULL))
            offered[[id]] <- choices
            shiny::updateSelectInput(session, id, choices = choices, selected = selected)
        }
        shiny::observe({
            value <- results()
            if (!usable(value)) return()
            pick <- shiny::isolate(chosen(value))
            offer("weights_factor", value$shown, pick$factor)
            offer("weights_view", value$views, pick$view)
            # KIT-152: the factors the settings offer are the model's (filled once per model).
            if (!identical(shiny::isolate(known_factors()), value$factors)) {
                known_factors(value$factors)
                shiny::updateSelectInput(session, "param_factors_shown", choices = stats::setNames(c("all", value$factors),
                    c(texts[["choice_factors_shown_all"]], value$factors)),
                    selected = if (!fresh_model && is.null(value$settings_note)) shiny::isolate(input$param_factors_shown) %||% "all" else "all")
                fresh_model <<- FALSE
            }
        })
        # The factor and data set the weights show: the chosen ones while they are the model's, else the first.
        chosen <- function(value) {
            factor <- input$weights_factor
            view <- input$weights_view
            list(factor = if (!is.null(factor) && factor %in% value$shown) factor else value$shown[[1L]],
                view = if (!is.null(view) && view %in% value$views) view else value$views[[1L]])
        }

        output$results_status <- shiny::renderUI({
            value <- results()
            if (is.null(value)) return(shiny::div(class = "alert alert-info", texts[["results_not_trained"]]))
            if (!usable(value)) {
                return(integrationRefusalUi(sprintf(texts[["results_refused"]], value$refusal$sentence), value$refusal$detail,
                    texts = texts))
            }
            model <- workflow_data$integration_model
            shiny::tagList(integrationStaleModelUi(workflow_data, texts),
                shiny::p(sprintf(texts[["results_model"]], integrationTimeText(model$trained_at))),
                if (!is.null(value$settings_note)) shiny::div(class = "alert alert-info", value$settings_note))
        })
        output$summary_intro <- shiny::renderUI({
            value <- results()
            shiny::req(usable(value))
            shiny::tagList(shiny::h4(texts[["summary_heading"]]), shiny::p(texts[["summary_intro"]]))
        })
        output$summary_table <- shiny::renderTable({
            value <- results()
            shiny::req(usable(value))
            integrationResultsSummaryTable(value, texts)
        }, rownames = FALSE, sanitize.colnames.function = integrationHeadingBreaks)
        output$advisories <- shiny::renderUI({
            value <- results()
            if (!usable(value) || (!length(value$advisories) && !length(value$notes))) return(NULL)
            notes <- lapply(value$advisories, function(advisory) integrationRefusalUi(advisory$sentence, advisory$detail,
                class = "alert alert-warning", texts = texts))
            if (length(value$notes)) notes <- c(notes, list(shiny::div(class = "alert alert-warning",
                sprintf(texts[["few_samples"]], as.integer(value$shared_samples), INTEGRATION_FEW_SAMPLES))))
            shiny::tagList(shiny::h4(texts[["advisories_heading"]]), notes)
        })
        output$limitations <- shiny::renderUI({
            value <- results()
            shiny::req(usable(value))
            shiny::div(class = "alert alert-secondary", shiny::h4(texts[["limits_heading"]]), shiny::p(texts[["limits_lead"]]),
                do.call(shiny::tags$ul, lapply(value$limitations, shiny::tags$li)))
        })
        output$variance_plot <- shiny::renderPlot(alt = paste0("Figure: ", texts[["variance_heading"]], ". The values are in the table below the picture."), {
            value <- results()
            shiny::req(usable(value))
            integrationPlotVariance(value, texts)
        })
        output$variance_table <- shiny::renderTable({
            value <- results()
            shiny::req(usable(value))
            integrationResultsVarianceTable(value, texts)
        }, rownames = FALSE)
        output$variance_total_plot <- shiny::renderPlot(alt = paste0("Figure: ", texts[["variance_total_heading"]], "."), {
            value <- results()
            shiny::req(usable(value))
            integrationPlotVarianceTotal(value, texts)
        })
        output$balance_text <- shiny::renderUI({
            value <- results()
            shiny::req(usable(value))
            if (!is.null(value$balance)) shiny::p(value$balance$sentence)
        })
        output$support_intro <- shiny::renderUI({
            value <- results()
            shiny::req(usable(value))
            shiny::p(integrationSupportText(value, texts))
        })
        output$support_table <- shiny::renderTable({
            value <- results()
            shiny::req(usable(value))
            integrationResultsSupportTable(value, texts)
        }, rownames = FALSE)
        output$concordance_text <- shiny::renderUI({
            value <- results()
            shiny::req(usable(value))
            # KIT-438 (section 8a): where the co- and anti-regulation view is available (option on, both omics with a current
            # differential analysis sharing a comparison) one sentence points to it; elsewhere the sentences as before.
            lines <- integrationCoregulationConcordanceLines(value$concordance, workflow_data$state_manager, texts)
            shiny::tagList(lapply(lines, shiny::p))
        })
        output$stability_intro <- shiny::renderUI({
            value <- results()
            shiny::req(usable(value))
            seeds <- value$seeds
            if (length(seeds) < 2L) return(shiny::p(texts[["stability_single"]]))
            # KIT-240 (VAL-221 (1)): the model shown's rank by final ELBO (when known), and what the table leaves out.
            rank <- value$elbo_rank
            shiny::tagList(
                shiny::p(sprintf(texts[["stability_intro"]], length(seeds), paste(seeds, collapse = ", "), seeds[[1L]])),
                if (!is.null(rank)) shiny::p(sprintf(texts[["stability_elbo_rank"]], as.integer(rank$rank), as.integer(rank$of),
                    integrationElboText(rank$below_best), integrationElboText(rank$range))),
                # r1.5 (VAL-252): the rank's basis.
                if (!is.null(rank)) shiny::p(texts[["stability_elbo_slack"]]),
                shiny::p(texts[["stability_limit"]]),
                # KIT-348 (E4): what the agreement across seeds does and does not show.
                shiny::p(integrationStabilityStatement(value$stability, texts)))
        })
        output$stability_table <- shiny::renderTable({
            value <- results()
            shiny::req(usable(value))
            integrationResultsStabilityTable(value, texts)
        }, rownames = FALSE)
        output$association_intro <- shiny::renderUI({
            value <- results()
            shiny::req(usable(value))
            intro <- switch(value$parameters$association_test, kruskal_wallis = "association_intro_kruskal_wallis",
                permutation = "association_intro_permutation", "association_intro")
            shiny::tagList(shiny::p(sprintf(texts[[intro]], texts[[paste0("padjust_", value$parameters$p_adjust_method)]])),
                shiny::p(texts[["association_adjusted_negative"]]))
        })
        output$pairing_intro <- shiny::renderUI({
            value <- results()
            shiny::req(usable(value), !is.null(value$pairing_association))
            reason <- value$pairing_association$reason[[1L]]
            # UX review G3-34: where the pairing cannot be tested the reason stands alone, without an empty table.
            if (all(value$pairing_association$status == "cannot_test")) {
                return(shiny::tagList(shiny::h4(texts[["pairing_heading"]]), shiny::p(reason)))
            }
            shiny::tagList(shiny::h4(texts[["pairing_heading"]]),
                shiny::p(sprintf(texts[["pairing_intro"]], texts[[paste0("padjust_", value$parameters$p_adjust_method)]])),
                if (!is.na(reason)) shiny::p(reason))
        })
        output$pairing_table <- shiny::renderTable({
            value <- results()
            shiny::req(usable(value), !is.null(value$pairing_association),
                !all(value$pairing_association$status == "cannot_test"))
            integrationResultsPairingTable(value, texts)
        }, rownames = FALSE)
        output$claim <- shiny::renderUI({
            value <- results()
            shiny::req(usable(value))
            lines <- integrationClaimLimitText(value, texts)
            sentences <- if (length(value$claim$group_corrected)) 2L else 1L
            shiny::div(class = "alert alert-secondary", shiny::h5(texts[["claim_heading"]]),
                lapply(lines[seq_len(sentences)], shiny::p), do.call(shiny::tags$ul, lapply(lines[-seq_len(sentences)], shiny::tags$li)))
        })
        output$factors_plot <- shiny::renderPlot(alt = paste0("Figure: ", texts[["association_heading"]], ". The test results are in the table below the picture."), {
            value <- results()
            shiny::req(usable(value))
            integrationPlotFactorsByGroup(value, texts)
        })
        output$association_table <- shiny::renderTable({
            value <- results()
            shiny::req(usable(value))
            integrationResultsAssociationTable(value, texts)
        }, rownames = FALSE)
        output$factor_values <- DT::renderDT({
            value <- results()
            shiny::req(usable(value))
            table <- value$factor_values
            for (name in value$factors) table[[name]] <- round(table[[name]], 3)
            names(table)[1:3] <- unname(texts[c("col_sample", "col_group", "col_views_missing")])
            # Shown in natural order (KO_2 before KO_10); the saved tables are unchanged.
            table <- table[stringr::str_order(table[[1L]], numeric = TRUE), , drop = FALSE]
            DT::datatable(table, rownames = FALSE, selection = "none", options = list(pageLength = 25, scrollX = TRUE))
        })
        output$weights_intro <- shiny::renderUI({
            value <- results()
            shiny::req(usable(value))
            shiny::p(sprintf(texts[["weights_intro"]], value$parameters$top_features))
        })
        output$weights_plot <- shiny::renderPlot(alt = paste0("Figure: ", texts[["weights_heading"]], ". The values are in the table below the picture."), {
            value <- results()
            shiny::req(usable(value))
            pick <- chosen(value)
            integrationPlotWeights(value, pick$factor, pick$view, texts)
        })
        output$weights_table <- shiny::renderTable({
            value <- results()
            shiny::req(usable(value))
            pick <- chosen(value)
            integrationResultsWeightsTable(value, pick$factor, pick$view, texts)
        }, rownames = FALSE)
        output$correlation_plot <- shiny::renderPlot(alt = paste0("Figure: ", texts[["correlation_heading"]], ". The values are in the table below the picture."), {
            value <- results()
            shiny::req(usable(value))
            integrationPlotFactorCorrelation(value, texts)
        })
        output$correlation_table <- shiny::renderTable({
            value <- results()
            shiny::req(usable(value))
            integrationResultsCorrelationTable(value, texts)
        }, rownames = FALSE)
        # KIT-152: the pair plot, the top features' scatter and heatmap, the maps.
        output$pairs_plot <- shiny::renderPlot(alt = paste0("Figure: ", texts[["pairs_heading"]], ". The factor values are in the table above."), {
            value <- results()
            shiny::req(usable(value))
            integrationPlotFactorPairs(value, texts)
        })
        output$scatter_intro <- shiny::renderUI({
            value <- results()
            shiny::req(usable(value))
            scale <- value$value_scales$scale[match(chosen(value)$view, value$value_scales$view)]
            shiny::tagList(shiny::p(sprintf(texts[["scatter_intro"]], value$parameters$top_features)),
                shiny::p(sprintf(texts[["scatter_values"]], texts[[paste0("values_", scale)]])))
        })
        output$scatter_plot <- shiny::renderPlot(alt = paste0("Figure: ", texts[["scatter_heading"]], "."), {
            value <- results()
            shiny::req(usable(value))
            pick <- chosen(value)
            integrationPlotTopFeatureScatter(value, pick$factor, pick$view, texts)
        })
        output$heatmap_intro <- shiny::renderUI({
            value <- results()
            shiny::req(usable(value))
            shiny::p(texts[[paste0("heatmap_intro_", value$parameters$heatmap_scaling)]])
        })
        output$heatmap_plot <- shiny::renderPlot(alt = paste0("Figure: ", texts[["heatmap_heading"]], "."), {
            value <- results()
            shiny::req(usable(value))
            pick <- chosen(value)
            integrationPlotTopFeatureHeatmap(value, pick$factor, pick$view, texts)
        })
        output$maps_status <- shiny::renderUI({
            value <- results()
            shiny::req(usable(value))
            if (!length(value$maps)) return(shiny::div(class = "alert alert-info", texts[["maps_off"]]))
            drawn <- Filter(function(map) is.null(map$refusal), value$maps)
            refusals <- lapply(Filter(function(map) !is.null(map$refusal), value$maps), function(map)
                integrationRefusalUi(map$refusal, texts = texts))
            caution <- if (length(drawn)) shiny::div(class = "alert alert-warning",
                lapply(integrationMapCaution(value, drawn[[1L]]$settings$samples, names(drawn), texts), shiny::p))
            shiny::tagList(unname(refusals), caution)
        })
        map_plot <- function(method) {
            force(method)
            shiny::renderPlot(alt = paste0("Figure: ", texts[["maps_heading"]], ", ", c(umap = "UMAP", tsne = "t-SNE")[[method]], "."), {
                value <- results()
                shiny::req(usable(value), !is.null(value$maps[[method]]$coordinates))
                integrationPlotFactorMap(value, method, texts)
            })
        }
        output$umap_plot <- map_plot("umap")
        output$tsne_plot <- map_plot("tsne")

        # The save, for this tab's button and for the Record tab's, which saves the results before it writes the report.
        # Returns NULL when saved, else list(sentence, detail).
        save_results <- function() {
            saved$error <- NULL
            value <- results()
            model <- workflow_data$integration_model
            manager <- workflow_data$state_manager
            if (!usable(value) || is.null(model) || is.null(manager)) {
                saved$error <- list(sentence = if (!is.null(value$refusal)) value$refusal$sentence else
                    texts[["results_not_trained"]], detail = NULL)
                return(saved$error)
            }
            display <- tryCatch(shiny::withProgress(message = layout[["results_saving"]], value = 0.5,
                integrationSaveResults(manager, model$reference, value, paths, texts)),
                error = function(error) {
                    saved$error <- integrationRefusalText(error, texts)
                    NULL
                })
            if (is.null(display)) return(saved$error)
            saved$display <- c(display, list(saved_at = Sys.time()))
            workflow_data$integration_results <- list(model = model$reference$entity_id, tables_dir = display$tables_dir,
                plots_dir = display$plots_dir, tables = display$tables, figures = display$figures, inputs = display$inputs, saved_at = saved$display$saved_at)
            # UX review G1-23: results of an earlier table are saved, and do not tick the step.
            if (isTRUE(shiny::isolate(workflow_data$integration_model_stale))) return(NULL)
            tab_status <- shiny::isolate(workflow_data$tab_status)
            tab_status$integration_results <- "complete"
            workflow_data$tab_status <- tab_status
            NULL
        }
        shiny::isolate(workflow_data$integration_save_results <- save_results)
        # Where Shiny can end a module's session, the save goes with it.
        if (is.function(session$onDestroy)) {
            session$onDestroy(function() shiny::isolate(workflow_data$integration_save_results <- NULL))
        }
        shiny::observeEvent(input$save, {
            if (workflowPressRefused(session)) return(invisible(NULL))
            save_results()
        })
        output$save_status <- shiny::renderUI({
            if (!is.null(saved$error)) {
                return(integrationRefusalUi(sprintf(texts[["save_refused"]], saved$error$sentence), saved$error$detail,
                    texts = texts))
            }
            display <- saved$display
            if (is.null(display)) return(NULL)
            note <- saveFigurePdfNote(display$figures)
            shiny::div(class = "alert alert-success", sprintf(texts[["save_done"]], integrationTimeText(display$saved_at),
                length(display$tables), display$tables_dir, length(display$figures), display$plots_dir),
                if (!is.null(note)) shiny::p(note))
        })
        # The summary: for each factor shown, its share between the groups and per data set, and the support check.
        output$summary <- shiny::renderUI({
            value <- results()
            if (!usable(value)) return(NULL)
            integrationResultsSummaryUi(value, texts)
        })
        shiny::observe({
            trained <- !is.null(workflow_data$integration_model)
            value <- results()
            shinyjs::toggle("body", condition = trained && usable(value))
            for (method in c("umap", "tsne")) {
                shinyjs::toggle(paste0(method, "_box"),
                    condition = usable(value) && !is.null(value$maps[[method]]$coordinates))
            }
        })
        for (id in c("variance_table", "association_table", "pairing_table", "pairing_intro", "stability_intro",
            "stability_table", "correlation_table", "weights_table", "scatter_intro", "heatmap_intro", "factor_values")) {
            shiny::outputOptions(output, id, suspendWhenHidden = FALSE)
        }
        step_off <- registerOmicAction(session, "save", function() {
            busy <- integrationBusyReason(session)
            if (!is.null(busy)) return(busy)
            value <- results()
            if (is.null(value) || is.null(workflow_data$state_manager)) return(texts[["results_not_trained"]])
            if (!usable(value)) sprintf(texts[["results_refused"]], value$refusal$sentence)
        }, texts[["save_button"]], output)
        page <- shiny::reactive({
            stale <- isTRUE(workflow_data$integration_model_stale)
            state <- if (is.null(workflow_data$integration_model) || stale) "not_ready" else
                if (!is.null(workflow_data$integration_results)) "done" else "ready"
            list(state = state, button = texts[["save_button"]], variant = if (stale) "stale")
        })
        bar <- shiny::reactive({
            now <- page()
            if (!is.null(saved$error)) return(list(state = "refused", text = layout[["bar_refused"]]))
            if (identical(now$variant, "stale")) {
                return(list(state = "attention", text = layout[["results_bar_stale"]], word = "Out of date"))
            }
            list(off = step_off(), state = now$state, text = switch(now$state, ready = layout[["results_bar_ready"]],
                done = layout[["results_bar_done"]]))
        })
        head <- shiny::reactive({
            value <- results()
            if (!usable(value)) return(layout[["results_head_none"]])
            samples <- nrow(value$factor_values)
            if (is.null(value$support) || !isTRUE(value$support$refits > 0L)) {
                return(sprintf(layout[["results_head_unassessed"]], length(value$factors), samples))
            }
            sprintf(layout[["results_head"]], length(value$factors), samples,
                sum(value$support$table$status == "supported"))
        })
        integrationRegisterPage(output, workflow_data, "integration_results", page, bar, head)

        results
    })
}

#' The summary of the factors shown: figures only. For each factor its share of variation between the groups with the
#' adjusted p-value (as the test table gives them, or that it was not tested), its share of each data set, and the
#' support check's own word. No verdict is added.
#' @param value `integrationResults()`'s value.
#' @noRd
integrationResultsSummaryUi <- function(value, texts = integrationGuiTexts()) {
    layout <- integrationLayoutTexts()
    association <- value$association
    at <- match(value$shown, association$factor)
    between <- vapply(at, function(i) {
        if (is.na(i)) return("")
        if (association$status[[i]] != "tested") {
            return(texts[[if (association$status[[i]] == "not_tested") "cell_not_tested" else "cell_cannot_test"]])
        }
        sprintf(layout[["results_line_between"]], sprintf("%.1f", association$r2_percent[[i]]),
            format.pval(association$p_adjusted[[i]], digits = 3))
    }, character(1))
    support <- value$support$table
    supported <- vapply(value$shown, function(factor) {
        status <- support$status[match(factor, support$factor)]
        if (!length(status) || is.na(status)) status <- "not_assessed"
        texts[[paste0("support_status_", status)]]
    }, character(1))
    variance <- integrationResultsVarianceTable(value, texts)
    share <- function(i) paste(sprintf(layout[["results_line_view"]], value$views,
        vapply(value$views, function(view) variance[[view]][[i]], character(1))), collapse = ", ")
    lines <- lapply(seq_along(value$shown), function(i) shiny::tags$li(sprintf(layout[["results_line"]],
        value$shown[[i]], supported[[i]], between[[i]], share(i))))
    table <- cbind(variance, between, supported)
    names(table) <- c(names(variance), layout[["results_col_between"]], layout[["results_col_support"]])
    shiny::tagList(
        if (length(value$shown) < length(value$factors)) shiny::p(sprintf(layout[["results_head_part"]],
            length(value$shown), length(value$factors))),
        shiny::tags$ul(lines),
        shiny::h5(layout[["results_table_heading"]]),
        shiny::div(style = "overflow-x: auto;", shiny::tags$table(class = "table table-condensed table-bordered",
            shiny::tags$thead(shiny::tags$tr(lapply(names(table), function(name) {
                shiny::tags$th(shiny::HTML(integrationHeadingBreaks(name)))
            }))),
            shiny::tags$tbody(lapply(seq_len(nrow(table)), function(i) {
                shiny::tags$tr(lapply(table[i, , drop = FALSE], function(cell) shiny::tags$td(as.character(cell))))
            })))),
        shiny::p(shiny::em(layout[["results_table_help"]])))
}
