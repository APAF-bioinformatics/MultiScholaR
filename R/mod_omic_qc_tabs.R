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

# KIT-104 W5: the four shared QC sub-tabs (kit-101 design 4.6): the intensity filter, the duplicate
# resolution, the internal standards and the finalise. Each renders the lipid sub-tab's markup
# (mod_lipid_qc_{intensity,duplicates,itsd,s4}.R and their helper files at d8f6dde4) with the
# omic's texts, notification ids and settings from `config$qc`, and keeps its inputs, outputs,
# observers and notifications in the lipid order. The computation is the core's
# (func_omics_qc_shared.R, `runWorkflowOmicsQcAction`); a sub-tab holds the numbers it shows, never
# a state object (KIT-075, KIT-082). Every action ignores a click made before its server started
# (`qcClickAfterStart`, KIT-101 F-17 and F-24). Each server's module frame holds only its input,
# output and session, so a test's variables are not masked under testServer. The file:line notes
# below cite the lipid files at d8f6dde4; KIT-104 W5 deleted the two helper files
# (mod_lipid_qc_intensity_server_helpers.R, mod_lipid_qc_duplicates_server_helpers.R).

# ------------------------------------------------------------------------------------------------
# Shared pieces.
# ------------------------------------------------------------------------------------------------

#' The title of the qc tab whose component is `component` (the tabPanel's title).
#' @noRd
omicQcTabTitle <- function(config, component) {
    for (group in config$qc$groups) {
        for (tab in group$tabs) if (identical(tab$component, component)) return(tab$title)
    }
    cli::cli_abort("the qc configuration has no {.val {component}} tab.", class = "omic_gui_config_invalid")
}

#' The QC progress figure's output: a grob or gtable drawn, a ggplot printed (the lipid sub-tabs' `filter_plot`).
#' @noRd
registerOmicQcPlotOutput <- function(output, plot) {
    output$filter_plot <- shiny::renderPlot(alt = "Charts of what remains after each quality control step so far.", {
        drawn <- plot()
        shiny::req(drawn)
        if (inherits(drawn, "grob") || inherits(drawn, "gtable")) {
            grid::grid.draw(drawn)
        } else if (inherits(drawn, "ggplot")) {
            print(drawn)
        }
    })
    invisible(output)
}

#' A figure drawn for the tab, or NULL with the reason logged, as the sub-tabs did.
#' @noRd
omicQcDrawn <- function(figure) {
    tryCatch(figure(), error = function(e) {
        logger::log_warn(paste("Could not generate QC plot:", e$message))
        NULL
    })
}

#' The filtering-progress figure's drawing for a QC step: `config$qc$filtering_figure` with the step's label.
#' @noRd
omicQcDraw <- function(config, omic_type, step_name) {
    function(arguments) {
        do.call(config$qc$filtering_figure, c(arguments, list(step_name = step_name, omics_type = omic_type,
            return_grid = TRUE, overwrite = TRUE)))
    }
}

#' The head state's metadata, refused unless it is of the omic's class.
#' @noRd
omicQcHeadMetadata <- function(workflow_data, config) {
    current <- config$binding$read_metadata(workflow_data$state_manager)
    shiny::req(current)
    class <- config$binding$binding$class
    if (!identical(current$class, class)) stop(sprintf("Current state is not a %s object", class))
    current
}

# ------------------------------------------------------------------------------------------------
# The intensity filter.
# ------------------------------------------------------------------------------------------------

#' KIT-344 (M09): the QC figure's height. Lipidomics and metabolomics (`finalize_per_assay`) draw the 4-row grid of filtering
#' plots, which needs 1200 px; the other omics draw one plot at 600 px.
#' @noRd
omicQcFilterPlotHeight <- function(config) if (isTRUE(config$qc$finalize_per_assay)) "1200px" else "600px"

#' The intensity filter sub-tab's UI (mod_lipid_qc_intensity.R:37-102).
#' @param id Module id (`intensity`).
#' @param config An omic GUI configuration.
#' @noRd
mod_omic_qc_intensity_ui <- function(id, config) {
    ns <- shiny::NS(id)
    texts <- config$qc$texts
    noun <- config$binding$binding$feature_noun
    shiny::tabPanel(omicQcTabTitle(config, "omic_qc_intensity"),
        omicActionBarUi(ns, main = shiny::actionButton(ns("apply_filter"), "Apply Filter", class = "btn-primary"),
            others = list(shiny::actionButton(ns("revert_filter"), "Revert", class = "btn-warning"))),
        shiny::fluidRow(
        shiny::column(4, shiny::wellPanel(
            shiny::h4(texts[["intensity_heading"]]),
            shiny::p(sprintf(paste("Removes %ss that have too few values, or are low in every group. With the default",
                "settings, a %s that is well measured in one group is kept."), noun, noun)),
            shiny::hr(),
            # KIT-217 (VAL-173 (2)): the per-group count of missing values (drafts W-1 to W-5), above the two sliders.
            shiny::h5(texts[["intensity_missing_heading"]]),
            shiny::numericInput(ns("min_values_per_group"), texts[["intensity_min_values_label"]], value = 2, min = 1,
                max = 10, step = 1),
            shiny::helpText("Samples of a group that must have a value (default 2)."),
            shiny::numericInput(ns("min_groups"), texts[["intensity_min_groups_label"]], value = 1, min = 1, max = 10,
                step = 1),
            shiny::helpText("Groups that must reach this number (default 1)."),
            # G4-11: what the two settings mean for this design.
            shiny::tags$p(shiny::tags$strong(shiny::textOutput(ns("intensity_rule_live"), inline = TRUE))),
            # KIT-319 (VAL-596): a display-only note when an assay looks like concentrations (empty otherwise).
            shiny::uiOutput(ns("concentration_hint")),
            shiny::h5(texts[["intensity_low_heading"]]),
            omicSliderWithNumber(shiny::sliderInput(ns("intensity_cutoff_percentile"), "Intensity Cutoff Percentile (%)", min = 1, max = 50,
                value = 1, step = 1)),
            shiny::helpText("Intensities below this percentile are considered 'low' (default: 1%)"),
            omicSliderWithNumber(shiny::sliderInput(ns("proportion_below_cutoff"), "Max Proportion of Samples Below Threshold", min = 0.1,
                max = 1.0, value = 0.5, step = 0.05)),
            shiny::helpText("At least one group must have fewer than this share of its samples below the low cutoff (default 0.5)."),
            shiny::tags$details(shiny::tags$summary("Why these defaults?"), shiny::helpText(texts[["intensity_help"]]),
                shiny::helpText(texts[["intensity_min_values_help"]]), shiny::helpText(texts[["intensity_min_groups_help"]]),
                shiny::helpText(texts[["intensity_proportion_help"]]), shiny::helpText(texts[["intensity_share_help"]])))),
        shiny::column(8, omicQcCardUi(ns,
            shiny::uiOutput(ns("assay_results_tabs")),
            omicQcPlotBox(ns, config),
            details = shiny::verbatimTextOutput(ns("filter_results"))))))
}

#' The intensity filter sub-tab's server (mod_lipid_qc_intensity.R:113-148).
#' @param id Module id.
#' @param workflow_data The workflow bus.
#' @param omic_type,experiment_label The QC tab's omic and label.
#' @param config An omic GUI configuration.
#' @noRd
mod_omic_qc_intensity_server <- function(id, workflow_data, omic_type, experiment_label, config) {
    shiny::moduleServer(id, function(input, output, session) {
        registerOmicQcIntensity(input, output, session, workflow_data, omic_type, config)
    })
}

#' The intensity filter's per-assay result tabs (mod_lipid_qc_intensity_server_helpers.R:1-46).
#' @noRd
omicQcIntensityAssayTabsUi <- function(stats, ns, texts) {
    if (is.null(stats) || nrow(stats) == 0) return(NULL)
    row <- function(label, value) shiny::tags$tr(shiny::tags$td(shiny::strong(label)), shiny::tags$td(value))
    tabs <- lapply(seq_len(nrow(stats)), function(i) {
        shiny::tabPanel(stats$Assay[i], shiny::br(), shiny::tags$table(class = "table table-striped table-condensed",
            # M06: dark text on a light ground in every row, whatever the app theme sets for stripes.
            style = paste("width: auto; color: #212529; background-color: #ffffff;",
                "--bs-table-color: #212529; --bs-table-bg: #ffffff; --bs-table-striped-color: #212529;",
                "--bs-table-striped-bg: #f2f2f2;"), shiny::tags$tbody(
                row(texts[["intensity_original_label"]], stats$Original[i]),
                row("After filtering:", stats$Filtered[i]),
                row("Removed:", stats$Removed[i]),
                row("Percent retained:", paste0(stats$Percent_Retained[i], "%")))))
    })
    do.call(shiny::tabsetPanel, c(list(id = ns("assay_stats_tabs")), tabs))
}

#' The intensity filter's pop-up: the count kept of the total, and with several assays each assay's (M05; draft wording).
#' @param stats The per-assay counts (`Assay`, `Original`, `Filtered`).
#' @noRd
omicQcIntensitySuccessText <- function(stats, texts) {
    text <- sprintf(texts[["intensity_success"]], sum(stats$Filtered), sum(stats$Original))
    if (nrow(stats) < 2L) return(text)
    paste0(text, " (", paste(sprintf("%s: %d of %d", stats$Assay, stats$Filtered, stats$Original), collapse = "; "), ")")
}

#' The intensity filter's results text (mod_lipid_qc_intensity_server_helpers.R:197-223).
#' @noRd
omicQcIntensityText <- function(stats, percentile, proportion, texts, prefix, min_values_per_group = NULL,
    min_groups = NULL) {
    paste(c(texts[["intensity_result_heading"]], "============================================",
        if (!is.null(min_values_per_group)) sprintf("Values required per group: %s", min_values_per_group),
        if (!is.null(min_groups)) sprintf("Groups required: %s", min_groups),
        sprintf("Intensity cutoff percentile: %d%%", percentile),
        sprintf("Max proportion below cutoff: %.2f", proportion),
        "", "Per-Assay Results:",
        paste(vapply(seq_len(nrow(stats)), function(i) {
            sprintf("  %s: %d -> %d (removed %d, %.1f%% retained)", stats$Assay[i], stats$Original[i], stats$Filtered[i],
                stats$Removed[i], stats$Percent_Retained[i])
        }, character(1)), collapse = "\n"),
        "", sprintf(texts[["intensity_total"]], sum(stats$Original), sum(stats$Filtered), sum(stats$Removed)),
        "", "Step saved: intensity filter."), collapse = "\n")
}

#' The missing-value rule of the intensity filter for this design, in words (G4-11): the groups counted, and what the
#' two settings ask of a feature, as `omicsIntensityFilterGroupsPass()` decides it. Empty without a design or with a
#' setting the filter would refuse.
#' @param labels Group labels, one per sample. @param noun The feature in words.
#' @param min_values_per_group,min_groups The settings.
#' @return One string.
#' @noRd
omicQcIntensityRuleText <- function(labels, noun, min_values_per_group, min_groups) {
    groups <- omicsIntensityFilterCountedGroups(labels)
    sizes <- table(groups[!is.na(groups)])
    m <- omicsIntensityFilterWholeNumber(min_values_per_group)
    g <- omicsIntensityFilterWholeNumber(min_groups)
    if (!length(sizes) || is.na(m) || m < 1L || is.na(g) || g < 1L || g > length(sizes)) return("")
    design <- paste(names(sizes), as.integer(sizes), collapse = ", ")
    needed <- if (length(unique(sizes)) == 1L) sprintf("at least %d of the %d samples", min(m, sizes[[1L]]), sizes[[1L]]) else
        sprintf("at least %d samples (every sample, in a group with fewer)", m)
    sprintf(paste("With your design (%s): a %s is kept only if %s of %s have a value. It must also pass the low intensity",
        "rule below."), design, noun, needed, if (g == 1L) "one group" else sprintf("each of at least %d groups", g))
}

# KIT-319 (VAL-596, VAL-601, VAL-603): the concentration hint. Frozen before its test request, not calibrated on real
# exports (no fixture can set them): LC-MS peak areas are large (thousands and above) over a wide range; calibrated
# concentrations in small units are small over a wide range. A log-transformed table is small over a narrow range and is
# not flagged; peak areas normalised before import (ratios, fractions of total signal) are small over a wide range and
# are flagged (known false positive); concentrations in large units are not flagged (known miss). Absence of the hint says
# nothing. An assay larger than the row cap is judged on its first rows in saved order.
CONCENTRATION_HINT_MEDIAN <- 100
CONCENTRATION_HINT_RATIO <- 100
CONCENTRATION_HINT_ROW_CAP <- 5000L
CONCENTRATION_HINT_MAX_BYTES <- 67108864 # the reader's own ceiling, 64 MiB: a wider page is not read (assumption 9)
CONCENTRATION_HINT_MIN_VALUES <- 30L
CONCENTRATION_HINT_MIN_FEATURES <- 5L

#' Whether one assay's values look like concentrations rather than peak areas (KIT-319): over the finite, positive
#' values, the median is below `CONCENTRATION_HINT_MEDIAN` and the ratio of the 95th to the 5th percentile is above
#' `CONCENTRATION_HINT_RATIO`. Zeros and missing values are not values; with fewer than 30 values or 5 features holding
#' one, there is no hint.
#' @param values The assay's sample columns (features in rows), a matrix or data frame of numbers.
#' @return `list(looks_like_concentrations, median, ratio, n_values)`.
#' @noRd
omicsConcentrationHint <- function(values) {
    values <- as.matrix(values)
    present <- is.finite(values) & values > 0
    n_values <- sum(present)
    if (n_values < CONCENTRATION_HINT_MIN_VALUES || sum(rowSums(present) > 0) < CONCENTRATION_HINT_MIN_FEATURES) {
        return(list(looks_like_concentrations = FALSE, median = NA_real_, ratio = NA_real_, n_values = n_values))
    }
    shown <- values[present]
    edges <- stats::quantile(shown, probs = c(0.05, 0.95), names = FALSE)
    middle <- stats::median(shown)
    ratio <- edges[[2L]] / edges[[1L]]
    list(looks_like_concentrations = middle < CONCENTRATION_HINT_MEDIAN && ratio > CONCENTRATION_HINT_RATIO,
        median = middle, ratio = ratio, n_values = n_values)
}

#' The names of the head state's assays that look like concentrations (KIT-319). Per assay it reads only the design's
#' sample columns and at most `CONCENTRATION_HINT_ROW_CAP` rows (the first, in saved order) through
#' `readSavedWorkflowTable`, keeps the statistic and releases the rows before it returns; no worker request, no product,
#' no state write. On any error it logs and returns NULL (no hint); the tab and Apply do not depend on it.
#' An assay whose page (rows read x design samples x 8 bytes) would pass the reader's 64 MiB ceiling is not read: it is
#' logged and gets no note (about 1,700 samples at 5,000 features).
#' @param config An omic GUI configuration.
#' @param manager The session's state owner.
#' @param max_bytes The page ceiling in bytes.
#' @return A character vector (possibly empty), or NULL when there is no hint to give.
#' @noRd
omicQcConcentrationHints <- function(config, manager, max_bytes = CONCENTRATION_HINT_MAX_BYTES) {
    binding <- config$binding$binding
    if (!inherits(manager, "DIAStateAdapter")) return(NULL)
    tryCatch({
        meta <- config$binding$read_metadata(manager)
        if (is.null(meta) || !identical(meta$class, binding$class)) return(NULL)
        id_column <- meta$slots[[binding$id_slot]]
        design_samples <- as.character(meta$design_matrix[[meta$slots$sample_id]])
        withWorkflowStateScope(manager, function() {
            store <- manager$.context$store
            tables <- readWorkflowStateMetadata(manager, meta$reference)$data$components[[binding$data_slot]]
            flagged <- vapply(names(tables), function(assay) {
                scope <- newWorkflowTableReadScope(store, tables[[assay]], reader = "duckdb")
                on.exit(releaseWorkflowTableReadScope(scope), add = TRUE)
                prototype <- readSavedWorkflowTablePrototype(scope)
                numeric_columns <- names(prototype)[vapply(prototype, is.numeric, logical(1))]
                samples <- omicsIntensityFilterSampleColumns(names(prototype), numeric_columns, design_samples,
                    id_column, assay)
                if (!scope$metadata$rows) return(FALSE)
                rows <- min(scope$metadata$rows, CONCENTRATION_HINT_ROW_CAP)
                if (rows * length(samples) * 8 > max_bytes) {
                    logger::log_info(paste("Concentration hint skipped for assay", assay, ": its first", rows, "rows of",
                        length(samples), "samples pass the", max_bytes, "byte ceiling"))
                    return(FALSE)
                }
                page <- readSavedWorkflowTable(store, scope$reference, samples, offset = 0L,
                    limit = rows, max_rows = CONCENTRATION_HINT_ROW_CAP,
                    max_columns = length(samples), scope = scope)
                hint <- omicsConcentrationHint(page$data)
                page <- NULL
                isTRUE(hint$looks_like_concentrations)
            }, logical(1))
            names(tables)[flagged]
        })
    }, error = function(e) {
        logger::log_error(paste("Concentration hint not shown:", conditionMessage(e)))
        NULL
    })
}

#' The hint's note above the two sliders (DRAFT wording, VAL-41; the owner's wording, KIT-319): a muted paragraph naming the flagged
#' assays, or NULL. It states the observation and the filter's rule and does not assert the table holds concentrations.
#' @noRd
omicQcConcentrationHintUi <- function(assays, percentile) {
    if (!length(assays)) return(NULL)
    shiny::p(class = "text-muted", sprintf(paste("The values in %s are mostly small, over a wide range. The intensity",
        "filter's cutoff is a percentile of this table's own values (currently %s%%), so a compound that is low in every",
        "group is removed, even if it is well measured. Check the filter's result before you continue. You can lower",
        "the percentile, or raise the share of samples allowed below it; a compound that is below the cutoff in every",
        "sample is removed at any share, and only a lower percentile keeps it."), paste(assays, collapse = ", "), percentile))
}

#' The step's figure, hidden until there is one, so that no empty box stands on the page.
#' @noRd
omicQcPlotBox <- function(ns, config) {
    shiny::div(id = ns("plot_box"), style = "display: none;", shinyjqui::jqui_resizable(
        shiny::plotOutput(ns("filter_plot"), height = omicQcFilterPlotHeight(config), width = "100%")))
}

#' @noRd
omicQcShowPlot <- function(plot) shiny::observe(shinyjs::toggle(id = "plot_box", condition = !is.null(plot())))

#' The group of each design sample as the intensity filter counts it (`omicsFilterGroupLabels()`): the sample type
#' decides, not a group's name, once the design declares one. NULL without a design.
#' @noRd
omicQcFilterLabels <- function(workflow_data, config) {
    tryCatch({
        meta <- omicQcHeadMetadata(workflow_data, config)
        omicsFilterGroupLabels(meta$design_matrix, meta$slots$group_id,
            as.character(meta$design_matrix[[meta$slots$sample_id]]), meta$slots$sample_id)
    }, error = function(e) NULL)
}

#' Why the filter would refuse the two number boxes (the check the press itself makes), and the box concerned.
#' @return `list(problem, box)`, both NULL when the entries can be used or cannot be checked.
#' @noRd
omicQcIntensityBoxProblem <- function(workflow_data, config, min_values_per_group, min_groups) {
    workflow_data$state_update_trigger
    labels <- omicQcFilterLabels(workflow_data, config)
    if (is.null(labels) || is.null(min_values_per_group) || is.null(min_groups)) return(list())
    tryCatch({
        omicsIntensityFilterCountSettings(labels, min_values_per_group, min_groups)
        list()
    }, error = function(e) {
        problem <- conditionMessage(e)
        key <- if (startsWith(problem, "Values required")) "intensity_min_values_label" else
            if (startsWith(problem, "Groups required")) "intensity_min_groups_label"
        list(problem = problem, box = if (!is.null(key)) config$qc$texts[[key]])
    })
}

#' The settings of an intensity filter run, in one line.
#' @noRd
omicQcIntensitySettingsLine <- function(percentile, proportion, min_values_per_group, min_groups) {
    sprintf(paste("Settings: values required per group %s; groups required %s; intensity cutoff percentile %s %%;",
        "max proportion of samples below the cutoff %.2f."), min_values_per_group, min_groups, percentile, proportion)
}

#' A text output that sits under "Details" is rendered while that is closed.
#' @noRd
omicQcKeepHidden <- function(output, name) {
    tryCatch(shiny::outputOptions(output, name, suspendWhenHidden = FALSE), error = function(e) NULL)
}

#' The card's line after a Revert: where the table is now.
#' @noRd
omicQcUndoneLine <- function(workflow_data) {
    history <- tryCatch(as.character(unlist(workflow_data$state_manager$getHistory())), error = function(e) character(0))
    head <- if (length(history)) history[[length(history)]] else ""
    title <- tryCatch(qcUndoStepTitle(head), error = function(e) NA_character_)
    paste("The table is now at:", if (isTRUE(!is.na(title))) title else omicQcStepLabel(head))
}

#' What a sub-tab says after a Revert or Undo took its step away, from whichever tab it was pressed. Set from the
#' undo's own announcement, after the tab has let go of its values, and shown only while the history stays as that undo
#' left it (`omicQcUndone()`).
#' @param tab The sub-tab as `omicQcStateTabs()` names it.
#' @return A `reactiveVal`.
#' @noRd
registerOmicQcUndone <- function(workflow_data, tab) {
    undone <- shiny::reactiveVal(NULL)
    shiny::observeEvent(workflow_data$analysis_undone, {
        if (tab %in% workflow_data$analysis_undone$qc) {
            undone(list(line = omicQcUndoneLine(workflow_data),
                history = tryCatch(as.character(unlist(workflow_data$state_manager$getHistory())), error = function(e) NULL)))
        }
    }, ignoreInit = TRUE, priority = -1)
    shiny::observeEvent(workflow_data$analysis_restart, undone(NULL), ignoreInit = TRUE)
    undone
}

#' The undone line, when it still holds, or NULL.
#' @noRd
omicQcUndone <- function(undone, history) {
    if (identical(undone$history, history)) undone$line
}

#' The intensity filter sub-tab inside its module session: Apply (the declared filter through the core's QC action,
#' its counts, text and figure) and Revert, then the outputs (mod_lipid_qc_intensity_server_helpers.R:126-271).
#' @noRd
registerOmicQcIntensity <- function(input, output, session, workflow_data, omic_type, config) {
    output$filter_results <- shiny::renderText("")
    binding <- config$binding$binding
    texts <- config$qc$texts
    working <- config$qc$notification_ids[["intensity"]]
    stats <- shiny::reactiveVal(NULL)
    plot <- shiny::reactiveVal(NULL)
    used <- shiny::reactiveVal(NULL) # the settings of the run shown
    undone <- registerOmicQcUndone(workflow_data, "intensity")
    title <- omicQcTabTitle(config, "omic_qc_intensity")
    state_name <- paste0(binding$prefix, "_intensity_filtered")
    history <- omicQcHistory(session, workflow_data, omic_type)
    done <- shiny::reactive(state_name %in% history())
    running <- shiny::reactive(identical(omicQcBusyReason(session, "intensity_filter", binding$prefix),
        "This step is already running."))
    record <- omicQcFailureRecorder(session, workflow_data, omic_type, title)
    failure <- shiny::reactive(omicQcFailureOf(omicQcShared(session, omic_type, "failed")(), title, history()))
    apply_off <- registerOmicAction(session, "apply_filter", function() {
        reason <- omicQcBusyReason(session, "intensity_filter", binding$prefix) %||% omicQcHeadReason(workflow_data, config)
        if (!is.null(reason)) return(reason)
        at <- match(state_name, history())
        if (!is.na(at)) return(omicQcAlreadyDoneText(length(history()) - at + 1L))
        omicQcIntensityBoxProblem(workflow_data, config, input$min_values_per_group, input$min_groups)$problem
    }, "Apply Filter", output)
    gone <- shiny::reactive(identical(omicQcEmptyOf(omicQcShared(session, omic_type, "empty")(), history()), title))
    output$bar_status <- shiny::renderUI({
        if (gone()) return(omicQcEmptyBar(title))
        ready <- !running() && !done() && is.null(failure()) && !is.null(workflow_data$state_manager)
        if (ready && !is.null(omicQcIntensityBoxProblem(workflow_data, config, input$min_values_per_group,
            input$min_groups)$problem)) {
            # the button is off: the bar names what to correct and no press; a normalised session has its own reason
            return(omicBarStatusUi("not_ready",
                if (is.null(omicQcHeadReason(workflow_data, config))) "Correct the number."))
        }
        omicQcBarStatus(title, running(), done(), "Check the settings, then press Apply Filter.",
            !is.null(workflow_data$state_manager), !is.null(failure()), apply_off())
    })
    output$card <- shiny::renderUI({
        if (running()) return(omicQcCardHead(sprintf("Running %s. Please wait...", title)))
        if (!is.null(failure())) return(omicQcFailedHead(title, failure()))
        if (gone()) return(omicQcEmptyHead(title, binding$feature_noun))
        table <- stats()
        if (done() && !is.null(table)) {
            return(omicQcCardHead(omicQcKeptLine(title, table, binding$feature_noun, used()$samples),
                c(used()$settings, used()$pooled)))
        }
        if (done()) {
            return(omicQcCardHead(sprintf("%s done", title),
                "The counts are shown after a run in this session. The report lists the settings."))
        }
        line <- omicQcUndone(undone(), history())
        if (!is.null(line)) {
            return(omicQcCardHead(if (is.null(apply_off())) "Undone. Press Apply Filter to run this step again." else "Undone", line))
        }
        omicQcCardHead("No result yet", if (is.null(apply_off())) "Check the settings on the left, then press Apply Filter.")
    })
    omicQcShowPlot(plot)

    # KIT-319: keyed on the head state's reference; it runs again after Apply or Revert (`stats` changes) or a head
    # change elsewhere (`state_update_trigger`), not when a slider moves; an unchanged reference is not read again.
    seen <- new.env(parent = emptyenv())
    output$concentration_hint <- shiny::renderUI({
        stats()
        workflow_data$state_update_trigger # a head change made in another tab
        manager <- workflow_data$state_manager
        reference <- getWorkflowStateReference(manager)
        if (is.null(reference) || !identical(reference, seen$reference)) {
            seen$assays <- omicQcConcentrationHints(config, manager)
            seen$reference <- reference
        }
        omicQcConcentrationHintUi(seen$assays, input$intensity_cutoff_percentile %||% 1L)
    })

    output$intensity_rule_live <- shiny::renderText({
        workflow_data$state_update_trigger
        omicQcIntensityRuleText(omicQcFilterLabels(workflow_data, config), binding$feature_noun, input$min_values_per_group, input$min_groups)
    })

    apply_after_start <- qcClickAfterStart(input, "apply_filter")
    shiny::observeEvent(input$apply_filter, {
        if (!apply_after_start()) return(invisible(NULL))
        shiny::req(workflow_data$state_manager)
        # A filter pressed while Finalize QC draws its figure would change the table its summary counts.
        if (omicQcFinalising(session, binding$prefix)) return(workflowShowRefusal(workflowPressRefusalText("Finalise QC step")))
        if (workflowPressRefused(session, own = "intensity_filter")) return(invisible(NULL))
        if (omicQcFilterAlreadyDone(binding, workflow_data$state_manager, paste0(binding$prefix, "_intensity_filtered"))) {
            return(invisible(NULL))
        }
        shiny::showNotification(texts[["intensity_working"]], id = working, duration = NULL)
        record(NULL)
        tryCatch({
            # KIT-075: the counts come from the declaration's result and the figure from the committed state read for
            # this action (or the worker's metrics); no object outlives the observer.
            n_samples <- nrow(omicQcHeadMetadata(workflow_data, config)$design_matrix)
            # KIT-194: no QC step on a normalised table (7.2).
            assertOmicQcHeadNotNormalised(binding, workflow_data$state_manager)
            percentile <- input$intensity_cutoff_percentile
            proportion <- input$proportion_below_cutoff
            # KIT-217: the per-group count's two settings (the inputs always hold a value in the app; 2 and 1 otherwise).
            min_values_per_group <- input$min_values_per_group %||% 2L
            min_groups_required <- input$min_groups %||% 1L
            logger::log_info(paste("Applying", binding$feature_noun, "intensity filter: percentile =", percentile,
                ", proportion =", proportion, ", values required per group =", min_values_per_group,
                ", groups required =", min_groups_required))
            deliver <- function(result, figure) {
                table <- omicsQcCountsTable(result$value$counts)
                stats(table)
                if (sum(table$Filtered) == 0) omicQcRecordEmpty(session, workflow_data, omic_type, title)
                plot(omicQcDrawn(figure))
                pooled <- omicsPooledNoteLine(shiny::isolate(workflow_data$design_matrix)) # VAL-1253
                used(list(samples = n_samples, pooled = trimws(pooled), settings = omicQcIntensitySettingsLine(percentile,
                    proportion, min_values_per_group, min_groups_required)))
                output$filter_results <- shiny::renderText(paste0(omicQcIntensityText(table, percentile, proportion, texts,
                    binding$prefix, min_values_per_group, min_groups_required), if (nzchar(pooled)) "\n\n", pooled))
                omicQcKeepHidden(output, "filter_results")
                noun <- binding$feature_noun
                logger::log_info(paste(paste0(toupper(substr(noun, 1L, 1L)), substring(noun, 2L)),
                    "intensity filter applied: removed", sum(table$Removed), paste0(noun, "s")))
                shiny::removeNotification(working)
                shiny::showNotification(omicQcIntensitySuccessText(table, texts), type = "message")
            }
            runWorkflowOmicsQcAction(binding, workflow_data, omicsIntensityFilterStep(binding, percentile, proportion,
                min_values_per_group = min_values_per_group, min_groups = min_groups_required,
                protected_features = qcBusControls(workflow_data)), # KIT-312: the design tab's supplied controls
                deliver, omicQcDraw(config, omic_type, "2_Intensity_Filtered"),
                failed = function(error) {
                    record(conditionMessage(error))
                    omicQcManagedFailed(error, working, texts[["intensity_error"]])
                })
        }, error = function(e) {
            record(e$message)
            message <- paste(texts[["intensity_error"]], e$message)
            logger::log_error(message)
            shiny::showNotification(message, type = "error", duration = 15)
            shiny::removeNotification(working)
        })
    })

    registerOmicQcRevertObserver(input, output, "revert_filter", workflow_data, "filter_results", function() {
        stats(NULL)
        plot(NULL)
        used(NULL)
    }, paste("Reverted", binding$feature_noun, "intensity filter to"))
    dropOmicQcOnRestart(workflow_data, output, "intensity", list(stats, plot, used), "filter_results") # G3-01, G1-07

    output$assay_results_tabs <- shiny::renderUI(omicQcIntensityAssayTabsUi(stats(), session$ns, texts))
    registerOmicQcPlotOutput(output, plot)
    invisible(NULL)
}

# ------------------------------------------------------------------------------------------------
# The duplicate resolution.
# ------------------------------------------------------------------------------------------------

#' The duplicate resolution sub-tab's UI (mod_lipid_qc_duplicates.R:38-95).
#' @param id Module id (`duplicates`).
#' @param config An omic GUI configuration.
#' @noRd
mod_omic_qc_duplicates_ui <- function(id, config) {
    ns <- shiny::NS(id)
    noun <- config$binding$binding$feature_noun
    capital <- paste0(toupper(substr(noun, 1L, 1L)), substring(noun, 2L))
    shiny::tabPanel(omicQcTabTitle(config, "omic_qc_duplicates"),
        # Detect is filled before a search, Resolve after one that found something.
        omicActionBarUi(ns, main = shiny::actionButton(ns("detect_duplicates"), "Detect Duplicates", class = "btn-info"),
            others = list(shiny::actionButton(ns("resolve_duplicates"), "Resolve Duplicates", class = "btn-primary"),
                shiny::actionButton(ns("revert_duplicates"), "Revert", class = "btn-warning")), slots = TRUE),
        shiny::fluidRow(
        shiny::column(4, shiny::wellPanel(
            # KIT-341: the heading names the omic's feature.
            shiny::h4(if (identical(config$binding$binding$omic_type, "transcriptomics")) {
                sprintf("Duplicate %s Resolution", capital)
            } else "Duplicate Feature Resolution"),
            shiny::p(sprintf("Keeps one row for each %s ID that occurs more than once.", noun)),
            shiny::tags$details(shiny::tags$summary("Why these defaults?"), shiny::helpText(config$qc$texts[["duplicates_help"]])),
            shiny::hr(),
            shiny::h5("Detection Summary"),
            shiny::uiOutput(ns("duplicate_summary")))),
        shiny::column(8, omicQcCardUi(ns,
            shiny::uiOutput(ns("duplicate_tables")),
            omicQcPlotBox(ns, config),
            details = shiny::verbatimTextOutput(ns("resolution_results"))))))
}

#' The duplicate resolution sub-tab's server (mod_lipid_qc_duplicates.R:124-134).
#' @inheritParams mod_omic_qc_intensity_server
#' @noRd
mod_omic_qc_duplicates_server <- function(id, workflow_data, omic_type, experiment_label, config) {
    shiny::moduleServer(id, function(input, output, session) {
        registerOmicQcDuplicates(input, output, session, workflow_data, omic_type, config)
    })
}

#' Whether this omic's Finalize QC is still drawing its figure.
#' @noRd
omicQcFinalising <- function(session, prefix) {
    if (is.null(session)) return(FALSE)
    # read so that a bar or card that asks is drawn again when the flag or the running step changes
    tryCatch(omicQcShared(session, prefix, "finalising_tick")(), error = function(e) NULL)
    isTRUE(session$userData[[paste0(prefix, "_finalising")]]) &&
        !is.null(tryCatch(workflowSessionRunningStep(session),
            error = function(e) shiny::isolate(workflowSessionRunningStep(session))))
}

#' Sets the flag `omicQcFinalising()` reads, and tells what reads it.
#' @noRd
omicQcSetFinalising <- function(session, prefix, value) {
    session$userData[[paste0(prefix, "_finalising")]] <- value
    # the finish may arrive after the module has ended, and must still go on
    tryCatch({
        tick <- omicQcShared(session, prefix, "finalising_tick")
        tick((shiny::isolate(tick()) %||% 0L) + 1L)
    }, error = function(e) NULL)
}

#' A managed QC action's failure (the step has reported it): the working notice removed; a refusal of KIT-194's QC guard
#' made when the queued action started (A02, B03) is shown with the step's error prefix, as its handler shows one at the
#' press.
#' @noRd
omicQcManagedFailed <- function(error, working, prefix) {
    shiny::removeNotification(working)
    if (inherits(error, "omic_qc_input_normalised")) {
        message <- paste(prefix, conditionMessage(error))
        logger::log_error(message)
        shiny::showNotification(message, type = "error", duration = 15)
    }
    invisible(NULL)
}

#' The output id of an assay's duplicate table.
#' @noRd
omicQcDuplicateTableId <- function(assay) paste0("dup_table_", gsub("[^a-zA-Z0-9]", "_", assay))

#' The detection summary (mod_lipid_qc_duplicates_server_helpers.R:110-133).
#' @noRd
omicQcDuplicateSummaryUi <- function(duplicates, noun = "feature") {
    if (is.null(duplicates)) {
        return(shiny::p(shiny::icon("info-circle"), sprintf(" Click 'Detect Duplicates' to scan for duplicate %ss.", noun),
            style = "color: #666;"))
    }
    items <- lapply(names(duplicates), function(assay) {
        count <- if (is.null(duplicates[[assay]])) 0 else nrow(duplicates[[assay]])
        shiny::tags$li(shiny::icon(if (count == 0) "check-circle" else "exclamation-triangle",
            style = paste("color:", if (count == 0) "green" else "orange")), sprintf(" %s: %d duplicate IDs", assay, count))
    })
    shiny::tags$ul(items, style = "list-style: none; padding-left: 0;")
}

#' The per-assay duplicate tables' tabs (mod_lipid_qc_duplicates_server_helpers.R:11-39).
#' @noRd
omicQcDuplicateTablesUi <- function(duplicates, ns, texts) {
    if (is.null(duplicates)) return(NULL)
    found <- names(duplicates)[vapply(duplicates, function(table) !is.null(table) && nrow(table) > 0, logical(1))]
    if (length(found) == 0) {
        return(shiny::wellPanel(shiny::icon("check-circle", style = "color: green; font-size: 24px;"),
            shiny::h5("No duplicates found in any assay!"), shiny::p(texts[["duplicates_none"]])))
    }
    tabs <- lapply(found, function(assay) {
        shiny::tabPanel(assay, shiny::br(), DT::DTOutput(ns(omicQcDuplicateTableId(assay))))
    })
    do.call(shiny::tabsetPanel, c(list(id = ns("dup_tables_tabs")), tabs))
}

#' Which row of a repeated ID is kept.
#' @noRd
omicQcDuplicateRule <- function(prefix) {
    if (identical(prefix, "trx")) "the row with the highest mean count across the design's samples (the first of equal rows)" else
        "the row measured in the most design samples (a missing value or 0 is not measured), then the highest average of its measured values"
}

#' The duplicate resolution's results text (mod_lipid_qc_duplicates_server_helpers.R:278-300).
#' @noRd
omicQcDuplicatesText <- function(resolved, prefix) {
    removed <- sum(vapply(resolved, function(stat) stat$removed, numeric(1)))
    paste("Duplicate Resolution Complete", "==============================",
        paste("Rule:", omicQcDuplicateRule(prefix)),
        "", "Per-Assay Results:",
        paste(vapply(names(resolved), function(assay) {
            stat <- resolved[[assay]]
            sprintf("  %s: %d -> %d rows (removed %d duplicates)", assay, stat$original, stat$resolved, stat$removed)
        }, character(1)), collapse = "\n"),
        "", sprintf("Total duplicate rows removed: %d", removed),
        "", "Step saved: duplicates resolved.", sep = "\n")
}

#' The duplicate resolution sub-tab inside its module session: Detect (the core's detection on the id column), the
#' summary and tables, Resolve (the declared resolution through the core's QC action), Revert and the figure
#' (mod_lipid_qc_duplicates_server_helpers.R:552-642).
#' @noRd
registerOmicQcDuplicates <- function(input, output, session, workflow_data, omic_type, config) {
    output$resolution_results <- shiny::renderText("")
    binding <- config$binding$binding
    texts <- config$qc$texts
    working <- config$qc$notification_ids[["duplicates"]]
    duplicates <- shiny::reactiveVal(NULL)
    resolved <- shiny::reactiveVal(NULL)
    plot <- shiny::reactiveVal(NULL)
    undone <- registerOmicQcUndone(workflow_data, "duplicates")
    title <- omicQcTabTitle(config, "omic_qc_duplicates")
    history <- omicQcHistory(session, workflow_data, omic_type)
    done <- shiny::reactive(paste0(binding$prefix, "_duplicates_resolved") %in% history())
    running <- shiny::reactive(identical(omicQcBusyReason(session, "duplicate", binding$prefix),
        "This step is already running."))
    record <- omicQcFailureRecorder(session, workflow_data, omic_type, title)
    failure <- shiny::reactive(omicQcFailureOf(omicQcShared(session, omic_type, "failed")(), title, history()))
    searched <- omicQcShared(session, omic_type, "duplicates")
    resolve_off <- registerOmicAction(session, "resolve_duplicates", function()
        omicQcBusyReason(session, "duplicate", binding$prefix) %||% omicQcHeadReason(workflow_data, config),
        "Resolve Duplicates", output)
    registerOmicAction(session, "detect_duplicates", function()
        if (is.null(workflow_data$state_manager)) "The design is not saved yet.", "Detect Duplicates", output)
    shiny::observe({
        found <- duplicates()
        total <- if (!is.null(found)) sum(vapply(found, function(x) if (is.null(x)) 0L else nrow(x), integer(1)))
        shinyjs::toggleClass(id = "detect_duplicates-slot", class = "omic-main", condition = is.null(found) && !done())
        shinyjs::toggleClass(id = "resolve_duplicates-slot", class = "omic-main", condition = isTRUE(total > 0))
    })
    found <- shiny::reactive(omicQcDuplicatesFound(searched(), history()))
    output$bar_status <- shiny::renderUI(omicQcBarStatus(title, running(), done(),
        if (is.null(found())) "Press Detect Duplicates to look first. Resolve Duplicates changes nothing if no ID occurs twice."
            else paste(found(), "Press Resolve Duplicates."),
        !is.null(workflow_data$state_manager), !is.null(failure()), resolve_off()))
    output$card <- shiny::renderUI({
        if (running()) return(omicQcCardHead(sprintf("Running %s. Please wait...", title)))
        if (!is.null(failure())) return(omicQcFailedHead(title, failure()))
        stats <- resolved()
        if (done() && !is.null(stats)) {
            table <- data.frame(Assay = names(stats), Original = vapply(stats, function(x) x$original, numeric(1)),
                Filtered = vapply(stats, function(x) x$resolved, numeric(1)),
                Removed = vapply(stats, function(x) x$removed, numeric(1)))
            return(omicQcCardHead(omicQcKeptLine(title, table, paste(binding$feature_noun, "row")),
                paste0("Rule: ", omicQcDuplicateRule(binding$prefix), ".")))
        }
        if (done()) return(omicQcCardHead(sprintf("%s done", title), "The counts are shown after a run in this session."))
        line <- omicQcUndone(undone(), history())
        if (!is.null(line)) return(omicQcCardHead("Undone. Press Detect Duplicates to look again.", line))
        if (!is.null(found())) return(omicQcCardHead(found(), "Press Resolve Duplicates."))
        found <- duplicates()
        if (!is.null(found) && !sum(vapply(found, function(x) if (is.null(x)) 0L else nrow(x), integer(1)))) {
            return(omicQcCardHead(sprintf("All %s IDs are unique. Nothing to resolve.", binding$feature_noun)))
        }
        omicQcCardHead("No result yet", "Press Detect Duplicates above.")
    })
    omicQcShowPlot(plot)

    # KIT-101 F-24: Detect is display-only, and a click made before the start is not run either.
    detect_after_start <- qcClickAfterStart(input, "detect_duplicates")
    shiny::observeEvent(input$detect_duplicates, {
        if (!detect_after_start()) return(invisible(NULL))
        shiny::req(workflow_data$state_manager)
        tryCatch({
            # KIT-082: the finder reads the id column and nothing else.
            found <- detectWorkflowOmicsDuplicates(binding, workflow_data$state_manager)
            logger::log_info(paste("Detected", found$total, "duplicate feature IDs across assays"))
            duplicates(found$duplicates)
            undone(NULL)
            searched(list(total = as.integer(found$total),
                history = tryCatch(as.character(unlist(workflow_data$state_manager$getHistory())), error = function(e) NULL)))
            shiny::showNotification(sprintf("Detection complete: %d duplicate IDs found", found$total),
                type = if (found$total > 0) "warning" else "message")
        }, error = function(e) {
            message <- paste("Error detecting duplicates:", e$message)
            logger::log_error(message)
            shiny::showNotification(message, type = "error")
        })
    })

    # KIT-344 (M13): after Resolve the tables are cleared, but the summary says what was done, not "click Detect".
    output$duplicate_summary <- shiny::renderUI(if (is.null(duplicates()) && !is.null(resolved())) {
        removed <- sum(vapply(resolved(), function(stat) stat$removed, numeric(1)))
        shiny::p(shiny::icon("check-circle", style = "color: green"),
            sprintf(" Duplicates resolved: %d duplicate rows removed.", removed))
    } else omicQcDuplicateSummaryUi(duplicates(), binding$feature_noun))
    output$duplicate_tables <- shiny::renderUI(omicQcDuplicateTablesUi(duplicates(), session$ns, texts))
    shiny::observe({
        found <- duplicates()
        shiny::req(found)
        lapply(names(found), function(assay) {
            table <- found[[assay]]
            if (is.null(table) || nrow(table) == 0) return(NULL)
            output[[omicQcDuplicateTableId(assay)]] <- DT::renderDT(DT::datatable(table,
                options = list(pageLength = 10, scrollX = TRUE, dom = "frtip"), rownames = FALSE,
                class = "compact stripe"))
            NULL
        })
    })

    resolve_after_start <- qcClickAfterStart(input, "resolve_duplicates") # KIT-101 F-24
    shiny::observeEvent(input$resolve_duplicates, {
        if (!resolve_after_start()) return(invisible(NULL))
        if (workflowPressRefused(session, own = "duplicate")) return(invisible(NULL))
        shiny::req(workflow_data$state_manager)
        shiny::showNotification(sprintf("Resolving duplicate %ss...", binding$feature_noun), id = working, duration = NULL)
        record(NULL)
        tryCatch({
            # KIT-075: the assay names from the state's metadata; the result carries the state's reference.
            assays <- omicQcHeadMetadata(workflow_data, config)$assay_names
            # KIT-194: no QC step on a normalised table (7.2).
            assertOmicQcHeadNotNormalised(binding, workflow_data$state_manager)
            deliver <- function(result, figure) {
                stats <- omicsDuplicateResolutionStats(result$value, assays)
                resolved(stats)
                plot(omicQcDrawn(figure))
                output$resolution_results <- shiny::renderText(omicQcDuplicatesText(stats, binding$prefix))
                omicQcKeepHidden(output, "resolution_results")
                duplicates(NULL)
                removed <- sum(vapply(stats, function(stat) stat$removed, numeric(1)))
                logger::log_info(paste("Resolved duplicates: removed", removed, "rows"))
                shiny::removeNotification(working)
                shiny::showNotification(sprintf("Duplicates resolved: %d rows removed", removed), type = "message")
            }
            runWorkflowOmicsQcAction(binding, workflow_data, omicsDuplicateResolutionStep(binding), deliver,
                omicQcDraw(config, omic_type, "3_Duplicates_Resolved"),
                failed = function(error) {
                    record(conditionMessage(error))
                    omicQcManagedFailed(error, working, "Error resolving duplicates:")
                })
        }, error = function(e) {
            record(e$message)
            message <- paste("Error resolving duplicates:", e$message)
            logger::log_error(message)
            shiny::showNotification(message, type = "error", duration = 15)
            shiny::removeNotification(working)
        })
    })

    registerOmicQcRevertObserver(input, output, "revert_duplicates", workflow_data, "resolution_results", function() {
        resolved(NULL)
        duplicates(NULL)
        plot(NULL)
        searched(NULL)
    }, "Reverted duplicate resolution to")
    dropOmicQcOnRestart(workflow_data, output, "duplicates", list(resolved, duplicates, plot, searched),
        "resolution_results") # G3-01, G1-07

    registerOmicQcPlotOutput(output, plot)
    invisible(NULL)
}

# ------------------------------------------------------------------------------------------------
# The internal standards.
# ------------------------------------------------------------------------------------------------

#' The internal standards sub-tab's UI (mod_lipid_qc_itsd.R:37-80).
#' @param id Module id (`itsd`).
#' @param config An omic GUI configuration.
#' @noRd
mod_omic_qc_itsd_ui <- function(id, config) {
    ns <- shiny::NS(id)
    shiny::tabPanel(omicQcTabTitle(config, "omic_qc_itsd"),
        omicActionBarUi(ns, main = shiny::actionButton(ns("analyze_is"), "Analyse Internal Standards", class = "btn-primary")),
        shiny::fluidRow(
        shiny::column(4, shiny::wellPanel(
            shiny::h4("Internal Standard QC"),
            shiny::p(paste("Visualise internal standard (IS) performance across samples. Good IS should have low CV",
                "and consistent intensities.")),
            shiny::hr(),
            shiny::textInput(ns("is_pattern"), "Names of your internal standards", value = "",
                placeholder = "e.g., ^IS_|_d[0-9]+$|ISTD"),
            shiny::helpText("Text that their names share, for example SPLASH. Leave empty to use the pattern set at import.",
                "This tab only shows them; it changes no data."),
            shiny::tags$details(shiny::tags$summary("Details"), shiny::helpText(config$qc$texts[["itsd_pattern_help"]])),
            shiny::hr(),
            shiny::h5("Internal Standards Found"),
            shiny::uiOutput(ns("is_summary")))),
        shiny::column(8, omicQcCardUi(ns,
            shiny::verbatimTextOutput(ns("is_results")),
            shiny::uiOutput(ns("is_viz_tabs"))))))
}

#' The internal standards sub-tab's server (mod_lipid_qc_itsd.R:210-430).
#' @inheritParams mod_omic_qc_intensity_server
#' @noRd
mod_omic_qc_itsd_server <- function(id, workflow_data, omic_type, experiment_label, config) {
    shiny::moduleServer(id, function(input, output, session) {
        registerOmicQcItsd(input, output, session, workflow_data, config)
    })
}

#' The detection summary per assay with its median CV (mod_lipid_qc_itsd.R:82-122).
#' @noRd
omicQcItsdSummaryUi <- function(metrics) {
    if (is.null(metrics)) {
        return(shiny::p(shiny::icon("info-circle"), " Click 'Analyse' to detect internal standards.",
            style = "color: #666;"))
    }
    by_assay <- split(metrics, metrics$assay)
    items <- lapply(names(by_assay), function(assay) {
        median_cv <- stats::median(by_assay[[assay]]$cv, na.rm = TRUE)
        color <- if (median_cv <= 15) "green" else if (median_cv <= 30) "orange" else "red"
        icon <- if (median_cv <= 15) "check-circle" else if (median_cv <= 30) "exclamation-circle" else "times-circle"
        shiny::tags$li(shiny::icon(icon, style = paste("color:", color)),
            sprintf(" %s: %d IS (median CV: %.1f%%)", assay, nrow(by_assay[[assay]]), median_cv))
    })
    shiny::tagList(shiny::tags$ul(items, style = "list-style: none; padding-left: 0;"), shiny::hr(),
        shiny::tags$small(shiny::icon("info-circle"), " CV < 15%: Good | 15-30%: Acceptable | > 30%: Review",
            style = "color: #666;"))
}

#' The CV and intensity figures' tabs (mod_lipid_qc_itsd.R:124-153).
#' @noRd
omicQcItsdTabsUi <- function(metrics, ns) {
    if (is.null(metrics)) return(NULL)
    tabs <- list(
        shiny::tabPanel("CV Distribution", shiny::br(),
            shinyjqui::jqui_resizable(shiny::plotOutput(ns("cv_plot"), height = "500px"))),
        shiny::tabPanel("Intensity Trends", shiny::br(),
            shinyjqui::jqui_resizable(shiny::plotOutput(ns("intensity_plot"), height = "500px"))))
    do.call(shiny::tabsetPanel, c(list(id = ns("is_viz_tabset")), tabs))
}

#' The internal standards sub-tab inside its module session: Analyze (the core's analysis on the rows it can use),
#' the summary, the figures' tabs and the two figures.
#' @noRd
registerOmicQcItsd <- function(input, output, session, workflow_data, config) {
    output$is_results <- shiny::renderText("")
    binding <- config$binding$binding
    working <- config$qc$notification_ids[["itsd"]]
    metrics <- shiny::reactiveVal(NULL)
    long <- shiny::reactiveVal(NULL)
    none_found <- shiny::reactiveVal(FALSE)
    dropOmicQcOnRestart(workflow_data, output, "itsd", list(metrics, long), "is_results") # G1-07
    title <- omicQcTabTitle(config, "omic_qc_itsd")
    registerOmicAction(session, "analyze_is", function()
        if (is.null(workflow_data$state_manager)) "The design is not saved yet.", "Analyse Internal Standards", output)
    output$bar_status <- shiny::renderUI(omicQcBarStatus(title, FALSE, !is.null(metrics()),
        "An optional check. It changes no data.", !is.null(workflow_data$state_manager)))
    output$card <- shiny::renderUI({
        found <- metrics()
        if (is.null(found)) return(if (none_found()) omicQcCardHead("No internal standards found", "What was searched is said below.") else
            omicQcCardHead(title, "Press Analyse Internal Standards to look at them."))
        omicQcCardHead(sprintf("%d internal standards found", nrow(found)))
    })

    # KIT-101 F-24: Analyze is display-only, and a click made before the start is not run either.
    analyze_after_start <- qcClickAfterStart(input, "analyze_is")
    shiny::observeEvent(input$analyze_is, {
        if (!analyze_after_start()) return(invisible(NULL))
        shiny::req(workflow_data$state_manager)
        shiny::showNotification("Analysing internal standards...", id = working, duration = NULL)
        tryCatch({
            # KIT-082: only the rows the kernel can use are read; the tab keeps the metrics and the long table.
            found <- analyzeWorkflowOmicsItsd(binding, workflow_data$state_manager, input$is_pattern, config$qc$itsd)
            none_found(FALSE)
            metrics(found$metrics)
            # With no intensities to read the figure is cleared (metab's handling; lipid's kept the previous one).
            long(found$long_data)
            output$is_results <- shiny::renderText(found$result_text)
            logger::log_info(paste("IS analysis complete:", found$total, "standards found"))
            shiny::removeNotification(working)
            shiny::showNotification(sprintf("Found %d internal standards", found$total), type = "message")
        }, omics_itsd_none_found = function(e) {
            # G3-29: none found is not an error; the text stays, and no earlier search is left on the page.
            none_found(TRUE)
            metrics(NULL)
            long(NULL)
            text <- conditionMessage(e)
            output$is_results <- shiny::renderText(text)
            logger::log_info(text)
            shiny::removeNotification(working)
        }, error = function(e) {
            metrics(NULL)
            long(NULL)
            output$is_results <- shiny::renderText("")
            message <- paste("Error analysing internal standards:", e$message)
            logger::log_error(message)
            shiny::showNotification(message, type = "error", duration = 10)
            shiny::removeNotification(working)
        })
    })

    output$is_summary <- shiny::renderUI(omicQcItsdSummaryUi(metrics()))
    output$is_viz_tabs <- shiny::renderUI(omicQcItsdTabsUi(metrics(), session$ns))
    output$cv_plot <- shiny::renderPlot(alt = "Chart of the coefficient of variation of each internal standard.", {
        shown <- metrics()
        shiny::req(shown)
        omicsItsdCvPlot(shown)
    })
    output$intensity_plot <- shiny::renderPlot(
        alt = "Chart of the intensity of each internal standard in each sample.", {
        shown <- long()
        shiny::req(shown)
        omicsItsdIntensityPlot(shown)
    })
    invisible(NULL)
}

# ------------------------------------------------------------------------------------------------
# The finalise.
# ------------------------------------------------------------------------------------------------

#' The finalise sub-tab's UI (mod_lipid_qc_s4.R:39-93): the per-assay statistics only with `finalize_per_assay`.
#' @param id Module id (`s4_finalize`).
#' @param config An omic GUI configuration.
#' @noRd
mod_omic_qc_finalize_ui <- function(id, config) {
    ns <- shiny::NS(id)
    shiny::tabPanel(omicQcTabTitle(config, "omic_qc_finalize"),
        omicActionBarUi(ns, main = shiny::actionButton(ns("finalize_qc"), "Finalise QC", class = "btn-success",
            icon = shiny::icon("check"))),
        omicQcCardUi(ns, details = shiny::verbatimTextOutput(ns("finalize_results"))),
        shiny::br(),
        shiny::fluidRow(
            shiny::column(6, shiny::wellPanel(
                shiny::h4("QC Processing Summary"),
                shiny::p(paste("Review the QC processing steps before finalising. To undo the last step, press 'Undo last step'",
                    "under the history.")),
                shiny::hr(),
                shiny::h5("Processing History"),
                shiny::uiOutput(ns("state_history")),
                shiny::actionButton(ns("undo_last"), "Undo last step", class = "btn-warning", icon = shiny::icon("undo")))),
            shiny::column(6,
                shiny::wellPanel(shiny::h4("Current Data Summary"), shiny::hr(), shiny::uiOutput(ns("data_summary"))),
                if (isTRUE(config$qc$finalize_per_assay)) shiny::wellPanel(shiny::h4("Per-Assay Statistics"),
                    shiny::hr(), DT::DTOutput(ns("assay_stats_table"))))),
        shiny::fluidRow(shiny::column(12, omicQcPlotBox(ns, config))))
}

#' The finalise sub-tab's server (mod_lipid_qc_s4.R:597-656).
#' @inheritParams mod_omic_qc_intensity_server
#' @noRd
mod_omic_qc_finalize_server <- function(id, workflow_data, omic_type, experiment_label, config) {
    shiny::moduleServer(id, function(input, output, session) {
        output$finalize_results <- shiny::renderText("") # no turning circle before the first press
        plot <- registerOmicQcFinalize(input, output, workflow_data, omic_type, config)
        registerOmicQcRevertObserver(input, output, "undo_last", workflow_data, "finalize_results",
            function() plot(NULL), "Undid the last quality-control step to", "Undo last step")
    })
}

#' The step names of the processing history in plain words; a name not listed is shown as it is.
#' @noRd
omicQcStepLabel <- function(names) {
    labels <- c("^initial$" = "Data imported", "_raw_data_s4$" = "Data imported and design saved",
        "_intensity_filtered$" = "Intensity filter applied", "_expression_filtered$" = "Expression filter applied",
        "_duplicates_resolved$" = "Duplicates resolved", "_qc_complete$" = "Quality control finished",
        "_samples_removed$" = "Samples removed (your choice)", "_itsd_norm$" = "Internal standard step done",
        "_log2$" = "Log2 transformation done", "_normalized$" = "Between-sample normalisation done",
        "_ruv_corrected$" = "RUV step done", "_correlation_filtered$" = "Correlation filter applied",
        "_norm_complete$" = "Normalisation finished (correlation filter skipped)", "_ruvs$" = "Between-sample normalisation done",
        "_reset$" = "Normalisation reset")
    vapply(names, function(name) {
        hit <- vapply(names(labels), function(pattern) grepl(pattern, name), logical(1))
        if (any(hit)) unname(labels[[which(hit)[[1L]]]]) else name
    }, character(1), USE.NAMES = FALSE)
}

#' The processing history, the head marked (mod_lipid_qc_s4.R:95-123).
#' @noRd
omicQcStateHistoryUi <- function(history) {
    if (length(history) == 0) {
        return(shiny::p(shiny::icon("info-circle"), " No processing history available.", style = "color: #666;"))
    }
    items <- lapply(seq_along(history), function(i) {
        current <- i == length(history)
        shiny::tags$li(shiny::icon(if (current) "arrow-right" else "check",
            style = paste("color:", if (current) "blue" else "green")),
            shiny::tags$span(sprintf(" %d. %s", i, omicQcStepLabel(history[i])), style = if (current) "font-weight: bold;" else ""),
            if (current) shiny::tags$span(" (current)", style = "font-weight: bold;") else NULL)
    })
    shiny::tags$ol(items, style = "list-style: none; padding-left: 0;")
}

#' The processing history's output (mod_lipid_qc_s4.R:125-145).
#' @noRd
registerOmicQcStateHistory <- function(output, workflow_data, session = shiny::getDefaultReactiveDomain()) {
    read <- function() {
        manager <- shiny::isolate(workflow_data$state_manager)
        tryCatch(as.character(unlist(manager$getHistory())), error = function(e) character(0))
    }
    # The history lives in the state owner, which is not reactive: it is read again every second and drawn on a change.
    history <- if (is.null(session)) read else shiny::reactivePoll(1000, session, read, read)
    output$state_history <- shiny::renderUI({
        shiny::req(workflow_data$state_manager)
        # A step or a Revert changes the head: the list is read again at once, not at the next poll.
        workflow_data$state_update_trigger
        workflow_data$tab_status
        history()
        omicQcStateHistoryUi(read())
    })
    invisible(output)
}

#' The features retained: unique ids per assay, counted from the store on a shell read (KIT-082).
#' @noRd
omicQcFeatureTotal <- function(shell, binding) {
    assays <- methods::slot(shell, binding$data_slot)
    id_column <- methods::slot(shell, binding$id_slot)
    sum(attr(shell, "feature_counts") %||% vapply(assays, function(assay) {
        if (id_column %in% names(assay)) length(unique(assay[[id_column]])) else nrow(assay)
    }, numeric(1)))
}

#' The data summary from the head's shell, with the per-assay counts (mod_lipid_qc_s4.R:147-213).
#' @noRd
omicQcDataSummaryUi <- function(shell, config) {
    binding <- config$binding$binding
    texts <- config$qc$texts
    if (is.null(shell) || !inherits(shell, binding$class)) {
        return(shiny::p(shiny::icon("exclamation-triangle", style = "color: orange;"),
            " No data available yet."))
    }
    assays <- methods::slot(shell, binding$data_slot)
    design <- shell@design_matrix
    # KIT-214 (E-8): the design's samples of the first assay, not its numeric columns.
    samples <- if (length(assays) > 0) omicsDesignSampleColumnsOf(names(assays[[1]]), design[[shell@sample_id]],
        methods::slot(shell, binding$id_slot)) else character(0)
    groups <- if (nrow(design) > 0 && shell@group_id %in% names(design)) omicsGroupCountText(design, shell@group_id) else NA
    row <- function(label, value) shiny::tags$tr(shiny::tags$td(shiny::strong(label)), shiny::tags$td(value))
    shiny::tagList(shiny::tags$table(class = "table table-condensed", style = "margin-bottom: 0;", shiny::tags$tbody(
        row("Number of Assays:", length(assays)),
        row(texts[["finalize_total_label"]], format(omicQcFeatureTotal(shell, binding), big.mark = ",")),
        row("Number of Samples:", length(samples)),
        row("Experimental Groups:", if (!is.na(groups)) groups else "N/A"),
        row(texts[["finalize_id_label"]], methods::slot(shell, binding$id_slot)),
        row("Sample ID Column:", shell@sample_id))))
}

#' The one-table data summary from the head's metadata: the stored row count and the design; no table is read
#' (trx's `registerTrxQcSummaryOutput`, mod_trx_qc_filter.R:192-207 at d8f6dde4).
#' @noRd
omicQcMetadataSummaryUi <- function(meta, config) {
    binding <- config$binding$binding
    texts <- config$qc$texts
    if (is.null(meta) || !identical(meta$class, binding$class)) {
        return(shiny::p(shiny::icon("exclamation-triangle", style = "color: orange;"),
            " No data available yet."))
    }
    row <- function(label, value) shiny::tags$tr(shiny::tags$td(shiny::strong(label)), shiny::tags$td(value))
    design <- meta$design_matrix
    shiny::tags$table(class = "table table-condensed", style = "margin-bottom: 0;", shiny::tags$tbody(
        row(texts[["finalize_total_label"]], format(sum(meta$assay_rows), big.mark = ",")),
        row("Number of Samples:", nrow(design)),
        row("Experimental Groups:", omicsGroupCountText(design, meta$slots$group_id)),
        row(texts[["finalize_id_label"]], meta$slots[[binding$id_slot]]),
        row("Sample ID Column:", meta$slots$sample_id)))
}

#' The per-assay statistics: features, samples and missingness, counted from the store (mod_lipid_qc_s4.R:238-286).
#' @return A data frame, or NULL with no state of the omic's class.
#' @noRd
omicQcAssayStatsFrame <- function(shell, config) {
    binding <- config$binding$binding
    if (is.null(shell) || !inherits(shell, binding$class)) return(NULL)
    assays <- methods::slot(shell, binding$data_slot)
    id_column <- methods::slot(shell, binding$id_slot)
    # KIT-214 (E-8): Samples counts the design's samples; the missingness reads those that hold numbers.
    design_samples <- shell@design_matrix[[shell@sample_id]]
    table <- data.frame(Assay = names(assays), Features = attr(shell, "feature_counts") %||% sapply(assays, function(a) {
        if (id_column %in% names(a)) length(unique(a[[id_column]])) else nrow(a)
    }), Samples = sapply(assays, function(a) length(omicsDesignSampleColumnsOf(names(a), design_samples, id_column))),
        stringsAsFactors = FALSE)
    names(table)[[2L]] <- config$qc$texts[["finalize_count_column"]]
    table$Missingness <- attr(shell, "missing_percent") %||% sapply(assays, function(a) {
        columns <- omicsDesignNumericColumnsOf(a, design_samples, id_column)
        if (length(columns) == 0) return(NA)
        missing <- sum(vapply(columns, function(column) sum(is.na(a[[column]]) | a[[column]] == 0), numeric(1)))
        round((missing / (nrow(a) * length(columns))) * 100, 1)
    })
    table
}

#' The finalise's data summary outputs: from the shell with the per-assay table (`finalize_per_assay`), or from the
#' metadata alone (mod_lipid_qc_s4.R:215-309; trx's mod_trx_qc_filter.R:192-207).
#' @param output The finalise sub-tab's output.
#' @param workflow_data The workflow bus.
#' @param config An omic GUI configuration.
#' @noRd
registerOmicQcFinalizeSummary <- function(output, workflow_data, config) {
    binding <- config$binding$binding
    if (!isTRUE(config$qc$finalize_per_assay)) {
        output$data_summary <- shiny::renderUI({
            shiny::req(workflow_data$state_manager)
            workflow_data$tab_status # M01: read again once the QC is finalised, and at every head change
            workflow_data$state_update_trigger
            meta <- tryCatch(config$binding$read_metadata(workflow_data$state_manager), error = function(e) NULL)
            omicQcMetadataSummaryUi(meta, config)
        })
        return(invisible(output))
    }
    output$data_summary <- shiny::renderUI({
        shiny::req(workflow_data$state_manager)
        workflow_data$tab_status # M01: read again once the QC is finalised, and at every head change
        workflow_data$state_update_trigger
        # KIT-082: the design, column names and id column; no assay table.
        shell <- tryCatch(readWorkflowOmicsShell(binding, workflow_data$state_manager, measures = "features"),
            error = function(e) NULL)
        omicQcDataSummaryUi(shell, config)
    })
    output$assay_stats_table <- DT::renderDT({
        shiny::req(workflow_data$state_manager)
        workflow_data$tab_status # M01
        workflow_data$state_update_trigger
        # KIT-082: counted a page at a time from the store.
        shell <- tryCatch(readWorkflowOmicsShell(binding, workflow_data$state_manager, measures = c("features", "missing")),
            error = function(e) NULL)
        table <- omicQcAssayStatsFrame(shell, config)
        if (is.null(table)) return(NULL)
        DT::datatable(table, options = list(dom = "t", paging = FALSE, ordering = FALSE), rownames = FALSE,
            class = "compact stripe")
    })
    invisible(output)
}

#' The finalise's results text (mod_lipid_qc_s4.R:311-337; trx's `trxQcFinalizeText` has no assay count).
#' @param total The features retained.
#' @param n_assays The number of assays, or NULL for an omic with one table.
#' @param history The owner's history after the commit.
#' @param config An omic GUI configuration.
#' @noRd
omicQcFinalizeText <- function(total, n_assays, history, config, omic_type = NULL) {
    titles <- qcStepTitles(omic_type %||% "")
    applied <- unname(titles[names(titles) %in% history & grepl("Filter", titles, fixed = TRUE)])
    paste(c("QC Finalisation Complete", "========================", "",
        sprintf(config$qc$texts[["finalize_total"]], total),
        if (!is.null(n_assays)) sprintf("Number of assays: %d", n_assays),
        sprintf("Processing steps completed: %d", length(history)), "", "Processing History:",
        paste(sprintf("  %d. %s", seq_along(history), omicQcStepLabel(history)), collapse = "\n"), "",
        "Step saved: quality control finished.", "",
        if (length(titles)) c(paste0("Filters applied: ", if (length(applied)) paste(applied, collapse = ", ") else "none", "."),
            qcNotAppliedSentence(history, omic_type), ""),
        "You can now proceed to the Normalisation tab."), collapse = "\n")
}

#' The QC tab completed: `quality_control` complete, and with `finalize_opens_norm` a disabled or locked normalisation
#' tab pending (lipid's `completeLipidQcS4TabStatus`; metab sets QC only, D3).
#' @noRd
completeOmicQcTabStatus <- function(workflow_data, opens_norm) {
    status <- workflow_data$tab_status
    status[["quality_control"]] <- "complete"
    if (isTRUE(opens_norm) && "normalization" %in% names(status) && status[["normalization"]] %in% c("disabled", "locked")) {
        status[["normalization"]] <- "pending"
    }
    workflow_data$tab_status <- status
    invisible(status)
}

#' The QC progress figure at the finalise, from the state (in process) or the worker's metrics; NULL when it cannot
#' be drawn (mod_lipid_qc_s4.R:445-470).
#' @noRd
omicQcTrackingFigure <- function(state, omic_type, plot, config, metrics = NULL) {
    figure <- tryCatch(config$qc$filtering_figure(theObject = state, step_name = "4_QC_Complete", omics_type = omic_type,
        return_grid = TRUE, overwrite = TRUE, metrics = metrics), error = function(e) NULL)
    plot(figure)
    invisible(figure)
}

#' The finalise's success: the results text (in a frame that holds no state, KIT-075), the log and the notification.
#' @noRd
reportOmicQcFinalizeSuccess <- function(text, output, config) {
    output$finalize_results <- shiny::renderText(text)
    logger::log_info(paste(config$shell$label, "QC finalized successfully"))
    shiny::showNotification("QC complete! Proceed to Normalisation.", type = "message", duration = 5)
    invisible(text)
}

#' The finalise's refusal or failure, logged and notified.
#' @noRd
reportOmicQcFinalizeError <- function(error) {
    message <- paste("Error finalising QC:", conditionMessage(error))
    logger::log_error(message)
    shiny::showNotification(message, type = "error")
    invisible(message)
}

#' Finalise the QC: the head's shell checked (`validateWorkflowOmicsQcFinalize`: class, assays, design rows and the
#' omic's alignment), the store step `<prefix>_qc_finalize` committed under `<prefix>_qc_complete`, the progress
#' figure (the worker's metrics on a managed session), the tab completed and the results reported
#' (`runLipidQcS4FinalizeWorkflow`, mod_lipid_qc_s4.R:517-589). A refusal commits nothing.
#' @param workflow_data The workflow bus.
#' @param omic_type The QC tab's omic.
#' @param plot The sub-tab's figure `reactiveVal`.
#' @param output The sub-tab's output.
#' @param config An omic GUI configuration.
#' @noRd
runOmicQcFinalize <- function(workflow_data, omic_type, plot, output, config, counted = function(total) NULL,
    record = function(message) NULL) {
    binding <- config$binding$binding
    qc <- config$qc
    manager <- workflow_data$state_manager
    session <- shiny::getDefaultReactiveDomain()
    if (omicQcFinalising(session, binding$prefix)) return(invisible(workflowShowRefusal(workflowBusyTexts()$same)))
    if (workflowPressRefused(session)) return(invisible(NULL))
    record(NULL)
    failed <- function(error) {
        record(conditionMessage(error))
        reportOmicQcFinalizeError(error)
    }
    tryCatch({
        # KIT-194: no QC step on a normalised table (7.2); the store step below commits at this press, so the press decides.
        assertOmicQcHeadNotNormalised(binding, manager)
        # KIT-082: the checks read names, classes and row counts, and the text counts the id column. KIT-104 W6
        # (F104-04): an omic whose class cannot be rebuilt as the generic shell reads its own (`qc$finalize_shell`).
        read_shell <- qc$finalize_shell %||% function(binding, manager) {
            readWorkflowOmicsShell(binding, manager, measures = "features")
        }
        shell <- validateWorkflowOmicsQcFinalize(read_shell(binding, manager), qc, binding)
        assays <- methods::slot(shell, binding$data_slot)
        count <- function(shell) if (isTRUE(qc$finalize_per_assay)) omicQcFeatureTotal(shell, binding) else
            sum(attr(shell, "assay_rows") %||% vapply(methods::slot(shell, binding$data_slot), nrow, integer(1)))
        n_assays <- if (isTRUE(qc$finalize_per_assay)) length(assays)
        rm(shell, assays)
        commitWorkflowOmicsStoreStep(manager, paste0(binding$prefix, "_qc_finalize"), paste0(binding$prefix, "_qc_complete"),
            workflow_data$config_list, "QC processing complete - ready for normalisation")
        # The count is read when the summary is written, so that it is of the table the tab then holds.
        finish <- function() {
            total <- count(validateWorkflowOmicsQcFinalize(read_shell(binding, manager), qc, binding))
            completeOmicQcTabStatus(workflow_data, qc$finalize_opens_norm)
            history <- manager$getHistory()
            reportOmicQcFinalizeSuccess(omicQcFinalizeText(total, n_assays, history, config, binding$omic_type), output, config)
            omicQcKeepHidden(output, "finalize_results")
            counted(total)
        }
        # KIT-082: the figure's metrics read the whole matrix, so a managed session's worker computes them.
        runner <- workflowOmicsManagedActions(binding$omic_type)
        if (!is.null(runner)) {
            done <- function() {
                if (!is.null(session)) omicQcSetFinalising(session, binding$prefix, FALSE)
                tryCatch(finish(), error = failed)
            }
            if (!is.null(session)) omicQcSetFinalising(session, binding$prefix, TRUE)
            runner$run(list(omicsManagedProduct(paste0(binding$prefix, "_filtering_metrics"), list(), function(result) {
                omicQcTrackingFigure(NULL, omic_type, plot, config,
                    metrics = readWorkflowOmicsFilteringMetrics(manager, result))
            })),
                # As in process, a figure's failure leaves the tab to complete with no figure; the state is committed.
                done = done,
                failed = function(error) {
                    plot(NULL)
                    done()
                })
            return(invisible(NULL))
        }
        omicQcTrackingFigure(config$binding$read_state(manager), omic_type, plot, config)
        finish()
    }, error = failed)
}

#' Whether the history holds none of the omic's filters. FALSE when the history cannot be read.
#' @noRd
omicQcNoFilterApplied <- function(manager, omic_type) {
    titles <- qcStepTitles(omic_type)
    filters <- names(titles)[grepl("Filter", titles, fixed = TRUE)]
    history <- tryCatch(as.character(unlist(manager$getHistory())), error = function(e) NULL)
    length(filters) > 0L && length(history) > 0L && !any(filters %in% history)
}

#' The counts of the table the tab now holds, for the finish's card: features, samples and assays, or NULL when they
#' cannot be read.
#' @noRd
omicQcFinishCounts <- function(config, manager) {
    binding <- config$binding$binding
    qc <- config$qc
    tryCatch({
        read_shell <- qc$finalize_shell %||% function(binding, manager) {
            readWorkflowOmicsShell(binding, manager, measures = "features")
        }
        shell <- validateWorkflowOmicsQcFinalize(read_shell(binding, manager), qc, binding)
        total <- if (isTRUE(qc$finalize_per_assay)) omicQcFeatureTotal(shell, binding) else
            sum(attr(shell, "assay_rows") %||% vapply(methods::slot(shell, binding$data_slot), nrow, integer(1)))
        meta <- config$binding$read_metadata(manager)
        list(total = total, samples = nrow(meta$design_matrix), assays = meta$assay_names)
    }, error = function(e) NULL)
}

#' The finalise sub-tab inside its module session: the history, the data summary, Finalize QC and the figure.
#' @noRd
registerOmicQcFinalize <- function(input, output, workflow_data, omic_type, config,
    session = shiny::getDefaultReactiveDomain()) {
    plot <- shiny::reactiveVal(NULL)
    registerOmicQcStateHistory(output, workflow_data)
    registerOmicQcFinalizeSummary(output, workflow_data, config)
    finalize_after_start <- qcClickAfterStart(input, "finalize_qc") # KIT-101 F-24
    # `finalize_without_filter` is the "Finish anyway" button of the QC that was not applied; it calls the same finalise.
    registerOmicCommitButtonState(config$binding$binding$omic_type, "finalize_without_filter")
    finished <- shiny::reactiveVal(NULL) # the counts of the finalise made in this session
    binding <- config$binding$binding
    title <- omicQcTabTitle(config, "omic_qc_finalize")
    history <- omicQcHistory(session, workflow_data, binding$omic_type)
    done <- shiny::reactive(omicQcFinishHolds(workflow_data, history(), binding$prefix))
    record <- omicQcFailureRecorder(session, workflow_data, binding$omic_type, title)
    failure <- shiny::reactive(omicQcFailureOf(omicQcShared(session, binding$omic_type, "failed")(), title, history()))
    counted <- function(total) {
        meta <- tryCatch(config$binding$read_metadata(shiny::isolate(workflow_data$state_manager)), error = function(e) NULL)
        finished(list(total = total, samples = nrow(meta$design_matrix), assays = meta$assay_names))
    }
    finalize_off <- registerOmicAction(session, "finalize_qc", function() {
        gone <- omicQcEmptyOf(omicQcShared(session, binding$omic_type, "empty")(), history())
        omicQcBusyReason(session, "qc_finalize|filtering_metrics", binding$prefix) %||%
            omicQcHeadReason(workflow_data, config) %||%
            if (!is.null(gone)) sprintf("The %s left nothing. Press Revert (%s) on its tab first.", gone, gone)
    }, "Finalise QC", output)
    output$bar_status <- shiny::renderUI(omicQcBarStatus(title, omicQcFinalising(session, binding$prefix), done(),
        "This is the last step of quality control.", !is.null(workflow_data$state_manager), !is.null(failure()),
        finalize_off()))
    output$card <- shiny::renderUI({
        applied <- history()
        if (omicQcFinalising(session, binding$prefix)) return(omicQcCardHead(sprintf("Running %s. Please wait...", title)))
        if (!is.null(failure())) return(omicQcFailedHead(title, failure()))
        missing <- qcNotAppliedSentence(applied, binding$omic_type)
        if (done()) {
            steps <- omicQcPageSteps(config)
            steps <- steps$title[steps$state %in% applied & steps$component != "omic_qc_finalize"]
            # the counts of the finish only while it is the last step; after a later one, those of the table as it now is
            last <- identical(applied[[length(applied)]], paste0(binding$prefix, "_qc_complete"))
            run <- if (last) finished() else
                omicQcFinishCounts(config, shiny::isolate(workflow_data$state_manager))
            headline <- if (is.null(run)) "Quality control finished" else paste0(sprintf(
                "Quality control finished: %s %ss kept", format(run$total, big.mark = ","), binding$feature_noun),
                if (length(run$samples)) sprintf(", %d samples", run$samples),
                if (length(run$assays) > 1L) paste0(" (", paste(run$assays, collapse = ", "), ")"))
            return(omicQcCardHead(headline, c(sprintf("Steps applied: %s.",
                if (length(steps)) paste(steps, collapse = ", ") else "none"), missing %||% "Every filter was applied.")))
        }
        owed <- paste0(binding$prefix, "_qc_complete") %in% applied
        omicQcCardHead("Quality control is not finished", c(if (owed && is.null(finalize_off())) "A later step was undone. Press Finalise QC again.",
            if (is.null(missing)) "Every filter has been applied." else sub("in this analysis", "yet", missing, fixed = TRUE)))
    })
    omicQcShowPlot(plot)
    shiny::observeEvent(input$finalize_qc, {
        if (!finalize_after_start()) return(invisible(NULL))
        shiny::req(workflow_data$state_manager)
        # A press while a step runs is refused before anything is asked or drawn.
        if (omicQcFinalising(session, config$binding$binding$prefix)) return(invisible(workflowShowRefusal(workflowBusyTexts()$same)))
        if (workflowPressRefused(session)) return(invisible(NULL))
        # G1-32 (S-8): with no filter applied, asked once; the answer goes on. Nothing is refused.
        # A normalised table is refused by the finalise itself, so it is not asked about first.
        normalised <- tryCatch({ assertOmicQcHeadNotNormalised(config$binding$binding, workflow_data$state_manager); FALSE },
            error = function(e) TRUE)
        if (!normalised && omicQcNoFilterApplied(workflow_data$state_manager, config$binding$binding$omic_type)) {
            shiny::showModal(shiny::modalDialog(title = "No filter applied",
                shiny::p("No filter has been applied. Finish quality control anyway?"),
                shiny::p(qcNotAppliedSentence(tryCatch(as.character(unlist(workflow_data$state_manager$getHistory())),
                    error = function(e) character(0)), config$binding$binding$omic_type)),
                footer = shiny::tagList(shiny::modalButton("Go back"),
                    shiny::actionButton(session$ns("finalize_without_filter"), "Finish anyway", class = "btn-warning"))))
            return(invisible(NULL))
        }
        runOmicQcFinalize(workflow_data, omic_type, plot, output, config, counted, record)
    })
    shiny::observeEvent(input$finalize_without_filter, {
        # A press while a step runs is refused before anything is asked or drawn.
        if (omicQcFinalising(session, config$binding$binding$prefix)) return(invisible(workflowShowRefusal(workflowBusyTexts()$same)))
        if (workflowPressRefused(session)) return(invisible(NULL))
        shiny::removeModal()
        runOmicQcFinalize(workflow_data, omic_type, plot, output, config, counted, record)
    })
    registerOmicQcPlotOutput(output, plot)
    dropOmicQcOnRestart(workflow_data, output, "s4_finalize", list(plot, finished), "finalize_results") # G3-01, G1-07
    invisible(plot)
}
