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

# KIT-104 W7: proteomics' QC tab is the shared QC shell (mod_omic_qc.R) under
# `omicGuiConfig("proteomics")`: the title, the tabsets by route, the "Peptide QC" and "Protein QC"
# groups whose plugins are mod_prot_qc_{peptide,protein} (looked up by name), the start on the
# design's trigger only, the route in the shell's local `qc_workflow_type`, and the completion on the
# route's final QC state through `completeProtQcWorkflowStatus`. The coordinator these wrappers
# replace is at 827f2328.

#' @title qualityControlAppletModule
#'
#' @description A Shiny module coordinator for the Quality Control step of the proteomics
#' workflow. This is now a lightweight coordinator that integrates extracted components
#' while maintaining backward compatibility.
#'
#' @name qualityControlAppletModule
#' @param id,workflowData,logInfoFn Runtime inputs used by this function; see the usage section for accepted values.
NULL

#' @rdname qualityControlAppletModule
#' @export
#' @importFrom shiny NS tagList fluidRow column wellPanel h3 uiOutput
mod_prot_qc_ui <- function(id) {
  # the shell's script moves "save a peptide checkpoint" into the slot under the steps
  shiny::tagList(mod_omic_qc_ui(id, omicGuiConfig("proteomics")), shiny::div(id = shiny::NS(id)("more_extra")))
}

#' @rdname qualityControlAppletModule
#' @export
#' @importFrom shiny moduleServer reactive observeEvent req renderUI showNotification removeNotification
#' @importFrom logger log_info log_error
#' @importFrom grid grid.draw
completeProtQcWorkflowStatus <- function(
    workflowData,
    logInfoFn = logger::log_info
) {
  updatedStatus <- workflowData$tab_status
  if (is.null(updatedStatus)) {
    updatedStatus <- list()
  }

  updatedStatus$quality_control <- "complete"
  if (is.null(updatedStatus$normalization) || identical(updatedStatus$normalization, "disabled")) {
    updatedStatus$normalization <- "pending"
  }
  workflowData$tab_status <- updatedStatus

  logInfoFn("Quality Control complete. Normalization is ready.")
  invisible(updatedStatus)
}

mod_prot_qc_server <- function(id, workflow_data, experiment_paths, omic_type, experiment_label, qc_trigger = NULL) {
  mod_omic_qc_server(id, workflow_data, experiment_paths, omic_type, experiment_label, qc_trigger,
    config = omicGuiConfig("proteomics"))
  registerProtQcPage(id, workflow_data)
}

#' One proteomics QC group's spec table on a route, from the configuration (KIT-104 D9): each tab on `route` as the
#' group plugins read it, `list(id, title, uiFn, serverFn)` plus `needsExperimentPaths = TRUE` where the tab takes the
#' experiment paths (the protein steps), in the configuration's order.
#' @param group_id The group's id (`peptide_qc`, `protein_qc`).
#' @param route The route whose tabs are listed.
#' @return A list of module specs (`getProtQc{Peptide,Protein}ModuleSpecs`).
#' @noRd
protQcModuleSpecs <- function(group_id, route) {
  groups <- omicGuiConfig("proteomics")$qc$groups
  group <- Filter(function(group) identical(group$id, group_id), groups)[[1L]]
  tabs <- Filter(function(tab) route %in% tab$routes, group$tabs)
  lapply(tabs, function(tab) {
    c(list(id = tab$id, title = tab$title, uiFn = paste0("mod_", tab$component, "_ui"),
      serverFn = paste0("mod_", tab$component, "_server")),
      if (isTRUE(tab$needs_paths)) list(needsExperimentPaths = TRUE))
  })
}

# ------------------------------------------------------------------------------------------------
# The page's layout on the shared parts (utils_page_frame.R): one frame for each step (bar, settings,
# result card), the step words of each group, and one owner of the buttons' state. The step modules
# keep their behaviour; what is shown here comes from the saved history. ALL WORDING IS A PROPOSAL.
# ------------------------------------------------------------------------------------------------

#' The frame of one step's tab: the bar, the settings and the result card. The card's head is drawn by
#' `registerProtQcPage()`; the figure and the step's text stay where the step's server draws them.
#' @param ns The step module's namespace function.
#' @param title The tab's title (and value).
#' @param apply,undo The step's two buttons, ids unchanged.
#' @param settings The settings column's content.
#' @param results,plot The ids of the step's text and figure outputs.
#' @param look One line that says what to look for in the figure, or NULL.
#' @noRd
protQcStepTab <- function(ns, title, apply, undo, settings, results, plot, look = NULL) {
  shiny::tabPanel(
    title,
    omicActionBarUi(ns, main = apply, others = list(undo)),
    shiny::fluidRow(
      shiny::column(4, shiny::wellPanel(settings)),
      shiny::column(8, shiny::div(class = "omic-card", `data-testid` = "omic-result-card",
        shiny::uiOutput(ns("card_head")),
        shiny::div(id = ns("figure"), class = "omic-figure-off",
          shinyjqui::jqui_resizable(shiny::plotOutput(ns(plot), height = "800px", width = "100%")),
          if (!is.null(look)) shiny::tags$p(paste("What to look for:", look))),
        # Shiny looks again at what is hidden when it is told a fold has opened.
        shiny::tags$details(ontoggle = "$(this).trigger(this.open ? 'shown.bs.collapse' : 'hidden.bs.collapse')",
          shiny::tags$summary("Details"), shiny::verbatimTextOutput(ns(results)),
          shiny::helpText(class = "omic-report-wait", "The full report appears here after this step has run."))))
    )
  )
}

#' Longer help, closed until asked for.
#' @noRd
protQcFold <- function(..., summary = "Why these defaults?") {
  shiny::tags$details(class = "omic-fold", shiny::tags$summary(summary), ...)
}

#' Whether the counts figure of a step holds so many steps that it is drawn stacked and tall: the figure holds the
#' counts up to the step's own (after a session is opened again these are fewer than the steps of the history).
#' @param progress The session's counts (`FilteringProgress`), or NULL. @param saved The step's label there.
#' @noRd
protQcCountsFigureTall <- function(progress, saved) {
  any(match(saved, if (methods::is(progress, "FilteringProgress")) progress@steps) > PROT_COUNTS_LONG_STEPS, na.rm = TRUE)
}

#' The line under a figure of the counts after each step.
#' @noRd
protQcLookForDrop <- function() "a step that removes far more than the others."

#' Help on the separator of protein IDs, for both accession clean-up steps.
#' @noRd
protQcDelimiterHelp <- function() {
  shiny::helpText(paste("DIA-NN and MaxQuant separate the IDs of one row with ';'. '|' and '_' are usually part of one",
    "ID (as in sp|P12345|NAME_HUMAN), not a separator. Keep ';' unless your file uses another sign."))
}

#' Keeps a refusal or a warning of a quality-control step for its bar, which says it in the message's own words. The
#' notice is shown as before. Nothing happens on a session without the proteomics quality-control page.
#' @param text The message. @param state `refused` (the step did not run) or `attention` (a warning).
#' @param session The step module's session.
#' @return `text`, invisibly.
#' @noRd
protQcSay <- function(text, state = "refused", session = shiny::getDefaultReactiveDomain()) {
  store <- if (!is.null(session)) session$userData$prot_qc_said
  # the time makes a repeated message a new value: the same refusal twice must stand on the bar twice
  if (is.function(store)) store(list(ns = session$ns(""), text = text, state = state, at = Sys.time()))
  invisible(text)
}

#' A group's step tabs, with the slot of the steps' words.
#' @noRd
protQcStepGroupUi <- function(ns, tabset) {
  shiny::tagList(
    shiny::tags$head(shiny::tags$style(shiny::HTML(paste(
      # the step words replace the "(done)" after a tab's name
      ".omic-substeps > .tabbable > .nav a::after { content: none !important; }",
      ".omic-bar .omic-main .btn.btn.omic-quiet:not(:disabled) { background: transparent; color: inherit !important;",
      "border-color: #767e88; font-weight: 400; }",
      ".omic-fold > summary { display: list-item; cursor: pointer; text-decoration: underline; }",
      # A box with no text yet shows neither an empty frame nor a busy circle while nothing runs (G3-12). It keeps
      # its width: a box that is not drawn at all would be left unfilled by Shiny.
      ".omic-substeps pre.shiny-text-output:empty { height: 0; min-height: 0 !important; padding: 0; margin: 0;",
      "border: 0; }",
      ".omic-substeps .shiny-text-output:empty::after { display: none !important; }",
      # Before a step has run its figure takes no height but keeps its width: Shiny sends a plot's size only when it is
      # not zero, and without one a figure that arrives while the tab is closed is never drawn.
      ".omic-card > .omic-figure-off { height: 0; overflow: hidden; visibility: hidden; }",
      # The counts figures that are drawn tall. shinyjqui's wrapper keeps the pixel size the figure first had, so it is
      # given the same height, and never more width than its column (the figure is then drawn again when it narrows).
      # every wrapper around a counts figure: the QC cards' and, by their outputs' ids, the two on Normalisation
      ".omic-card .jqui-wrapper, .jqui-wrapper:has(> [id$=post_norm_filtering_summary]),",
      ".jqui-wrapper:has(> [id$=final_qc_plot]) { max-width: 100% !important; }",
      ".omic-figure-tall .jqui-wrapper, .omic-figure-tall .shiny-plot-output,",
      ".jqui-wrapper:has(> .omic-figure-tall-plot), .shiny-plot-output.omic-figure-tall-plot {",
      "min-height: 1500px; max-width: 100% !important; }",
      ".jqui-wrapper:has(> .omic-figure-final-1300), .shiny-plot-output.omic-figure-final-1300 {",
      "min-height: 1300px; max-width: 100% !important; }",
      ".jqui-wrapper:has(> .omic-figure-final-2000), .shiny-plot-output.omic-figure-final-2000 {",
      "min-height: 2000px; max-width: 100% !important; }",
      ".omic-card .omic-report-wait { display: none; }",
      ".omic-card pre.shiny-text-output:empty + .omic-report-wait { display: block; }",
      # TMT and LFQ have no peptide steps: the outer row would hold one tab only
      ".nav:has(> li:only-child > a[data-value='Protein QC']) { display: none; }",
      # The line of steps done and not done repeats the step boxes: it is shown once the last step has run.
      "body:not(.msr-prot-qc-ended) [id^='proteomics-'][id$='-qc_step_status'] .help-block { display: none; }",
      # Running, while R computes in the application's own process and cannot redraw: the shared rule of the DA page
      # (`pageFrameCss`) for the Apply buttons of these steps. The card's content is made unseen, not removed: with the
      # worker the press lasts until the browser has confirmed the new figure and report, which Shiny draws only in a
      # box that takes up room.
      "body:has(.omic-substeps [id*='-apply_'].msr-pressed) .omic-next { visibility: hidden; }",
      ".omic-substeps .tab-pane:has(> .omic-bar [id*='-apply_'].msr-pressed) .omic-card > * { visibility: hidden; }",
      ".omic-substeps .tab-pane:has(> .omic-bar [id*='-apply_'].msr-pressed) [id$=bar_status] > * { display: none; }",
      ".omic-substeps .tab-pane:has(> .omic-bar [id*='-apply_'].msr-pressed) .omic-card::before {",
      "content: 'Running. The result appears here when it has finished.'; display: block; font-size: 20px; }",
      ".omic-substeps .tab-pane:has(> .omic-bar [id*='-apply_'].msr-pressed) [id$=bar_status]::before {",
      "content: 'Running. Other buttons are paused until it has finished.'; font-weight: 700; }",
      ".omic-substeps .tabbable:has(> .tab-content > .tab-pane.active > .omic-bar [id*='-apply_'].msr-pressed) >",
      ".nav li.active > a .omic-step-word { font-size: 0; }",
      ".omic-substeps .tabbable:has(> .tab-content > .tab-pane.active > .omic-bar [id*='-apply_'].msr-pressed) >",
      ".nav li.active > a .omic-step-word::after { content: 'Running'; font-size: 12px; }",
      sep = "\n")))),
    shiny::div(class = "omic-substeps", shiny::uiOutput(ns("step_list")), tabset)
  )
}

#' The steps of the proteomics page: where each tab's buttons, saved state and figures are, and what it counts.
#' `settings` names the inputs the result card repeats; `fixed` is said where there is nothing to set.
#' @return A named list by the step's id under the QC module.
#' @noRd
protQcPageSteps <- function() {
  step <- function(group, id, title, apply, undo, state, saved, results, button, unit = "proteins", settings = NULL,
                   fixed = NULL, target = NULL) {
    list(group = group, key = paste0(group, "-", id), title = title, apply = apply, undo = undo, state = state,
      saved = saved, results = results, button = button, unit = unit, settings = settings, fixed = fixed,
      target = target)
  }
  peptide <- function(...) step("peptide_qc", ...)
  protein <- function(...) step("protein_qc", ...)
  intensity <- c("Strict Mode" = "use_strict_mode", "Min Replicates per Group" = "min_reps_per_group",
    "Min Groups Required" = "min_groups")
  steps <- list(
    peptide("qvalue_filter", "Q-Value Filter", "apply_qvalue_filter", "revert_qvalue", "qvalue_filtered",
      "2_qval_filtered", "qvalue_results", "Apply Filter", fixed = "q-values at most 0.01; proteotypic peptides only",
      target = function(history) "raw_data_s4"),
    peptide("protein_peptide_filter", "Protein Evidence", "apply_protein_peptide_filter", "revert_protein_peptide",
      "protein_peptide_filtered", "3_protein_peptide_filtered", "protein_peptida_results", "Apply Filter",
      settings = c("Min Peptides per Protein" = "min_peptides_per_protein",
        "Min Peptidoforms per Protein" = "min_peptidoforms_per_protein")),
    peptide("rollup", "Precursor Rollup", "apply_rollup", "revert_rollup", "precursor_rollup", "4_precursor_rollup",
      "rollup_results", "Apply Rollup", unit = "peptides"),
    peptide("intensity_filter", "Intensity Filter", "apply_intensity_filter", "revert_intensity",
      "intensity_filtered", "5_intensity_filtered", "intensity_results", "Apply Filter", unit = "peptides",
      settings = c(intensity, "Peptide Intensity Cutoff Percentile (%)" = "intensity_cutoff_percentile")),
    peptide("sample_filter", "Sample Quality", "apply_sample_filter", "revert_sample", "sample_filtered",
      "6_sample_filtered", "sample_results", "Apply Filter", unit = "samples",
      settings = c("Min Peptides per Sample" = "min_peptides_per_sample")),
    peptide("replicate_filter", "Replicate Filter", "apply_replicate_filter", "revert_replicate",
      "replicate_filtered", "7_replicate_filtered", "replicate_results", "Apply Filter", unit = "peptides",
      settings = c("Replicate Group Column" = "replicate_group_column")),
    peptide("imputation", "Imputation", "apply_imputation", "revert_imputation", "imputed", "8_imputed",
      "imputation_results", "Apply Imputation", unit = "peptides",
      settings = c("Max Proportion Missing" = "proportion_missing_values",
        "Design exclusion flag column" = "exclusion_column")),
    peptide("log2_matrix", "Log2 Matrix", "apply_log2_matrix", "revert_log2_matrix", "log2_matrix", "4_log2_matrix",
      "log2_results", "Apply Log2 Matrix", unit = "peptides"),
    peptide("accession_cleanup", "Peptide Accession Cleanup", "apply_peptide_accession", "revert_peptide_accession",
      "peptide_accession_cleaned", "7_annotation_cleanup", "peptide_accession_results", "Apply Cleanup",
      settings = c("Protein ID Delimiter" = "delimiter", "Aggregation Method" = "aggregation_method")),
    protein("rollup", "IQ Protein Rollup", "apply_iq_rollup", "revert_iq_rollup", "protein_s4_created",
      "9_protein_s4_created", "iq_rollup_results", "Run IQ Rollup & Create S4 Object",
      target = function(history) iqRollupRevertTarget(history)),
    protein("cleanup", "Accession Cleanup", "apply_accession_cleanup", "revert_accession_cleanup",
      "protein_accession_cleaned", "10_protein_accession_cleaned", "accession_cleanup_results", "Apply Cleanup",
      settings = c("Protein ID Delimiter" = "delimiter", "Aggregation Method" = "aggregation_method")),
    protein("intensity_filter", "Protein Intensity Filter", "apply_protein_intensity_filter",
      "revert_protein_intensity_filter", "protein_intensity_filtered", "11_protein_intensity_filtered",
      "protein_intensity_filter_results", "Apply Filter",
      settings = c(intensity, "Low-intensity marking percentile (%)" = "proteins_intensity_cutoff_percentile")),
    protein("duplicate_removal", "Duplicate Removal", "apply_duplicate_removal", "revert_duplicate_removal",
      "duplicates_removed", "12_duplicates_removed", "duplicate_removal_results", "Remove Duplicates",
      settings = c("Aggregation Method" = "duplicate_aggregation_method")),
    protein("replicate_filter", "Protein Replicate Filter", "apply_protein_replicate_filter",
      "revert_protein_replicate_filter", "protein_replicate_filtered", "13_protein_replicate_filtered",
      "protein_replicate_filter_results", "Apply Filter",
      settings = c("Grouping Variable" = "protein_grouping_variable")),
    protein("dpc_quant", "DPC Quantification", "apply_dpc_quant", "revert_dpc_quant", "protein_dpc_quant",
      "9_protein_dpc_quant", "dpc_quant_results", "Apply DPC Quantification",
      settings = c("Engine" = "engine", "DPC slope assumed when the fit fails" = "dpc_slope")),
    protein("normalisation", "Between-Sample Normalisation", "apply_protein_normalisation",
      "revert_protein_normalisation", "protein_normalised", "10_protein_normalised",
      "protein_normalisation_results", "Apply", settings = c("Normalisation method" = "norm_method")),
    protein("peptide_count", "Peptide Count Filter", "apply_peptide_count", "revert_peptide_count",
      "peptide_count_filtered", "11_peptide_count_filtered", "peptide_count_results", "Apply Filter",
      settings = c("Minimum unique peptides per protein" = "num_peptides_per_protein_thresh",
        "Minimum peptidoforms per protein" = "num_peptidoforms_per_protein_thresh")))
  stats::setNames(steps, vapply(steps, `[[`, "", "key"))
}

#' The steps of a route, in the order of its tabs.
#' @noRd
protQcRouteSteps <- function(route) {
  groups <- omicQcRouteGroups(omicGuiProteomicsQc(), route)
  keys <- unlist(lapply(groups, \(group) paste0(group$id, "-", vapply(group$tabs, `[[`, "", "id"))))
  protQcPageSteps()[keys]
}

#' The steps the app cannot finish Quality control without: the one that makes the protein table, the one that makes
#' what it reads (IQ reads the `Peptide.Imputed` column, DPC quantification the log2 matrix) and the last one.
#' @noRd
protQcNeededSteps <- function(route) {
  keys <- names(protQcRouteSteps(route))
  c(intersect(c("peptide_qc-imputation", "peptide_qc-log2_matrix", "protein_qc-rollup", "protein_qc-dpc_quant"),
    keys), utils::tail(keys, 1L))
}

#' The state of each step, from the history alone, so that all go back with an Undo. "Do this now" is the first step
#' after the last one in the history; a step left out before it is "Not done".
#' @param steps `protQcRouteSteps()`.
#' @param history State names. @param skipped `qcSkippedSteps()`. @param needed `protQcNeededSteps()`.
#' @return A data frame: `key`, `value`, `n`, `state` (a name of `omicStepWords()`).
#' @noRd
protQcStepStates <- function(steps, history, skipped = character(), needed = character()) {
  states <- vapply(steps, `[[`, "", "state")
  done <- states %in% history
  now <- max(0L, which(done)) + 1L
  state <- ifelse(done, "done", ifelse(names(steps) %in% needed, "needed", "not_done"))
  state[done & states %in% skipped] <- "skipped"
  if (now <= length(steps)) state[[now]] <- "now"
  data.frame(key = names(steps), value = vapply(steps, `[[`, "", "title"), n = seq_along(steps), state = state,
    row.names = NULL)
}

#' What the next line is told: the open step when it is the one to do now, else the step before that one, so that the
#' line names the same step as the step list.
#' @param states `protQcStepStates()`. @param steps `protQcRouteSteps()`. @param open The open tab's title.
#' @param ready_to_start FALSE before the design is saved. @param running TRUE while a step runs.
#' @return `list(state, button, step)`.
#' @noRd
protQcNextFacts <- function(states, steps, open, ready_to_start = TRUE, running = FALSE) {
  if (!ready_to_start) return(list(state = "not_ready", button = steps[[1L]]$button))
  now <- match("now", states$state)
  here <- !is.na(now) && (identical(open, states$value[[now]]) || now == 1L)
  at <- if (here) now else if (is.na(now)) length(steps) else now - 1L
  list(state = if (running) "running" else if (here) "ready" else "done", button = steps[[at]]$button,
    step = states$value[[at]])
}

#' The count a step left, from the filtering progress.
#' @noRd
protQcCount <- function(progress, saved, unit) {
  at <- match(saved, progress@steps)
  if (is.na(at)) return(NULL)
  value <- switch(unit,
    peptides = if (at <= length(progress@total_peptides)) progress@total_peptides[[at]],
    samples = if (at <= length(progress@proteins_per_run)) nrow(progress@proteins_per_run[[at]]),
    progress@proteins[[at]])
  if (length(value) == 1L && is.finite(value)) value
}

#' The counts of a step: what is left, of what the step before it left, and the samples.
#' @param progress A `FilteringProgress`. @param step A step of `protQcPageSteps()`.
#' @param earlier The progress names of the steps before it that are in the history.
#' @return `list(words, left_out)`: one sentence part and the samples the step left out; NULL without a count.
#' @noRd
protQcCounts <- function(progress, step, earlier = character()) {
  if (!methods::is(progress, "FilteringProgress")) return(NULL)
  kept <- protQcCount(progress, step$saved, step$unit)
  if (is.null(kept)) return(NULL)
  before <- utils::tail(intersect(c("1_Raw_Data", earlier), progress@steps), 1L)
  had <- if (length(before)) protQcCount(progress, before, step$unit)
  words <- omicNumberWords
  # these steps join rows: a lower count after them is not a removal
  merges <- step$key %in% c("peptide_qc-rollup", "peptide_qc-accession_cleanup", "protein_qc-cleanup",
    "protein_qc-duplicate_removal")
  text <- if (is.null(had) || had < kept) {
    sprintf("%s %s", words(kept), step$unit)
  } else if (merges) {
    sprintf("%s %s (%s before)", words(kept), step$unit, words(had))
  } else {
    sprintf("%s of %s %s kept (%s removed)", words(kept), words(had), step$unit, words(had - kept))
  }
  runs <- function(saved) {
    at <- match(saved, progress@steps)
    if (!is.na(at) && at <= length(progress@proteins_per_run)) as.character(progress@proteins_per_run[[at]]$Run)
  }
  now <- runs(step$saved)
  left_out <- if (length(before) && length(now)) setdiff(runs(before), now) else character()
  if (step$unit != "samples" && length(now)) text <- paste0(text, ", ", words(length(now)), " samples")
  list(words = text, left_out = left_out)
}

#' The names the steps saved their counts under, in the order of the states given.
#' @param states State names. @param steps Steps of `protQcPageSteps()`.
#' @noRd
protQcSavedNames <- function(states, steps) {
  saved <- stats::setNames(vapply(steps, `[[`, "", "saved"), vapply(steps, `[[`, "", "state"))
  unname(saved[intersect(states, names(saved))])
}

#' Why the rollup to proteins has no imputed values although Imputation is in the history, or NULL.
#' @param history The state names, in the order they were applied.
#' @noRd
protQcImputationLost <- function(history) {
  at <- match("imputed", history)
  if (is.na(at) || !"precursor_rollup" %in% history[-seq_len(at)]) return(NULL)
  paste("Precursor Rollup was applied after Imputation, so the imputed values are no longer in the table. Undo both,",
    "then apply Precursor Rollup, Imputation and this step again.")
}

#' The number of groups the Protein Replicate Filter will use if it is pressed now, and why. Read from the current
#' state's saved record, where the step reads it (`removeProteinsWithOnlyOneReplicate`: 2 when absent); no table is read.
#' @param manager The workflow's state owner. @param history Its steps.
#' @param box,box_strict 'Min Groups Required' and Strict Mode as the Protein Intensity Filter tab shows them now.
#' @return The sentences, or NULL when the record cannot be read.
#' @noRd
protQcReplicateGroupsNote <- function(manager, history, box, box_strict) {
  state <- "protein_intensity_filtered"
  applied <- state %in% history
  read <- tryCatch({
    record <- function(name) if (inherits(manager, "DIAStateAdapter")) {
      readDIAStateMetadata(manager, getDIAStateReference(manager, name))
    } else manager$states[[name]]
    current <- record(manager$current_state)
    args <- if (inherits(manager, "DIAStateAdapter")) current$data$slots$args else current$data@args
    list(used = as.integer(args$removeProteinsWithOnlyOneReplicate$min_groups %||% 2L),
      filter = if (applied) record(state)$config)
  }, error = function(e) NULL)
  if (is.null(read)) return(NULL)
  strict <- isTRUE(read$filter$strict_mode)
  why <- if (!applied) ": the Protein Intensity Filter has not been applied." else
    if (strict) ": the Protein Intensity Filter was applied in Strict Mode." else
    if (identical(as.integer(read$filter$min_groups), read$used)) {
      ": the number set when the Protein Intensity Filter was applied."
    } else if (length(read$filter$min_groups) == 1L) {
      ": the Protein Intensity Filter was applied in an earlier version, which did not pass its number on."
    } else "."
  other <- !strict && !isTRUE(box_strict) && length(box) == 1L && is.finite(box) && box != read$used
  paste0("This run uses ", read$used, why, if (other) paste0(" The box now shows ", box, "; to use it, ",
    if (applied) "undo the Protein Intensity Filter and apply it again." else "apply the Protein Intensity Filter."))
}

#' The settings of a press as one line.
#' @param step A step of `protQcPageSteps()`. @param values The inputs named by `step$settings`, in that order.
#' @noRd
protQcSettingsLine <- function(step, values) {
  if (!is.null(step$fixed)) return(paste0("Settings: ", step$fixed, "."))
  if (is.null(values) || !length(step$settings)) return(NULL)
  keep <- !vapply(values, \(value) is.null(value) || !nzchar(paste(value, collapse = "")), logical(1))
  # Strict Mode replaces the two counts.
  strict <- "Strict Mode" %in% names(step$settings) && isTRUE(values[[match("Strict Mode", names(step$settings))]])
  keep <- keep & !(strict & names(step$settings) %in% c("Min Replicates per Group", "Min Groups Required"))
  shown <- vapply(values, \(value) {
    if (is.logical(value)) return(c("off", "on")[[isTRUE(value) + 1L]])
    text <- paste(value, collapse = ", ")
    # a delimiter such as ";" is not to be read as the line's own punctuation
    if (nzchar(text) && !grepl("[[:alnum:]]", text)) paste0("'", text, "'") else text
  }, character(1))
  if (any(keep)) paste0("Settings: ", paste(names(step$settings)[keep], shown[keep], collapse = "; "), ".")
}

#' Whether whole numbers of at least 1 were entered.
#' @noRd
protQcCountsEntered <- function(...) {
  values <- list(...)
  all(vapply(values, \(x) length(x) == 1L && is.numeric(x) && is.finite(x) && x >= 1 && x == round(x), logical(1)))
}

#' What the Protein Intensity Filter will keep, in the words of the design: from the same cutoffs and the same
#' comparison as the filter (`missingValueCutoffs()`, `exceedsRoundedPercent()`).
#' @return One sentence, or NULL when it cannot be said.
#' @noRd
protQcProteinRuleText <- function(design, min_reps, min_groups, strict = FALSE) {
  if (isTRUE(strict)) return("With Strict Mode a protein is kept only when it has a value in every sample.")
  if (is.null(design) || !protQcCountsEntered(min_reps, min_groups)) return(NULL)
  cutoffs <- tryCatch(missingValueCutoffs(design, min_reps, min_groups), error = function(e) NULL)
  if (is.null(cutoffs)) return(NULL)
  samples <- design[omicsDesignSampleRoles(design) == "sample", , drop = FALSE]
  sizes <- table(as.character(samples$group))
  allowed <- function(size, cutoff) max(which(!exceedsRoundedPercent(0:size, size, cutoff))) - 1L
  needed <- vapply(as.integer(sizes), \(n) n - allowed(n, cutoffs$groupwise_cutoff), numeric(1))
  groups <- length(sizes) - allowed(length(sizes), cutoffs$max_groups_cutoff)
  per_group <- if (length(unique(paste(needed, sizes))) == 1L) {
    sprintf("at least %d of %d samples", needed[[1L]], as.integer(sizes)[[1L]])
  } else {
    paste("at least", paste(sprintf("%d of %d samples (%s)", needed, as.integer(sizes), names(sizes)), collapse = ", "))
  }
  sprintf("With your design: a protein is kept when it has a value in %s, in at least %d of %d groups.", per_group,
    groups, length(sizes))
}

#' What the peptide Intensity Filter will keep, in the words of the design.
#' @noRd
protQcPeptideRuleText <- function(design, min_reps, min_groups, strict = FALSE) {
  if (isTRUE(strict)) return("With Strict Mode a peptide is kept only when it is observed in every sample.")
  if (is.null(design) || !protQcCountsEntered(min_reps, min_groups)) return(NULL)
  groups <- length(unique(as.character(design$group[omicsDesignSampleRoles(design) == "sample"])))
  text <- sprintf(paste("Your design has %d groups. A peptide is kept when it is observed in at least %d samples of",
    "each of at least %d groups."), groups, as.integer(min_reps), as.integer(min_groups))
  if (min_groups >= 2 && min_groups == groups) text <- paste(text, "Peptides found in only some groups are removed.")
  text
}

#' The warning when a group is left with one sample or none (S-19).
#' @param design The design table. @param runs The samples that are kept.
#' @return Sentences, or NULL.
#' @noRd
protQcSmallGroupText <- function(design, runs) {
  if (is.null(design) || is.null(design$group) || is.null(design$Run) || !length(runs)) return(NULL)
  samples <- design[omicsDesignSampleRoles(design) == "sample", , drop = FALSE]
  groups <- as.character(samples$group)
  left <- table(factor(groups[as.character(samples$Run) %in% runs], levels = unique(groups)))
  small <- left[left < 2L]
  if (!length(small)) return(NULL)
  # a design with no replication at all is not a comparison's matter (`daOneSampleGroups`)
  tested <- if (any(table(groups) >= 2L)) " Comparisons that use it will not be tested." else ""
  paste(sprintf("Group %s %s.%s", names(small), ifelse(small == 1L, "has 1 sample left", "has no sample left"), tested),
    collapse = " ")
}

#' The peptides of each sample before the Sample Quality step, those below the limit marked in words.
#' @param counts `data.frame(Run, n_peptides)`. @param limit The entered minimum.
#' @noRd
protQcSampleTable <- function(counts, limit) {
  below <- if (protQcCountsEntered(limit)) counts$n_peptides < limit else rep(FALSE, nrow(counts))
  shiny::tags$table(class = "table table-condensed",
    shiny::tags$caption("Peptides in each sample now"),
    shiny::tags$tbody(lapply(seq_len(nrow(counts)), function(i) {
      shiny::tags$tr(shiny::tags$td(counts$Run[[i]]), shiny::tags$td(omicNumberWords(counts$n_peptides[[i]])),
        shiny::tags$td(if (below[[i]]) shiny::tags$strong("Below the limit")))
    })))
}

#' The owner of the page's buttons, step words, result heads, live lines and next line.
#' @param id The QC tab's module id.
#' @param workflow_data The workflow bus.
#' @param toggle `shinyjs::toggleState`'s contract.
#' @noRd
registerProtQcPage <- function(id, workflow_data, toggle = shinyjs::toggleState) {
  shiny::moduleServer(id, function(input, output, session) {
    all_steps <- protQcPageSteps()
    read_history <- function() {
      tryCatch(as.character(unlist(diaStateHistory(shiny::isolate(workflow_data$state_manager)))),
        error = function(e) character())
    }
    seen <- shiny::reactivePoll(1000, session, function() paste(read_history(), collapse = " "), read_history)
    history <- shiny::reactive({
      workflow_data$state_update_trigger
      workflow_data$tab_status
      seen()
      read_history()
    })
    route <- shiny::reactive({
      workflow_data$state_update_trigger
      workflow_data$tab_status
      value <- tryCatch(workflow_data$state_manager$workflow_type, error = function(e) NULL)
      if (length(value) == 1L && value %in% c("DIA", "DIA_LIMPA", "TMT", "LFQ")) value else "DIA"
    })
    skipped <- shiny::reactive({
      history()
      qcSkippedSteps(shiny::isolate(workflow_data$state_manager))
    })
    busy <- shiny::reactive({
      running <- workflowSessionRunningStep(session)
      if (is.null(running) || workflowManagedQuietStale(running$operation %||% "")) return(NULL)
      label <- workflowStepName(running)
      if (length(label) && nzchar(label[[1L]])) sprintf("The %s is still running.", label[[1L]]) else
        "Another step is still running."
    })
    # why no step can be applied once the table is normalised (the test the Apply buttons refuse by), or NULL
    normalised <- shiny::reactive({
      history()
      manager <- shiny::isolate(workflow_data$state_manager)
      tryCatch({
        withDIAStateScope(manager, function() assertProtQcHeadNotNormalised(list(state_manager = manager)))
        NULL
      }, prot_qc_input_normalised = function(e) paste("Quality control cannot change a table that has been normalised.",
        "To apply this step, press 'Undo last step' until the normalisation is undone."), error = function(e) NULL)
    })
    states <- shiny::reactive(protQcStepStates(protQcRouteSteps(route()), history(), skipped(),
      protQcNeededSteps(route())))
    design <- shiny::reactive({
      history()
      tryCatch(readProteinIntensityDesignMatrix(workflow_data), error = function(e) NULL)
    })

    # The last refusal or warning of a step, with the history it was said on: it stays until that step is pressed again
    # or another step changes the data.
    session$userData$prot_qc_said <- shiny::reactiveVal(NULL)
    said <- shiny::reactiveVal(NULL)
    shiny::observeEvent(session$userData$prot_qc_said(), {
      said(c(session$userData$prot_qc_said(), list(history = read_history())))
    })
    said_of <- function(step) {
      value <- said()
      if (is.null(value) || !endsWith(value$ns, paste0(step$key, "-")) ||
          !identical(setdiff(history(), step$state), setdiff(value$history, step$state))) return(NULL)
      value
    }

    # What each step was run with: taken at the press, kept once the step's state is new in the history.
    held <- new.env(parent = emptyenv())
    pressed <- new.env(parent = emptyenv())
    used <- shiny::reactiveVal(list())
    undone <- shiny::reactiveVal(character())
    # Duplicate Removal on LFQ and TMT is run by itself when the step before it has just been applied (never on a
    # project just opened or after an Undo, so that Undo gets past it).
    dedup_due <- shiny::reactiveVal(FALSE)
    shiny::observe({
      if (dedup_due() && is.null(busy())) {
        dedup_due(FALSE)
        workflow_data$prot_qc_dedup_due <- (shiny::isolate(workflow_data$prot_qc_dedup_due) %||% 0L) + 1L
      }
    })
    shiny::observeEvent(history(), {
      now <- history()
      manager <- shiny::isolate(workflow_data$state_manager)
      if (!identical(manager, held$manager)) {
        held$manager <- manager
        held$history <- character()
        rm(list = ls(pressed), envir = pressed)
        used(list())
        undone(character())
        # said of the project that was open before
        workflow_data$prot_qc_dedup_unpressed <- FALSE
      }
      before_step <- "protein_intensity_filtered"
      if (shiny::isolate(route()) %in% c("LFQ", "TMT") && length(held$history) && !before_step %in% held$history &&
          identical(utils::tail(now, 1L), before_step)) {
        dedup_due(TRUE)
      }
      gone <- setdiff(held$history, now)
      values <- used()
      values[gone] <- NULL
      for (state in intersect(setdiff(now, held$history), ls(pressed))) values[[state]] <- pressed[[state]]
      # Duplicate Removal: the card names the method its step recorded, also when no press was seen (run by itself on
      # LFQ and TMT, or a session opened again); a method not recorded is not named.
      if ("duplicates_removed" %in% setdiff(now, held$history)) {
        # the record's settings only: `manager$states` would read the tables of every saved state for one word
        values$duplicates_removed <- tryCatch({
          record <- if (inherits(manager, "DIAStateAdapter")) {
            readDIAStateMetadata(manager, getDIAStateReference(manager, "duplicates_removed"))
          } else manager$states$duplicates_removed
          record$config$aggregation_method
        }, error = function(e) NULL)
        if (!is.null(values$duplicates_removed)) values$duplicates_removed <- list(values$duplicates_removed)
      }
      held$history <- now
      used(values)
      undone(setdiff(union(undone(), gone), now))
    })

    lapply(all_steps, function(step) {
      full <- function(part) paste0(step$key, "-", part)
      shiny::observeEvent(input[[full(step$apply)]], {
        assign(step$state, lapply(unname(step$settings), \(name) input[[full(name)]]), envir = pressed)
        said(NULL)
      }, priority = 100)
      shiny::observeEvent(input[[full(step$undo)]], said(NULL), priority = 100)
      registerOmicAction(session, full(step$apply), function() {
        if (step$key == "protein_qc-dpc_quant" && !length(limpaDpcEngineChoices())) {
          return("Neither fastlimpadpc nor limpa is installed.")
        }
        busy()
      }, step$button, output, toggle)
      registerOmicAction(session, full(step$undo), function() {
        history()
        busy() %||% if (is.null(qcUndoPlan(shiny::isolate(workflow_data$state_manager), step$target))) {
          "Nothing to undo on this tab."
        }
      }, "Undo last step", output, toggle)

      shiny::observe({
        # read so that the class and the figure are sent again once the tab is drawn
        input[[full(step$apply)]]
        table <- states()
        quiet <- !identical(table$state[match(step$key, table$key)], "now")
        shinyjs::toggleClass(id = full(step$apply), class = "omic-quiet", condition = quiet)
        shinyjs::toggleClass(id = full("figure"), class = "omic-figure-off", condition = !step$state %in% history())
        shinyjs::toggleClass(id = full("figure"), class = "omic-figure-tall",
          condition = protQcCountsFigureTall(workflow_data$filtering_progress, step$saved))
        # today's text is drawn although "Details" is closed: with the worker the step is over only once it is on the page
        if (step$state %in% history()) {
          tryCatch(shiny::outputOptions(output, full(step$results), suspendWhenHidden = FALSE),
            error = function(e) NULL)
        }
        # the button's own words already say there is nothing to undo: the sentence is left to screen readers
        shinyjs::toggleClass(id = full(paste0(step$undo, "_why")), class = "sr-only",
          condition = is.null(busy()) && is.null(qcUndoPlan(shiny::isolate(workflow_data$state_manager), step$target)))
      })
      output[[full("bar_status")]] <- shiny::renderUI({
        now <- history()
        press <- paste0("Check the settings, then press ", step$button, ".")
        if (!is.null(busy())) return(omicBarStatusUi("running", "Other buttons are paused until it has finished."))
        told <- said_of(step)
        if (!is.null(told)) return(omicBarStatusUi(told$state, told$text))
        if (step$state %in% now) {
          return(omicBarStatusUi("done", "The result is below.",
            word = if (step$state %in% skipped()) "Skipped"))
        }
        keys <- names(protQcRouteSteps(route()))
        if (!is.null(normalised())) return(omicBarStatusUi("not_ready", normalised()))
        table_made <- intersect(c("protein_s4_created", "protein_dpc_quant"), now)
        if (step$group == "peptide_qc" && length(table_made)) {
          return(omicBarStatusUi("not_ready", paste0("This step works on the peptide table, so it belongs before ",
            qcUndoStepTitle(table_made[[1L]]), ". To apply it, press 'Undo last step' until the table is back at the ",
            "peptide steps.")))
        }
        if (step$state %in% undone()) return(omicBarStatusUi("undone", press))
        if (step$key == "protein_qc-rollup" && !is.null(protQcImputationLost(now))) {
          return(omicBarStatusUi("not_ready", protQcImputationLost(now)))
        }
        if (step$key == "protein_qc-rollup" && step$key %in% keys &&
            !all_steps[["peptide_qc-imputation"]]$state %in% now) {
          return(omicBarStatusUi("not_ready", paste("This step needs Imputation first. To keep the missing values,",
            "tick 'Skip imputation' there and apply it.")))
        }
        if (step$key == "protein_qc-dpc_quant" && !length(limpaDpcEngineChoices())) {
          return(omicBarStatusUi("not_ready", "Neither fastlimpadpc nor limpa is installed."))
        }
        if (step$key == "protein_qc-dpc_quant" && !all_steps[["peptide_qc-log2_matrix"]]$state %in% now) {
          return(omicBarStatusUi("not_ready", "This step needs the Log2 Matrix step first."))
        }
        table_step <- intersect(c("protein_qc-rollup", "protein_qc-dpc_quant"), keys)
        if (length(table_step) && step$group == "protein_qc" && match(step$key, keys) > match(table_step, keys) &&
            !all_steps[[table_step]]$state %in% now) {
          return(omicBarStatusUi("not_ready", paste0("This step needs the protein table that ",
            all_steps[[table_step]]$title, " makes.")))
        }
        omicBarStatusUi("ready", press)
      })
      output[[full("card_head")]] <- shiny::renderUI({
        now <- history()
        if (!is.null(busy()) && !step$state %in% now) return(shiny::tags$h3("Running"))
        if (!step$state %in% now) {
          return(shiny::tags$h3(if (step$state %in% undone()) {
            paste0("Undone. Press ", step$button, " to run this step again.")
          } else {
            "No result yet"
          }))
        }
        on_route <- protQcRouteSteps(route())
        # the steps applied before this one, in the order they were applied (it need not be the order of the tabs)
        counts <- protQcCounts(workflow_data$filtering_progress, step,
          protQcSavedNames(utils::head(now, max(0L, match(step$state, now) - 1L)), all_steps))
        headline <- if (step$state %in% skipped()) {
          paste0(step$title, " skipped: no value was filled in.")
        } else {
          paste0(step$title, " done", if (!is.null(counts)) paste0(": ", counts$words), ".")
        }
        last <- identical(step$key, utils::tail(names(on_route), 1L))
        small <- if (step$key == "peptide_qc-sample_filter") {
          at <- match(step$saved, workflow_data$filtering_progress@steps)
          if (!is.na(at)) protQcSmallGroupText(design(), workflow_data$filtering_progress@proteins_per_run[[at]]$Run)
        }
        # a skipped step used none of its settings
        # a session opened again keeps the column the Replicate Filter was run with, though no press was seen here
        unseen <- step$key == "peptide_qc-replicate_filter" && is.null(used()[[step$state]])
        recorded <- if (unseen) workflow_data$qc_params$peptide_qc$replicate_filter$replicate_group_column
        lines <- list(if (!step$state %in% skipped()) protQcSettingsLine(step, used()[[step$state]]),
          if (unseen) paste0("Settings: Replicate Group Column ", recorded %||%
            "replicates (not recorded; the start value when the step was run)", "."),
          if (length(counts$left_out)) paste0("Samples left out: ", paste(counts$left_out, collapse = ", "), "."),
          small,
          if (step$key == "protein_qc-duplicate_removal" && isTRUE(workflow_data$prot_qc_dedup_unpressed)) {
            "No protein ID occurs twice in your table, so this step was recorded without a press; nothing was combined."
          },
          if (last) "This was the last step of Quality control.",
          if (last) qcNotAppliedSentence(now, "proteomics", route(), skipped()))
        shiny::tagList(shiny::tags$h3(headline), lapply(Filter(Negate(is.null), lines), shiny::tags$p))
      })
    })

    # "Undo last step" restores the samples only while this filter is the last step applied.
    output[["peptide_qc-sample_filter-undo_note"]] <- shiny::renderText({
      now <- history()
      state <- all_steps[["peptide_qc-sample_filter"]]$state
      if (!state %in% now || identical(utils::tail(now, 1L), state)) "Undo restores them." else ""
    })

    # The lines that depend on what is entered and on the design.
    own <- function(key, name) input[[paste0(key, "-", name)]]
    output[["peptide_qc-protein_peptide_filter-rule"]] <- shiny::renderUI({
      a <- own("peptide_qc-protein_peptide_filter", "min_peptides_per_protein")
      b <- own("peptide_qc-protein_peptide_filter", "min_peptidoforms_per_protein")
      if (protQcCountsEntered(a, b)) shiny::tags$p(sprintf(paste("A protein group is kept only if it has at least %s",
        "different peptide sequences and at least %s different peptide forms."), a, b),
        if (b >= 2) " So a protein seen as one peptide in one form only is removed; charge states do not count.")
    })
    output[["peptide_qc-intensity_filter-floor"]] <- shiny::renderUI({
      x <- own("peptide_qc-intensity_filter", "intensity_cutoff_percentile")
      shiny::tags$p(sprintf(paste("Sets a low-intensity floor: the value below which the lowest %s of all peptide",
        "intensities fall. A peptide counts as observed in a sample only at or above it."),
        if (length(x) == 1L && is.finite(x)) paste(format(x), "%") else "share"))
    })
    output[["peptide_qc-intensity_filter-design_rule"]] <- shiny::renderUI({
      key <- "peptide_qc-intensity_filter"
      text <- protQcPeptideRuleText(design(), own(key, "min_reps_per_group"), own(key, "min_groups"),
        own(key, "use_strict_mode"))
      one_group <- route() == "DIA" && !isTRUE(own(key, "use_strict_mode")) &&
        identical(input[["peptide_qc-replicate_filter-replicate_group_column"]] %||% "group", "group") &&
        identical(as.numeric(own(key, "min_groups") %||% NA), 1)
      if (!is.null(text)) shiny::tagList(shiny::tags$p(shiny::tags$strong(text)),
        if (one_group) shiny::tags$p(paste("With Min Groups Required 1, a peptide seen in only one condition is kept. In",
          "our simulation with 3 samples per group the share of false findings was then at the 5 % limit (5.0 %, 4.4 to",
          "5.7 %).")))
    })
    output[["protein_qc-replicate_filter-min_groups_note"]] <- shiny::renderUI({
      now <- history()
      # once the filter has run, its result says how many groups it required
      if (all_steps[["protein_qc-replicate_filter"]]$state %in% now) return(NULL)
      # nothing can be applied to a normalised table: the press is refused, so there is no number it would use
      if (!is.null(normalised())) return(NULL)
      key <- "protein_qc-intensity_filter"
      note <- protQcReplicateGroupsNote(workflow_data$state_manager, now, own(key, "min_groups"),
        own(key, "use_strict_mode"))
      if (!is.null(note)) shiny::tags$p(shiny::tags$strong(note))
    })
    output[["protein_qc-intensity_filter-design_rule"]] <- shiny::renderUI({
      key <- "protein_qc-intensity_filter"
      text <- protQcProteinRuleText(design(), own(key, "min_reps_per_group"), own(key, "min_groups"),
        own(key, "use_strict_mode"))
      if (!is.null(text)) shiny::tags$p(shiny::tags$strong(text))
    })
    output[["protein_qc-intensity_filter-route_help"]] <- shiny::renderUI({
      if (route() == "DIA") {
        shiny::tagList(shiny::helpText(PROTEIN_DIA_PEPTIDE_FILTER_SENTENCE),
          shiny::helpText(PROTEIN_DIA_ONE_GROUP_SENTENCE))
      } else {
        shiny::helpText("To keep proteins measured in one group only, set 'Min Groups Required' to 1.")
      }
    })
    output[["peptide_qc-sample_filter-preview"]] <- shiny::renderUI({
      now <- history()
      key <- "peptide_qc-sample_filter"
      progress <- workflow_data$filtering_progress
      if (all_steps[[key]]$state %in% now || !methods::is(progress, "FilteringProgress")) return(NULL)
      peptide <- Filter(\(step) step$group == "peptide_qc", all_steps)
      at <- match(utils::tail(intersect(protQcSavedNames(now, peptide), progress@steps), 1L), progress@steps)
      if (!length(at) || at > length(progress@peptides_per_run)) return(NULL)
      counts <- progress@peptides_per_run[[at]]
      limit <- own(key, "min_peptides_per_sample")
      kept <- if (protQcCountsEntered(limit)) counts$Run[counts$n_peptides >= limit]
      small <- protQcSmallGroupText(design(), kept)
      shiny::tagList(protQcSampleTable(counts, limit),
        if (!is.null(small)) shiny::tags$p(shiny::tags$strong(small)))
    })

    # The columns of the design, to choose from instead of typing. The lists are filled when they are drawn and again
    # for a new design, never because of a choice: a list sent back on a choice can answer itself without end.
    lists <- c("peptide_qc-replicate_filter-replicate_group_column",
      "protein_qc-replicate_filter-protein_grouping_variable", "peptide_qc-imputation-exclusion_column")
    # a reactiveVal set to the value it has wakes nobody, so a choice stops here
    drawn <- shiny::reactiveVal(character())
    shiny::observe(drawn(Filter(\(key) !is.null(input[[key]]), lists)))
    # The column sent to the box and not yet answered by the browser: a list sent meanwhile must not undo it.
    awaited <- new.env(parent = emptyenv())
    shiny::observeEvent(input[[lists[[1L]]]], awaited$column <- NULL, priority = 10)
    shiny::observe({
      table <- design()
      if (is.null(table)) return(invisible(NULL))
      for (key in drawn()) {
        current <- (if (identical(key, lists[[1L]])) awaited$column) %||% shiny::isolate(input[[key]])
        optional <- grepl("exclusion_column$", key)
        # "None" is added after unique(), which drops names
        choices <- c(if (optional) c("None" = ""), unique(c(if (!optional) current, names(table))))
        shiny::updateSelectInput(session, key, choices = choices, selected = current)
      }
    })

    # The Replicate Filter's column starts at what this project holds: the value of an applied or saved step, else its
    # configuration's. Sent after the list above, only when the box holds something else.
    held_column <- shiny::reactiveVal(NULL)
    shiny::observe({
      workflow_data$native_session_restored
      workflow_data$state_update_trigger
      manager <- workflow_data$state_manager
      applied <- "replicate_filtered" %in% tryCatch(shiny::isolate(diaStateHistory(manager)),
        error = function(e) character())
      held_column(protQcReplicateColumn(workflow_data$config_list, workflow_data$qc_params, applied, start = NULL))
    })
    shiny::observe({
      value <- held_column()
      key <- lists[[1L]]
      if (!is.null(value) && key %in% drawn() && !identical(shiny::isolate(input[[key]]), value)) {
        choices <- unique(c(value, names(shiny::isolate(design())) %||% c("group", "replicates")))
        awaited$column <- value
        shiny::updateSelectInput(session, key, choices = choices, selected = value)
      }
    }, priority = -10)

    lapply(c("peptide_qc", "protein_qc"), function(group) {
      output[[paste0(group, "-step_list")]] <- shiny::renderUI({
        table <- states()
        table <- table[startsWith(table$key, paste0(group, "-")), c("value", "n", "state")]
        if (nrow(table)) omicSubStepsUi(table)
      })
    })

    open_tabs <- function() {
      steps <- protQcRouteSteps(route())
      group <- input[[omicGuiProteomicsQc()$tabset_id[[route()]]]]
      inner <- if (identical(group, "Protein QC") || !any(startsWith(names(steps), "peptide_qc-"))) {
        "protein_qc-protein_filter_tabs"
      } else {
        "peptide_qc-peptide_filter_tabs"
      }
      input[[inner]]
    }
    shiny::observe({
      status <- workflow_data$tab_status
      steps <- protQcRouteSteps(route())
      facts <- protQcNextFacts(states(), steps, open_tabs(),
        ready_to_start = identical(status$design_matrix, "complete"), running = !is.null(busy()))
      refused <- Filter(\(step) identical(step$title, open_tabs()) && identical(said_of(step)$state, "refused"), steps)
      # a rollup refused for want of Imputation is not to be pressed again: the line keeps to the step list
      wants <- length(refused) && refused[[1L]]$key == "protein_qc-rollup" &&
        !all_steps[["peptide_qc-imputation"]]$state %in% history()
      if (length(refused) && !wants && is.null(busy())) {
        facts <- list(state = "refused", variant = "failed", button = refused[[1L]]$button, step = refused[[1L]]$title)
      }
      # without a DPC engine the button is off: the line must not ask for a press
      if (identical(facts$state, "ready") && identical(facts$step, "DPC Quantification") &&
          !length(limpaDpcEngineChoices())) {
        facts$variant <- "engine"
      }
      setOmicPageState(workflow_data, "quality_control", facts)
    })
    shiny::observe({
      last <- utils::tail(protQcRouteSteps(route()), 1L)[[1L]]
      shinyjs::toggleClass(selector = "body", class = "msr-prot-qc-ended", condition = last$state %in% history())
    })
    # The next line's "Open step" button.
    shiny::observeEvent(workflow_data$omic_page_go, {
      steps <- protQcRouteSteps(route())
      step <- Filter(\(step) identical(step$title, workflow_data$omic_page_go$step), steps)
      if (!length(step)) return(invisible(NULL))
      step <- step[[1L]]
      shiny::updateTabsetPanel(session, omicGuiProteomicsQc()$tabset_id[[route()]],
        selected = if (step$group == "peptide_qc") "Peptide QC" else "Protein QC")
      shiny::updateTabsetPanel(session, paste0(step$group, "-",
        if (step$group == "peptide_qc") "peptide_filter_tabs" else "protein_filter_tabs"), selected = step$title)
    })
  })
}
