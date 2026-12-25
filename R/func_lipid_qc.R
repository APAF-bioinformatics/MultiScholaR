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

# ============================================================================
# func_lipid_qc.R
# ============================================================================
# Purpose: Lipidomics quality control and filtering functions
#
# This file contains functions for lipidomics QC filtering, including
# intensity filtering, missing value analysis, CV calculations, and
# internal standard metrics. Functions in this file are used by lipidomics
# QC modules and related workflows.
#
# Ownership: lipidomics QC orchestration retained here. Filtering, progress,
# reporting, and support behavior live in func_lipid_qc_* owners.
# ============================================================================

#' @title Helper function for lipid intensity filtering
#' @name lipidIntensityFilteringHelper
#' @description Filter lipids based on an intensity threshold and the proportion of samples below that threshold in a wide-format table.
#' @param assay_table A wide data frame where rows are lipids and columns include a lipid identifier and numeric sample intensities.
#' @param min_lipid_intensity_threshold The calculated minimum intensity value. Lipids in samples below this threshold are considered 'below threshold'.
#' @param lipids_proportion_of_samples_below_cutoff The maximum allowed proportion (0 to 1) of samples where a lipid can be below the threshold. If a lipid exceeds this proportion, it's removed.
#' @param lipid_id_column A string specifying the name of the column containing the unique lipid identifiers.
#' @param sample_columns Optional. The sample columns to count. Without it, every numeric column other than the identifier column is taken as a sample: pass the design's samples when the table holds other numeric columns (retention time, m/z, scores).
#' @param group_labels Optional. The group of each sample column, in the same order as `sample_columns`. A lipid is kept only if at least `min_groups` groups each have a value (not missing) in at least `min_values_per_group` of their samples (in every sample, if the group is smaller). Groups named like "pool" and samples without a group are not counted as groups. With `group_labels`, the proportion is judged within each experimental group (not named like \"pool\", \"QC\" or \"blank\"): a feature is kept when, in at least one such group, fewer than the proportion of that group's samples are below the threshold (a group with no value for the feature cannot keep it). Without it, the proportion is taken over all sample columns. Without it, only lipids with no value in any sample are removed, with a warning.
#' @param min_values_per_group Values required per group (a whole number of at least 1; default 2). Used with `group_labels`.
#' @param min_groups Groups required (a whole number from 1 to the number of groups; default 1). Used with `group_labels`.
#' @param protected_ids Optional. Lipid identifiers kept whatever the two rules decide (the user's supplied RUV controls), unless they have no value in any sample. Without it, no lipid is exempt.
#' @return A filtered wide data frame containing only the lipids that pass the filter.
#' @export
lipidIntensityFilteringHelper <- function(
  assay_table,
  min_lipid_intensity_threshold,
  lipids_proportion_of_samples_below_cutoff,
  lipid_id_column,
  sample_columns = NULL,
  group_labels = NULL,
  min_values_per_group = NULL,
  min_groups = NULL,
  protected_ids = NULL
) {
    # KIT-202 (VAL-118 (1), VAL-130): the columns counted as samples are the ones given; without them, every numeric
    # column except the identifier, with a classed warning naming them (the package always passes them).
    sample_cols <- omicsIntensityFilterHelperColumns(assay_table, lipid_id_column, sample_columns)
    num_samples <- length(sample_cols)

    if (num_samples == 0) {
        warning("No numeric sample columns found in the assay table. Returning original table.")
        return(assay_table)
    }

    sample_values <- as.matrix(assay_table[, sample_cols, drop = FALSE])
    if (any(is.infinite(sample_values) | is.nan(sample_values))) {
        stop("Lipid assay contains non-finite sample intensity values.")
    }

    # KIT-217 (VAL-173 (2)): the per-group count of present values, then today's share (omicsIntensityFilterKeep).
    settings <- omicsIntensityFilterHelperSettings(sample_cols, group_labels, min_values_per_group, min_groups, "lipids")
    keep_rows <- omicsIntensityFilterKeep(sample_values, settings$groups, min_lipid_intensity_threshold,
        lipids_proportion_of_samples_below_cutoff, settings$min_values_per_group, settings$min_groups,
        protected = if (length(protected_ids)) as.character(assay_table[[lipid_id_column]]) %in% protected_ids)

    # Calculate the number of samples below threshold for each lipid
    lipids_below_threshold <- assay_table |>
        # Ensure id column is character for safe rowwise operations if needed
        # mutate({{lipid_id_column}} := as.character({{lipid_id_column}})) |>
        rowwise() |>
        mutate(
            num_below_threshold = sum(c_across(all_of(sample_cols)) < min_lipid_intensity_threshold, na.rm = TRUE),
            proportion_below_threshold = num_below_threshold / num_samples
        ) |>
        ungroup()

    # Filter lipids by the rule's decision (the share below the cutoff, and the per-group count)
    filtered_assay_table <- lipids_below_threshold |>
        dplyr::filter(as.vector(keep_rows)) |>
        # Remove the temporary calculation columns
        dplyr::select(-num_below_threshold, -proportion_below_threshold)

    return(omicsAttachKeptByExemption(filtered_assay_table, as.character(assay_table[[lipid_id_column]]), keep_rows, sample_values))
}
















#' What the lipid filtering figures read from the matrix, per assay (KIT-078: a worker computes it).
#' @param theObject The step's object.
#' @param group_id_col,sample_id_col,lipid_id_col,is_pattern As `updateLipidFiltering`.
#' @return `list(assay_names, metrics_list_this_step, total_lipids)`, or NULL with a warning for an object with no assay.
#' @noRd
computeLipidFilteringMetrics <- function(theObject, group_id_col = NULL, sample_id_col = NULL, lipid_id_col = NULL, is_pattern = NULL) {
    filtering_context <- prepareLipidFilteringContext(
        theObject = theObject,
        group_id_col = group_id_col,
        sample_id_col = sample_id_col,
        lipid_id_col = lipid_id_col,
        is_pattern = is_pattern
    )
    assay_list <- filtering_context$assay_list
    if (length(assay_list) == 0) {
        warning("No assays found in theObject.")
        return(NULL)
    }
    metrics_list_this_step <- purrr::imap(assay_list, function(current_assay_data, current_assay_name) {
        calculateLipidFilteringAssayMetrics(
            current_assay_data = current_assay_data,
            current_assay_name = current_assay_name,
            design_matrix = filtering_context$design_matrix,
            group_id_col = filtering_context$group_id_col,
            sample_id_col = filtering_context$sample_id_col,
            lipid_id_col = filtering_context$lipid_id_col,
            is_pattern = filtering_context$is_pattern,
            sample_columns = filtering_context$sample_columns,
            annotation_column = tryCatch(theObject@annotation_id_column, error = function(e) NA_character_),
            # KIT-172: on log2 values a value of 0 or below is measured, not missing.
            logged = isTRUE(tryCatch(methods::slot(theObject, "args")$log_transformed, error = function(e) FALSE))
        )
    })
    list(assay_names = filtering_context$assay_names, metrics_list_this_step = metrics_list_this_step,
        total_lipids = calculateTotalUniqueLipidsAcrossAssays(assay_list, filtering_context$lipid_id_col))
}

#' @importFrom methods slotNames is
#' @importFrom gridExtra arrangeGrob
#' @importFrom ggplot2 ggsave
#' @importFrom purrr map map_dfr imap imap_dfr walk iwalk
#' @export
updateLipidFiltering <- function(theObject,
                                 step_name,
                                 publication_graphs_dir = NULL,
                                 omics_type = NULL,
                                 time_dir = NULL,
                                 overwrite = FALSE,
                                 return_grid = FALSE,
                                 group_id_col = NULL,
                                 sample_id_col = NULL,
                                 lipid_id_col = NULL,
                                 is_pattern = NULL,
                                 project_dirs = NULL,
                                 experiment_label = NULL,
                                 metrics = NULL) {
    prog_met <- getFilteringProgressLipidomics()
    # KIT-078: under a managed session the worker computes the metrics from the matrix (`computeLipidFilteringMetrics`)
    # and `theObject` is NULL here; the progress and the figures need only the metrics.
    if (is.null(metrics)) {
        metrics <- computeLipidFilteringMetrics(theObject, group_id_col, sample_id_col, lipid_id_col, is_pattern)
    }
    if (is.null(metrics)) {
        return(invisible(NULL))
    }

    filtering_step_outputs <- finalizeLipidFilteringStep(
        prog_met = prog_met,
        step_name = step_name,
        assay_names = metrics$assay_names,
        metrics_list_this_step = metrics$metrics_list_this_step,
        assay_list = NULL,
        lipid_id_col = NULL,
        overwrite = overwrite,
        total_lipids = metrics$total_lipids
    )
    plot_list <- filtering_step_outputs$plot_list

    # --- 9. Directory handling and plot saving --- #
    actual_save_dir <- resolveLipidFilteringPlotSaveDir(
        publication_graphs_dir = publication_graphs_dir,
        omics_type = omics_type,
        time_dir = time_dir,
        project_dirs = project_dirs,
        experiment_label = experiment_label
    )
    saveLipidFilteringPlots(
        plot_list = plot_list,
        step_name = step_name,
        actual_save_dir = actual_save_dir,
        return_grid = return_grid,
        publication_graphs_dir = publication_graphs_dir
    )

    returnLipidFilteringPlots(
        plot_list = plot_list,
        return_grid = return_grid
    )
}
