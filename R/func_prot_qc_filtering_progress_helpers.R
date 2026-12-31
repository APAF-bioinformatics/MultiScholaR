#' Render scalar QC text without retaining the transformation result's S4 payload.
#' @param text Completed result text.
#' @param render_text_fn Existing injectable Shiny renderer.
#' @return A render function owning only the forced scalar text.
#' @noRd
renderPeptideQcResultText <- function(text, render_text_fn) {
  force(text)
  force(render_text_fn)
  render_text_fn(text)
}

# ----------------------------------------------------------------------------
# Ownership of the proteomics filtering_progress object (KIT-013)
# ----------------------------------------------------------------------------
#' Resolve who owns the proteomics `filtering_progress` object.
#' @return The workflow bus the proteomics server registered on the current Shiny session
#'   (`session$userData$workflow_data`); outside a session, or before registration, the
#'   global environment so scripts keep their existing behaviour.
#' @noRd
workflowFilteringProgressOwner <- function() {
  session <- shiny::getDefaultReactiveDomain()
  owner <- if (is.null(session)) NULL else session$userData$workflow_data
  if (is.null(owner)) globalenv() else owner
}

#' Read the owner's `filtering_progress`, or a fresh object when it holds none. In a proteomics session the counts of
#' steps that are no longer in the history are left out, for every reader.
#' @param owner Workflow bus (`reactiveValues` or environment) or the global environment.
#' @param publishing NULL, or the label of the step about to be counted again: its earlier counts are left out too.
#' @return A `FilteringProgress` object.
#' @noRd
readWorkflowFilteringProgress <- function(owner, publishing = NULL) {
  value <- shiny::isolate(owner$filtering_progress)
  if (!methods::is(value, "FilteringProgress")) return(methods::new("FilteringProgress"))
  manager <- shiny::isolate(owner$state_manager)
  # a script's owner has no such history: what it holds is its own
  if (!inherits(manager, "DIAStateAdapter")) return(value)
  trimFilteringProgress(value, diaStateHistory(manager), publishing)
}

#' Store the `filtering_progress` object on its owner.
#' @param owner Workflow bus (`reactiveValues` or environment) or the global environment.
#' @param progress `FilteringProgress` object or NULL.
#' @return The stored value, invisibly.
#' @noRd
writeWorkflowFilteringProgress <- function(owner, progress) {
  owner$filtering_progress <- progress
  invisible(progress)
}

#' The counts a publication starts from: the ones its product carries, else (the background worker is given none) the
#' ones the session holds. Left out: counts of a step that is no longer in the history (Undo, a step to be applied
#' again), and the published step's own earlier counts, so that all its numbers are those of this application.
#' @param manager The session's state manager. @param slots The product's `priorProgress`, or NULL.
#' @param publishing The label of the step being published.
#' @return A `FilteringProgress`.
#' @noRd
workflowPublicationPriorProgress <- function(manager, slots = NULL, publishing = NULL) {
  prior <- if (length(slots)) do.call(methods::new, c(list(Class = "FilteringProgress"), slots))
  if (is.null(prior)) {
    owner <- workflowFilteringProgressOwner()
    # outside a session the owner is the global environment, which belongs to no project
    prior <- if (identical(owner, globalenv())) methods::new("FilteringProgress") else
      readWorkflowFilteringProgress(owner)
  }
  trimFilteringProgress(prior, diaStateHistory(manager), publishing)
}

# The progress label each Quality control and Normalisation step saves its counts under, by the state the step makes.
PROT_QC_STEP_COUNT_LABELS <- c(qvalue_filtered = "2_qval_filtered", protein_peptide_filtered = "3_protein_peptide_filtered",
    precursor_rollup = "4_precursor_rollup", intensity_filtered = "5_intensity_filtered",
    sample_filtered = "6_sample_filtered", replicate_filtered = "7_replicate_filtered", imputed = "8_imputed",
    log2_matrix = "4_log2_matrix", peptide_accession_cleaned = "7_annotation_cleanup",
    protein_s4_created = "9_protein_s4_created", protein_accession_cleaned = "10_protein_accession_cleaned",
    protein_intensity_filtered = "11_protein_intensity_filtered", duplicates_removed = "12_duplicates_removed",
    protein_replicate_filtered = "13_protein_replicate_filtered", protein_dpc_quant = "9_protein_dpc_quant",
    protein_normalised = "10_protein_normalised", peptide_count_filtered = "11_peptide_count_filtered",
    ruv_corrected = "11_RUV_filtered", ruv_covariates = "11_RUV_filtered",
    correlation_filtered = "12_correlation_filtered", correlation_filtered = "12_samplecorr_filtered")

#' Drop the counts of the steps that are not in `history`, and those of the step being published.
#' @param progress A `FilteringProgress`. @param history State names. @param publishing NULL or a step label.
#' @return The `FilteringProgress`, every slot kept parallel to `steps`.
#' @noRd
trimFilteringProgress <- function(progress, history, publishing = NULL) {
  applied <- names(PROT_QC_STEP_COUNT_LABELS) %in% history
  undone <- setdiff(PROT_QC_STEP_COUNT_LABELS[!applied], PROT_QC_STEP_COUNT_LABELS[applied])
  keep <- !progress@steps %in% c(undone, publishing)
  if (all(keep)) return(progress)
  total <- length(progress@steps)
  for (name in methods::slotNames(progress)) {
    value <- methods::slot(progress, name)
    if (length(value) == total) methods::slot(progress, name) <- value[keep]
  }
  progress
}

# ----------------------------------------------------------------------------
# protStepDisplayLabels
# ----------------------------------------------------------------------------
#' The names the Quality Control and Normalisation pages use for the proteomics filtering steps, for the progress
#' figures' axes and legends. Given to the scales as their label function, so the plotted data keep the stored step
#' names. A step with no entry is shown as it is.
#' DRAFT wording for the owner.
#' @param steps A character vector of step names.
#' @return A character vector of the same length.
#' @noRd
protStepDisplayLabels <- function(steps) {
  known <- c(
    "1_Raw_Data" = "Imported", "2_qval_filtered" = "Q-Value Filter", "3_protein_peptide_filtered" = "Protein Evidence",
    "4_precursor_rollup" = "Precursor Rollup", "4_log2_matrix" = "Log2 Matrix", "5_intensity_filtered" = "Intensity Filter",
    "6_sample_filtered" = "Sample Quality", "7_replicate_filtered" = "Replicate Filter",
    "7_annotation_cleanup" = "Peptide Accession Cleanup", "8_imputed" = "Imputation",
    "9_protein_s4_created" = "IQ Protein Rollup", "9_protein_dpc_quant" = "DPC Quantification",
    "10_protein_accession_cleaned" = "Accession Cleanup", "10_protein_normalised" = "Between-Sample Normalisation",
    "11_protein_intensity_filtered" = "Protein Intensity Filter", "11_peptide_count_filtered" = "Peptide Count Filter",
    "11_RUV_filtered" = "Filter after RUV-III", "12_duplicates_removed" = "Duplicate Removal",
    "12_correlation_filtered" = "Correlation Filtering", "12_samplecorr_filtered" = "Correlation Filtering",
    "13_protein_replicate_filtered" = "Protein Replicate Filter", "14_da_published" = "Differential abundance"
  )
  out <- as.character(steps)
  hit <- out %in% names(known)
  out[hit] <- unname(known[out[hit]])
  out
}

# ----------------------------------------------------------------------------
# Readable counts figures: a step's numbers, the titles and the legend fit at 1024 and 1366 pixels wide.
# ----------------------------------------------------------------------------

# Above this many steps the three bar charts cannot stand side by side: on screen they are stacked in a taller figure.
PROT_COUNTS_LONG_STEPS <- 4L

#' The number above each bar. It is turned upright when it is wider than the room of one bar; there is room above the
#' tallest bar either way.
#' @param mapping The label mapping. @param values The plotted numbers. @param steps The number of steps.
#' @param panels How many bar charts stand side by side.
#' @return A list of ggplot layers and scales.
#' @noRd
protCountsNumbers <- function(mapping, values, steps, panels) {
  # pixels for one bar in the narrowest place (the Correlation Filtering tab at 1024 pixels): a long figure is read
  # stacked (or in the wide saved copy), a short one at a third of the page
  room <- (if (panels == 1L || steps > PROT_COUNTS_LONG_STEPS) 250 else 100) / steps
  turned <- 7 * max(0L, nchar(as.character(values[!is.na(values)]))) > room
  list(
    if (turned) ggplot2::geom_text(mapping, angle = 90, hjust = -0.15, vjust = 0.5, size = 3) else
      ggplot2::geom_text(mapping, vjust = -0.5, size = 4),
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, if (turned) 0.3 else 0.12)))
  )
}

#' A line chart's legend kept clear of the edge; with many steps, whose colours grow alike, neighbouring steps also
#' have different point shapes.
#' @noRd
protCountsStepLegend <- function(plot, steps) {
  plot <- plot + ggplot2::theme(plot.margin = ggplot2::margin(5.5, 16, 5.5, 5.5))
  # beside the legend of a narrow figure the axis title needs two lines
  plot$labels$x <- sub("Run ID ", "Run ID\n", plot$labels$x, fixed = TRUE)
  if (length(steps) <= PROT_COUNTS_LONG_STEPS) return(plot)
  plot + ggplot2::aes(shape = factor(step, levels = steps)) + ggplot2::labs(shape = "Step") +
    ggplot2::scale_shape_manual(values = rep_len(c(16, 17, 15, 3, 8), length(steps)), labels = protStepDisplayLabels)
}

#' A bar chart with its title on as many lines as `width` characters need.
#' @noRd
protCountsTitle <- function(plot, width, size = NULL) {
  plot$labels$title <- paste(strwrap(plot$labels$title, width), collapse = "\n")
  # side by side on screen: smaller, and using the chart's whole width, not only the part right of its axis
  if (is.null(size)) plot else
    plot + ggplot2::theme(plot.title = ggplot2::element_text(size = size), plot.title.position = "plot")
}

#' The height, in pixels, of the picture under the correlation filter (the final data's PCA above this counts figure):
#' 500 pixels leave the charts too little room to hold their numbers.
#' @noRd
protCountsFinalHeight <- function(grid) if (isTRUE(attr(grid, "tall"))) 2000 else 1300

#' The five charts as one figure: three bar charts side by side above the two line charts, or, `stacked`, one below
#' the other.
#' @noRd
protCountsGrid <- function(bars, lines, stacked) {
  if (stacked) {
    # beside its long legend a line chart is narrow: its title wraps sooner, or it runs into the legend's title
    return(do.call(gridExtra::arrangeGrob, c(lapply(bars, protCountsTitle, width = 40),
      lapply(lines, protCountsTitle, width = 20), list(ncol = 1))))
  }
  gridExtra::arrangeGrob(gridExtra::arrangeGrob(grobs = bars, ncol = 3), gridExtra::arrangeGrob(lines[[1]], ncol = 1),
    gridExtra::arrangeGrob(lines[[2]], ncol = 1), heights = c(1, 1, 1))
}

# ----------------------------------------------------------------------------
# updateProteinFiltering
# ----------------------------------------------------------------------------
#' @title Update and Visualize Filtering Progress
#' @description Tracks and visualizes the impact of filtering steps on peptide
#'   and protein counts. Updates a global `FilteringProgress` object and optionally
#'   saves plots summarizing the changes. Handles both peptide-level and
#'   protein-level data inputs.
#'
#' @details
#' This function acts as a central hub for monitoring data reduction throughout
#' a filtering workflow. It performs the following actions:
#' \itemize{
#'   \item Initializes or retrieves a global S4 object named `filtering_progress`
#'     of class `FilteringProgress`.
#'   \item Calculates key metrics (total unique proteins, proteins per run,
#'     total unique peptides, peptides per protein distribution, peptides per run)
#'     based on the input `data`. Peptide metrics are only calculated or updated
#'     if `data` is identified as peptide-level data. For protein-level data,
#'     peptide metrics from the last peptide step (if any) are carried forward or
#'     initialized as empty/NA.
#'   \item Adds or updates these metrics in the `filtering_progress` object
#'     under the specified `step_name`.
#'   \item Generates summary plots using `ggplot2`:
#'     \itemize{
#'       \item Bar plot of total unique proteins per step.
#'       \item Bar plot of total unique peptides per step (or placeholder if only protein data).
#'       \item Box plot of peptides per protein distribution per step (or placeholder).
#'       \item Line plot of proteins per run across steps.
#'       \item Line plot of peptides per run across steps (or placeholder).
#'     }
#'   \item If `omic_type` and `experiment_label` are provided and valid paths can be
#'     derived from the global `project_dirs` object, the generated plots are saved
#'     as PNG files into the derived `time_dir`. Warnings are issued if paths cannot be
#'     derived or if `project_dirs` is not found.
#'   \item If `return_grid` is `TRUE`, arranges the plots into a single grid using
#'     `gridExtra` and returns the grid object (grob). Also saves this combined grid
#'     if plot saving is enabled.
#'   \item If `return_grid` is `FALSE` (default), prints each plot individually
#'     and returns the list of plot objects invisibly.
#' }
#'
#' **Important:** This function reads and updates the `filtering_progress` object
#' held by `progress_owner`. In the application that owner is the proteomics
#' workflow bus (`workflow_data$filtering_progress`, KIT-013); in a script it is the
#' calling session's global environment, as before. For saving plots, it depends on
#' the `project_dirs` argument (or the global `project_dirs` object populated by
#' `setupDirectories()`) and the successful derivation of `time_dir` from it using
#' `omic_type` and `experiment_label`.
#'
#' @param data The input data object. Can be a data frame (expected to conform
#'   to typical peptide or protein quantification structures) or an S4 object
#'   containing relevant slots (e.g., inheriting from `SummarizedExperiment`).
#'   The function attempts to automatically detect if it\'s peptide or protein data.
#' @param step_name A character string uniquely identifying the current filtering
#'   step (e.g., "InitialData", "FilteredByQuality", "Normalized"). This name is
#'   used for tracking in the `filtering_progress` object and plot labels.
#' @param omic_type Optional character string. The type of omics data
#'   (e.g., "proteomics", "metabolomics"). Used with `experiment_label` to
#'   derive save paths from the global `project_dirs` object. If `NULL` (default)
#'   or `experiment_label` is `NULL`, plots are not saved.
#' @param experiment_label Optional character string. The specific experiment
#'   label (e.g., "workshop_data"). Used with `omic_type` to derive save paths
#'   from the global `project_dirs` object. If `NULL` (default) or `omic_type`
#'   is `NULL`, plots are not saved.
#' @param overwrite Logical. If `TRUE`, allows overwriting an existing entry for
#'   `step_name` in the `filtering_progress` object. If `FALSE` (default) and
#'   `step_name` already exists, the function will stop with an error.
#' @param return_grid Logical. If `TRUE`, returns a single combined plot grid
#'   object created with `gridExtra::grid.arrange()`. If `FALSE` (default), prints
#'   individual plots and returns an invisible list of the ggplot objects.
#'
#' @return If `return_grid` is `TRUE`, returns a `grob` object (a grid graphical object).
#'   If `return_grid` is `FALSE`, returns an invisible list containing the individual
#'   `ggplot` objects (`proteins_total`, `proteins_per_run`, `peptides_total`,
#'   `peptides_per_protein`, `peptides_per_run`). Has side effects: modifies the
#'   global `filtering_progress` object and potentially saves plots to disk if
#'   `omic_type` and `experiment_label` are provided and paths are valid.
#'
#' @importFrom ggplot2 ggplot aes geom_bar geom_text labs theme_minimal theme element_text element_blank geom_line geom_point scale_color_manual annotate theme_void geom_boxplot coord_cartesian ggsave
#' @importFrom dplyr bind_rows mutate group_by ungroup %>%
#' @importFrom forcats fct_reorder
#' @importFrom gridExtra arrangeGrob grid.arrange
#' @importFrom methods slotNames new is
#' @importFrom stats quantile
#' @importFrom multidplyr partition new_cluster cluster_library
#' @importFrom future plan
#'
#' @export
#' @param formats,project_dirs Runtime inputs used by this function; see the usage section for accepted values.
#' @param progress_owner Owner of the `filtering_progress` object: the proteomics workflow bus
#'   (`reactiveValues` or environment with a `filtering_progress` field) or, for scripts, the
#'   global environment. The default resolves the bus registered on the current Shiny session,
#'   else the global environment.
updateProteinFiltering <- function(data, step_name,
                                   omic_type = NULL, experiment_label = NULL,
                                   overwrite = FALSE, return_grid = FALSE,
                                   formats = c("png", "pdf"),
                                   project_dirs = NULL,
                                   progress_owner = workflowFilteringProgressOwner()) {
  # Get the owner's current filtering_progress object (a fresh one when none is held yet)
  filtering_progress <- readWorkflowFilteringProgress(progress_owner, publishing = if (overwrite) step_name)

  # DEBUG66: Memory check
  message(sprintf("   [updatePeptideFiltering] Step Name: %s", step_name))
  message(sprintf("   [updatePeptideFiltering] filtering_progress size: %s", format(object.size(filtering_progress), units = "auto")))
  gc()

  # Path derivation and save_plots logic
  derived_time_dir <- NULL
  save_plots <- FALSE

  if (!is.null(omic_type) && !is.null(experiment_label)) {
    # Check if project_dirs is provided as argument or exists in Global Env
    project_dirs_to_use <- if (!is.null(project_dirs)) {
      project_dirs
    } else if (exists("project_dirs", envir = .GlobalEnv)) {
      get("project_dirs", envir = .GlobalEnv)
    } else {
      NULL
    }

    if (is.null(project_dirs_to_use)) {
      warning("Object 'project_dirs' not found (neither as argument nor in Global Env). Plots will not be saved. Ensure 'setupDirectories()' has been run.")
    } else {
      project_dirs_global <- project_dirs_to_use
      omic_project_key <- paste0(omic_type, "_", experiment_label)

      if (!omic_project_key %in% names(project_dirs_global)) {
        warning(paste0("Entry for \'", omic_project_key, "\' not found in global \'project_dirs\'. Plots will not be saved."))
      } else {
        current_project_paths <- project_dirs_global[[omic_project_key]]
        if (is.null(current_project_paths)) {
          warning(paste0("Entry for \'", omic_project_key, "\' in global \'project_dirs\' is NULL. Plots will not be saved."))
        } else {
          derived_publication_graphs_dir <- current_project_paths$publication_graphs_dir
          temp_time_dir <- current_project_paths$time_dir

          if (is.null(temp_time_dir) || !is.character(temp_time_dir) || length(temp_time_dir) != 1 ||
            is.null(derived_publication_graphs_dir) || !is.character(derived_publication_graphs_dir) || length(derived_publication_graphs_dir) != 1) {
            warning(paste0(
              "\'time_dir\' or \'publication_graphs_dir\' is missing, not a character string, or not a single path for \'", omic_project_key,
              "\' in global \'project_dirs\'. Plots will not be saved."
            ))
          } else {
            if (!dir.exists(temp_time_dir)) {
              warning(paste0(
                "The derived \'time_dir\' (", temp_time_dir, ") for \'", omic_project_key,
                "\' does not exist. Plots will not be saved. Ensure directories are created via setupDirectories()."
              ))
            } else {
              derived_time_dir <- temp_time_dir
              save_plots <- TRUE
              message(paste0("Plots will be saved to: ", derived_time_dir))
            }
          }
        }
      }
    }
  } else {
    # Message if omic_type/label are missing and saving might have been expected
    if (return_grid && (is.null(omic_type) || is.null(experiment_label))) {
      message("omic_type and/or experiment_label not provided. Plots will not be saved.")
    }
  }

  # Determine if we\'re working with protein_quant_table
  saved_summary <- inherits(data, "DIAFilteringSummary")
  is_protein_quant <- if (saved_summary) data$is_protein_quant else if (isS4(data)) {
    "protein_quant_table" %in% slotNames(data)
  } else {
    # For data frames, check if it looks like a protein quant table
    if ("Protein.Ids" %in% names(data)) {
      all(sapply(data[setdiff(names(data), "Protein.Ids")], is.numeric))
    } else {
      FALSE
    }
  }

  # Calculate protein metrics (always done)
  protein_count <- if (saved_summary) data$proteins else countUniqueProteins(data)
  proteins_per_run <- if (saved_summary) data$proteins_per_run else countProteinsPerRun(data)

  # Ensure consistent data types in proteins_per_run
  proteins_per_run$Run <- as.character(proteins_per_run$Run)
  proteins_per_run$n_proteins <- as.numeric(proteins_per_run$n_proteins)

  # Update filtering progress based on data type
  if (step_name %in% filtering_progress@steps) {
    if (!overwrite) {
      stop("Step name \'", step_name, "\' already exists. Use overwrite = TRUE to replace it.")
    }
    idx <- which(filtering_progress@steps == step_name)

    # Always update protein metrics
    filtering_progress@proteins[idx] <- protein_count
    filtering_progress@proteins_per_run[[idx]] <- proteins_per_run

    if (!is_protein_quant) {
      # Update peptide metrics only for peptide data
      filtering_progress@total_peptides[idx] <- if (saved_summary) data$total_peptides else calcTotalPeptides(data)
      peptides_per_protein <- if (saved_summary) data$peptides_per_protein else calcPeptidesPerProtein(data)
      peptides_per_run <- if (saved_summary) data$peptides_per_run else countPeptidesPerRun(data)

      # Ensure consistent data types
      peptides_per_protein$Protein.Ids <- as.character(peptides_per_protein$Protein.Ids)
      peptides_per_protein$n_peptides <- as.numeric(peptides_per_protein$n_peptides)

      peptides_per_run$Run <- as.character(peptides_per_run$Run)
      peptides_per_run$n_peptides <- as.numeric(peptides_per_run$n_peptides)

      filtering_progress@peptides_per_protein[[idx]] <- peptides_per_protein
      filtering_progress@peptides_per_run[[idx]] <- peptides_per_run
    }
  } else {
    filtering_progress@steps <- c(filtering_progress@steps, step_name)
    filtering_progress@proteins <- c(filtering_progress@proteins, protein_count)
    filtering_progress@proteins_per_run <- c(
      filtering_progress@proteins_per_run,
      list(proteins_per_run)
    )

    if (!is_protein_quant) {
      # Add peptide metrics only for peptide data
      filtering_progress@total_peptides <- c(
        filtering_progress@total_peptides,
        if (saved_summary) data$total_peptides else calcTotalPeptides(data)
      )

      peptides_per_protein <- if (saved_summary) data$peptides_per_protein else calcPeptidesPerProtein(data)
      peptides_per_run <- if (saved_summary) data$peptides_per_run else countPeptidesPerRun(data)

      # Ensure consistent data types
      peptides_per_protein$Protein.Ids <- as.character(peptides_per_protein$Protein.Ids)
      peptides_per_protein$n_peptides <- as.numeric(peptides_per_protein$n_peptides)

      peptides_per_run$Run <- as.character(peptides_per_run$Run)
      peptides_per_run$n_peptides <- as.numeric(peptides_per_run$n_peptides)

      filtering_progress@peptides_per_protein <- c(
        filtering_progress@peptides_per_protein,
        list(peptides_per_protein)
      )
      filtering_progress@peptides_per_run <- c(
        filtering_progress@peptides_per_run,
        list(peptides_per_run)
      )
    } else {
      # For protein data, maintain existing peptide metrics or add NA/empty entries
      if (length(filtering_progress@total_peptides) > 0) {
        # KIT-329: the peptides of the earlier step, kept to the proteins this step still holds (a protein step that
        # removes proteins, such as the peptide-count filter, removes their peptides from the totals too). A summary
        # without its protein ids, or whose ids match none of the table's, carries the earlier step forward as before.
        carried_total <- filtering_progress@total_peptides[length(filtering_progress@total_peptides)]
        carried_table <- filtering_progress@peptides_per_protein[[length(filtering_progress@peptides_per_protein)]]
        retained_ids <- if (saved_summary) data$protein_ids else NULL
        if (length(retained_ids) && is.data.frame(carried_table) && nrow(carried_table)) {
          carried_keys <- as.character(carried_table$Protein.Ids)
          cleanKey <- function(x) normalizeUniprotAccession(x, remove_isoform = TRUE)
          # Decided per row: a row stays when its key is a retained group (isoform suffixes stripped on both sides) or,
          # after the peptide-level accession cleanup (DIA with limpa) re-keyed the peptides by one accession per group,
          # when its accession is an entry of a retained group (a shared accession can keep a row of a removed group,
          # so the total is an upper bound there).
          # The carried keys are read like the retained ids (count-prefixed group text, as on the DIA route with iq).
          carried_keys <- normaliseProteinGroupText(carried_keys)
          retained_ids <- normaliseProteinGroupText(retained_ids)
          entries <- unlist(strsplit(retained_ids, ";", fixed = TRUE))
          entries <- unique(cleanKey(entries[!startsWith(entries, "REV__")]))
          direct <- carried_keys %in% retained_ids | cleanKey(carried_keys) %in% cleanKey(retained_ids)
          via_entries <- vapply(strsplit(carried_keys, ";", fixed = TRUE), \(k) any(cleanKey(k) %in% entries), logical(1))
          # A row without a key (NA) cannot be told from a removed protein: it stays, so the total is an upper bound.
          keep <- direct | via_entries | is.na(carried_keys)
          if (any(keep)) {
            carried_table <- carried_table[keep, , drop = FALSE]
            carried_total <- sum(carried_table$n_peptides)
          }
        }
        filtering_progress@total_peptides <- c(
          filtering_progress@total_peptides,
          carried_total
        )
        filtering_progress@peptides_per_protein <- c(
          filtering_progress@peptides_per_protein,
          list(carried_table)
        )
        filtering_progress@peptides_per_run <- c(
          filtering_progress@peptides_per_run,
          filtering_progress@peptides_per_run[length(filtering_progress@peptides_per_run)]
        )
      } else {
        filtering_progress@total_peptides <- c(filtering_progress@total_peptides, NA_integer_)
        filtering_progress@peptides_per_protein <- c(
          filtering_progress@peptides_per_protein,
          list(data.frame(
            Protein.Ids = character(),
            n_peptides = integer()
          ))
        )
        filtering_progress@peptides_per_run <- c(
          filtering_progress@peptides_per_run,
          list(data.frame(
            Run = character(),
            n_peptides = integer()
          ))
        )
      }
    }
  }

  # Hand the updated filtering_progress object back to its owner
  writeWorkflowFilteringProgress(progress_owner, filtering_progress)

  step_count <- length(filtering_progress@steps)
  bar_panels <- if (!is_protein_quant || !all(is.na(filtering_progress@total_peptides))) 3L else 1L

  # Create base protein count plot (always shown)
  message("   [updateProteinFiltering] Generating P1 (Protein Count Bar)...")
  p1 <- ggplot(data.frame(
    step = factor(filtering_progress@steps, levels = filtering_progress@steps),
    proteins = filtering_progress@proteins
  ), aes(x = step, y = proteins)) +
    geom_bar(stat = "identity", fill = "steelblue", width = 0.7) +
    protCountsNumbers(aes(label = proteins), filtering_progress@proteins, step_count, bar_panels) +
    scale_x_discrete(labels = protStepDisplayLabels) +
    labs(
      title = "Number of Proteins",
      x = "Filtering Step",
      y = "Unique Proteins"
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid.major.x = element_blank()
    )

  # Create proteins per run plot (always shown)
  message("   [updateProteinFiltering] Generating P4 (Proteins Per Run Line)...")
  # First ensure all data frames in the list have consistent column types
  proteins_per_run_list <- lapply(filtering_progress@proteins_per_run, function(df) {
    df$Run <- as.character(df$Run)
    df$n_proteins <- as.numeric(df$n_proteins)
    return(df)
  })

  message(sprintf("      [P4] Binding %d data frames...", length(proteins_per_run_list)))
  p4_data <- bind_rows(proteins_per_run_list, .id = "step")
  message(sprintf("      [P4] Combined data rows: %d", nrow(p4_data)))

  p4 <- p4_data |>
    mutate(step = filtering_progress@steps[as.numeric(step)]) |>
    group_by(Run) |>
    mutate(avg_proteins = mean(n_proteins)) |>
    ungroup() |>
    # Run is already character from our preprocessing
    mutate(Run = fct_reorder(Run, avg_proteins)) |>
    ggplot(aes(
      x = Run, y = n_proteins,
      group = step,
      color = factor(step, levels = filtering_progress@steps)
    )) +
    geom_line() +
    geom_point() +
    labs(
      title = "Proteins per Run",
      x = "Run ID (ordered by average protein count)",
      y = "Number of Proteins",
      color = "Step"
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid.major.x = element_blank()
    ) +
    scale_color_manual(values = get_color_palette(length(filtering_progress@steps), "steelblue"), labels = protStepDisplayLabels)

  message("   [updateProteinFiltering] P4 Generated.")

  # Initialize peptide plots
  if (is_protein_quant) {
    # For protein data, create empty placeholder plots if no peptide data exists
    if (all(is.na(filtering_progress@total_peptides))) {
      p2 <- p3 <- p5 <- ggplot() +
        annotate("text",
          x = 0.5, y = 0.5,
          label = "No peptide data available for protein quantification data"
        ) +
        theme_void()
    } else {
      # If peptide data exists from previous steps, create plots with existing data
      p2 <- ggplot(data.frame(
        step = factor(filtering_progress@steps, levels = filtering_progress@steps),
        total_peptides = filtering_progress@total_peptides
      ), aes(x = step, y = total_peptides)) +
        geom_bar(stat = "identity", fill = "forestgreen", width = 0.7) +
        protCountsNumbers(aes(label = total_peptides), filtering_progress@total_peptides, step_count, bar_panels) +
        scale_x_discrete(labels = protStepDisplayLabels) +
        labs(
          title = "Total Unique Peptides (from last peptide data)",
          x = "Filtering Step",
          y = "Unique Peptides"
        ) +
        theme_minimal() +
        theme(
          axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid.major.x = element_blank()
        )

      # Ensure consistent data types in peptides_per_protein list
      peptides_per_protein_list <- lapply(filtering_progress@peptides_per_protein, function(df) {
        if (nrow(df) > 0) {
          df$Protein.Ids <- as.character(df$Protein.Ids)
          df$n_peptides <- as.numeric(df$n_peptides)
        }
        return(df)
      })

      p3 <- ggplot() +
        geom_boxplot(
          data = bind_rows(peptides_per_protein_list, .id = "step") |>
            mutate(step = filtering_progress@steps[as.numeric(step)]),
          aes(
            x = factor(step, levels = filtering_progress@steps),
            y = n_peptides
          ),
          fill = "darkred",
          alpha = 0.5,
          outlier.shape = NA
        ) +
        scale_x_discrete(labels = protStepDisplayLabels) +
        labs(
          title = "Peptides per Protein Distribution (from last peptide data)",
          x = "Filtering Step",
          y = "Number of Peptides"
        ) +
        theme_minimal() +
        theme(
          axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid.major.x = element_blank()
        ) +
        coord_cartesian(
          ylim = c(
            0,
            quantile(bind_rows(peptides_per_protein_list)$n_peptides, 0.95)
          )
        )

      # Ensure consistent data types in peptides_per_run list
      peptides_per_run_list <- lapply(filtering_progress@peptides_per_run, function(df) {
        if (nrow(df) > 0) {
          df$Run <- as.character(df$Run)
          df$n_peptides <- as.numeric(df$n_peptides)
        }
        return(df)
      })

      p5 <- bind_rows(peptides_per_run_list, .id = "step") |>
        mutate(step = filtering_progress@steps[as.numeric(step)]) |>
        group_by(Run) |>
        mutate(avg_peptides = mean(n_peptides)) |>
        ungroup() |>
        # Run is already character from our preprocessing
        mutate(Run = fct_reorder(Run, avg_peptides)) |>
        ggplot(aes(
          x = Run, y = n_peptides,
          group = step,
          color = factor(step, levels = filtering_progress@steps)
        )) +
        geom_line() +
        geom_point() +
        labs(
          title = "Peptides per Run (from last peptide data)",
          x = "Run ID (ordered by average peptide count)",
          y = "Number of Peptides",
          color = "Step"
        ) +
        theme_minimal() +
        theme(
          axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid.major.x = element_blank()
        ) +
        scale_color_manual(values = get_color_palette(length(filtering_progress@steps), "forestgreen"), labels = protStepDisplayLabels)
    }
  } else {
    # For peptide data, create normal plots
    p2 <- ggplot(data.frame(
      step = factor(filtering_progress@steps, levels = filtering_progress@steps),
      total_peptides = filtering_progress@total_peptides
    ), aes(x = step, y = total_peptides)) +
      geom_bar(stat = "identity", fill = "forestgreen", width = 0.7) +
      protCountsNumbers(aes(label = total_peptides), filtering_progress@total_peptides, step_count, bar_panels) +
      scale_x_discrete(labels = protStepDisplayLabels) +
      labs(
        title = "Total Unique Peptides",
        x = "Filtering Step",
        y = "Unique Peptides"
      ) +
      theme_minimal() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major.x = element_blank()
      )

    # Ensure consistent data types in peptides_per_protein list
    peptides_per_protein_list <- lapply(filtering_progress@peptides_per_protein, function(df) {
      if (nrow(df) > 0) {
        df$Protein.Ids <- as.character(df$Protein.Ids)
        df$n_peptides <- as.numeric(df$n_peptides)
      }
      return(df)
    })

    p3 <- ggplot() +
      geom_boxplot(
        data = bind_rows(peptides_per_protein_list, .id = "step") |>
          mutate(step = filtering_progress@steps[as.numeric(step)]),
        aes(
          x = factor(step, levels = filtering_progress@steps),
          y = n_peptides
        ),
        fill = "darkred",
        alpha = 0.5,
        outlier.shape = NA
      ) +
      scale_x_discrete(labels = protStepDisplayLabels) +
      labs(
        title = "Peptides per Protein Distribution",
        x = "Filtering Step",
        y = "Number of Peptides"
      ) +
      theme_minimal() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major.x = element_blank()
      ) +
      coord_cartesian(
        ylim = c(
          0,
          quantile(bind_rows(peptides_per_protein_list)$n_peptides, 0.95)
        )
      )

    # Ensure consistent data types in peptides_per_run list
    peptides_per_run_list <- lapply(filtering_progress@peptides_per_run, function(df) {
      if (nrow(df) > 0) {
        df$Run <- as.character(df$Run)
        df$n_peptides <- as.numeric(df$n_peptides)
      }
      return(df)
    })

    p5 <- bind_rows(peptides_per_run_list, .id = "step") |>
      mutate(step = filtering_progress@steps[as.numeric(step)]) |>
      group_by(Run) |>
      mutate(avg_peptides = mean(n_peptides)) |>
      ungroup() |>
      # Run is already character from our preprocessing
      mutate(Run = fct_reorder(Run, avg_peptides)) |>
      ggplot(aes(
        x = Run, y = n_peptides,
        group = step,
        color = factor(step, levels = filtering_progress@steps)
      )) +
      geom_line() +
      geom_point() +
      labs(
        title = "Peptides per Run",
        x = "Run ID (ordered by average peptide count)",
        y = "Number of Peptides",
        color = "Step"
      ) +
      theme_minimal() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major.x = element_blank()
      ) +
      scale_color_manual(values = get_color_palette(length(filtering_progress@steps), "forestgreen"), labels = protStepDisplayLabels)
  }

  if (bar_panels == 3L) {
    p4 <- protCountsStepLegend(p4, filtering_progress@steps)
    p5 <- protCountsStepLegend(p5, filtering_progress@steps)
  } else {
    p4 <- protCountsStepLegend(p4, filtering_progress@steps)
  }

  # Create plot list based on data type
  plot_list <- list(
    proteins_total = p1,
    proteins_per_run = p4,
    peptides_total = p2,
    peptides_per_protein = p3,
    peptides_per_run = p5
  )

  # Save plots if derived_time_dir is valid and save_plots is TRUE
  if (save_plots) {
    message(sprintf("   [updateProteinFiltering] Saving individual plots to %s in formats: %s...", derived_time_dir, paste(formats, collapse = ", ")))
    for (plot_name in names(plot_list)) {
      message(sprintf("      Saving %s...", plot_name))
      for (fmt in formats) {
        filename <- file.path(
          derived_time_dir,
          sprintf("%s_%s.%s", step_name, plot_name, fmt)
        )
        saved <- tryCatch(
          {
            saveFigureFile(filename,
              plot = plot_list[[plot_name]],
              width = 10,
              height = 8,
              dpi = 300
            )
            TRUE
          },
          error = function(e) {
            message(sprintf("Warning: Failed to save %s as %s: %s", plot_name, fmt, e$message))
            FALSE
          }
        )
        # KIT-052: a device can fail with a warning only and leave no file; that is an error here.
        if (saved) checkWorkflowFigureFiles(filename)
      }
    }
  }

  # Return/display plots based on return_grid parameter
  if (return_grid) {
    message("   [updateProteinFiltering] Generating final grid...")
    message(sprintf("      Memory before grid: %s", format(sum(gc()[, 2]), units = "auto")))

    tryCatch(
      {
        if (!is_protein_quant || !all(is.na(filtering_progress@total_peptides))) {
          # Create full grid with all plots if peptide data exists
          message("      Combining all 5 plots...")
          # arrangeGrob does not draw, so nothing is rendered twice. The saved copy is wide and keeps the three bar
          # charts side by side; on screen a long history is stacked (`tall` asks the page for the taller figure).
          tall <- step_count > PROT_COUNTS_LONG_STEPS
          saved_grid <- protCountsGrid(lapply(list(p1, p2, p3), protCountsTitle, width = 34), list(p4, p5), FALSE)
          grid_plot <- if (tall) protCountsGrid(list(p1, p2, p3), list(p4, p5), TRUE) else
            protCountsGrid(lapply(list(p1, p2, p3), protCountsTitle, width = 20, size = 12),
              lapply(list(p4, p5), protCountsTitle, width = 40), FALSE)
          attr(grid_plot, "tall") <- tall
        } else {
          # For protein_quant_table without peptide data, only show protein plots
          message("      Combining protein plots (p1, p4)...")
          grid_plot <- gridExtra::arrangeGrob(
            p1,
            p4,
            ncol = 1,
            heights = c(1, 1)
          )
          saved_grid <- grid_plot
        }

        message(sprintf("      Memory after grid creation: %s", format(sum(gc()[, 2]), units = "auto")))

        # Save the grid if derived_time_dir is valid and save_plots is TRUE
        if (save_plots) {
          message(sprintf("      Saving combined grid plot in formats: %s...", paste(formats, collapse = ", ")))
          for (fmt in formats) {
            filename <- file.path(
              derived_time_dir,
              sprintf("%s_combined_plots.%s", step_name, fmt)
            )
            saveFigureFile(filename,
              plot = saved_grid,
              width = 15,
              height = if (!is_protein_quant || !all(is.na(filtering_progress@total_peptides))) 18 else 12,
              dpi = 300
            )
            checkWorkflowFigureFiles(filename)
          }
        }

        if (!is.null(grid_plot)) {
          gridExtra::grid.arrange(grid_plot)
        }
        return(invisible(grid_plot))
      },
      error = function(e) {
        # KIT-052: an unwritten figure is not a grid that could not be drawn; it stays an error.
        if (inherits(e, "workflow_figure_unwritten")) stop(e)
        message(sprintf("ERROR in grid generation: %s", e$message))
        return(NULL)
      }
    )
  } else {
    # Print each plot individually
    message("   [updateProteinFiltering] Printing individual plots...")
    for (plot_obj in plot_list) {
      print(plot_obj)
    }
    # Return the list invisibly
    invisible(plot_list)
  }
}

#' Calculate existing peptide progress counts from one accepted SQL population.
#' @param connection Action-owned database lease.
#' @param relation Internal relation name containing the accepted biological rows.
#' @return Bounded display quantities with the same populations as the R counters.
#' @noRd
summarizeDIAFilteringQuery <- function(connection, relation) {
    relation <- as.character(DBI::dbQuoteIdentifier(connection, relation))
    count <- function(columns) as.integer(DBI::dbGetQuery(connection,
        paste0("SELECT count(*) AS n FROM (SELECT DISTINCT ",
            paste(DBI::dbQuoteIdentifier(connection, columns), collapse = ", "),
            " FROM ", relation, ")"))$n)
    grouped <- function(group, value, name) {
        group <- as.character(DBI::dbQuoteIdentifier(connection, group))
        value <- as.character(DBI::dbQuoteIdentifier(connection, value))
        sql <- paste0("SELECT ", group, ", CAST(count(DISTINCT ", value,
            ") + CASE WHEN count(*) > count(", value, ") THEN 1 ELSE 0 END AS INTEGER) AS ",
            DBI::dbQuoteIdentifier(connection, name), " FROM ", relation,
            " GROUP BY ", group, " ORDER BY ", group, " NULLS LAST")
        rows <- DBI::dbGetQuery(connection, paste0("SELECT count(*) AS n FROM (", sql, ")"))$n
        if (rows > 10000L) {
            cli::cli_abort("progress product exceeds read limits", class = "saved_entity_limit")
        }
        result <- DBI::dbGetQuery(connection, paste0("SELECT * FROM (", sql, ") LIMIT 10000"))
        if (as.numeric(object.size(result)) > 67108864) {
            cli::cli_abort("progress product exceeds read limits", class = "saved_entity_limit")
        }
        result
    }
    structure(list(is_protein_quant = FALSE, proteins = count("Protein.Ids"),
        proteins_per_run = grouped("Run", "Protein.Ids", "n_proteins"),
        total_peptides = count(c("Protein.Ids", "Stripped.Sequence")),
        peptides_per_protein = grouped("Protein.Ids", "Stripped.Sequence", "n_peptides"),
        peptides_per_run = grouped("Run", "Stripped.Sequence", "n_peptides")),
        class = "DIAFilteringSummary")
}

#' The DIA size limits (KIT-286; the owner's limits, VAL-456: 40,000 proteins and 240,000 distinct peptides; with DIA with limpa and
#' the default RUV the covariates step takes about 13 minutes in process and about 19 to 20 minutes in a managed session at these
#' sizes, against the 30-minute limit per step; times depend on the processor). One protein ceiling is the pair-key radix and the count
#' limit of the protein dictionaries, annotation lookup and annotation identifiers; its
#' final value is the largest size verified on the managed worker path. The peptide limit is
#' an exact count of distinct Stripped.Sequence values. The run limit is unchanged. The
#' protein ceiling is double so the pair key never uses integer arithmetic.
#' @noRd
DIA_PROTEIN_CEILING <- 40000
DIA_PEPTIDE_CEILING <- 240000
DIA_RUN_CEILING <- 10000

#' Refuse a DIA study above a size limit with one plain classed sentence (draft wording, VAL-41).
#' @param kind One of entries, groups, runs, peptides, workspace, annotation_bytes, group_entries.
#' @param runs,peptides Counts named by the workspace sentence.
#' @return Never returns; signals a condition of class dia_limit_<kind> and saved_entity_limit.
#' @noRd
abortDIASizeLimit <- function(kind, runs = NULL, peptides = NULL) {
    number <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
    limit <- c(entries = DIA_PROTEIN_CEILING, groups = DIA_PROTEIN_CEILING,
        runs = DIA_RUN_CEILING, peptides = DIA_PEPTIDE_CEILING, group_entries = 10000)
    text <- switch(kind,
        entries = paste0("The DIA-NN report has more than ", number(limit[["entries"]]),
            " different entries in its Protein.Ids column; this version of MultiScholaR handles DIA data with at most ",
            number(limit[["entries"]]), "."),
        groups = paste0("This data set has more than ", number(limit[["groups"]]),
            " protein groups; this version of MultiScholaR handles DIA data with at most ",
            number(limit[["groups"]]), " protein groups."),
        runs = paste0("This data set has more than ", number(limit[["runs"]]),
            " runs; this version handles at most ", number(limit[["runs"]]), "."),
        peptides = paste0("This data set has more than ", number(limit[["peptides"]]),
            " different peptide sequences; this version handles at most ", number(limit[["peptides"]]), "."),
        workspace = paste0("This data set has ", number(runs), " runs and ", number(peptides),
            " different peptide sequences, which together need more memory for the peptide counts than this step allows."),
        annotation_bytes = "The protein annotation of this data set is too large for this step (more than 64 MiB).",
        group_entries = paste0("One protein group lists more than ", number(limit[["group_entries"]]),
            " different protein entries; this version handles at most ", number(limit[["group_entries"]]),
            " per group."))
    rlang::abort(paste(text, "Nothing from this step was saved."),
        class = c(paste0("dia_limit_", kind), "saved_entity_limit"))
}

#' Accumulate exact peptide display populations while accepted rows are produced.
#' @param prototype Zero-row logical table preserving identifier types.
#' @param protein_column Active protein role, distinct from Protein.Ids display identity.
#' @return Private bounded accumulator with push and finish methods.
#' @noRd
newDIAFilteringAccumulator <- function(prototype, protein_column) {
    fields <- unique(c("Run", "Protein.Ids", "Stripped.Sequence", protein_column))
    if (!all(fields %in% names(prototype)))
        cli::cli_abort("progress columns are absent", class = "saved_entity_invalid")
    state <- new.env(parent = emptyenv())
    state$values <- lapply(prototype[fields], function(x) { names(x) <- NULL; x[0] })
    state$proteins <- state$peptides <- list()
    state$pairs <- numeric()
    state$rows <- 0
    state$push <- function(data) {
        if (!nrow(data)) return(invisible(NULL))
        if (nrow(data) > 10000L) cli::cli_abort("summary batch exceeds read limit", class = "saved_entity_limit")
        codes <- lapply(fields, function(field) {
            value <- data[[field]]
            fresh <- unique(value[is.na(match(value, state$values[[field]]))])
            state$values[[field]] <- c(state$values[[field]], fresh)
            names(state$values[[field]]) <- NULL
            match(value, state$values[[field]])
        })
        names(codes) <- fields
        sizes <- lengths(state$values)
        if (sizes[["Run"]] > DIA_RUN_CEILING) abortDIASizeLimit("runs")
        if (sizes[["Protein.Ids"]] > DIA_PROTEIN_CEILING) abortDIASizeLimit("entries")
        if (sizes[[protein_column]] > DIA_PROTEIN_CEILING) abortDIASizeLimit("groups")
        if (sizes[["Stripped.Sequence"]] > DIA_PEPTIDE_CEILING) abortDIASizeLimit("peptides")
        protein_capacity <- max(1, 2^ceiling(log2(max(1L, sizes[["Protein.Ids"]]))))
        peptide_capacity <- max(1, 2^ceiling(log2(max(1L, sizes[["Stripped.Sequence"]]))))
        if ((sizes[["Run"]] + 2) * (protein_capacity + peptide_capacity) +
            3 * (length(state$pairs) + nrow(data)) * 8 +
            2 * as.numeric(object.size(state$values)) > 268435456)
            abortDIASizeLimit("workspace", runs = sizes[["Run"]], peptides = sizes[["Stripped.Sequence"]])
        state$pairs <- unique(c(state$pairs,
            codes$Protein.Ids + (codes$Stripped.Sequence - 1) * DIA_PROTEIN_CEILING))
        for (run in unique(codes$Run)) {
            selected <- which(codes$Run == run)
            if (length(state$proteins) < run) {
                length(state$proteins) <- run
                length(state$peptides) <- run
            }
            protein_seen <- state$proteins[[run]]
            peptide_seen <- state$peptides[[run]]
            if (length(protein_seen) < protein_capacity)
                protein_seen <- c(protein_seen, raw(protein_capacity - length(protein_seen)))
            if (length(peptide_seen) < peptide_capacity)
                peptide_seen <- c(peptide_seen, raw(peptide_capacity - length(peptide_seen)))
            protein_seen[codes$Protein.Ids[selected]] <- as.raw(1L)
            peptide_seen[codes$Stripped.Sequence[selected]] <- as.raw(1L)
            state$proteins[[run]] <- protein_seen
            state$peptides[[run]] <- peptide_seen
        }
        state$rows <- state$rows + nrow(data)
        invisible(NULL)
    }
    state$finish <- function() {
        runs <- state$values$Run
        proteins <- as.character(state$values$Protein.Ids)
        per_protein <- data.frame(Protein.Ids = proteins,
            n_peptides = tabulate(as.integer((state$pairs - 1) %% DIA_PROTEIN_CEILING + 1), nbins = length(proteins)))
        per_protein <- dplyr::arrange(per_protein, .data$Protein.Ids)
        per_run <- function(values, name) {
            out <- data.frame(Run = as.character(runs), count = vapply(values,
                function(x) as.integer(sum(as.integer(x))), integer(1)))
            names(out)[[2L]] <- name
            dplyr::arrange(out, .data$Run)
        }
        # KIT-324: the total is the number of protein groups (the active protein key, as the analysis record and the
        # protein-level steps count them); after the accession cleanup two groups can name the same accession, and the
        # distinct `Protein.Ids` then undercounted the groups (1516 against 1518).
        list(summary = structure(list(is_protein_quant = FALSE, proteins = length(state$values[[protein_column]]),
            proteins_per_run = per_run(state$proteins, "n_proteins"),
            total_peptides = length(state$pairs), peptides_per_protein = per_protein,
            peptides_per_run = per_run(state$peptides, "n_peptides")), class = "DIAFilteringSummary"),
            runs = runs, proteins = length(state$values[[protein_column]]), rows = state$rows)
    }
    state
}

#' Resolve exact peptide progress once per immutable table and column contract.
#' @param scope Accepted peptide-table lease.
#' @param prototype Compatibility parameter; no scientific object is read.
#' @param protein_column Active protein identity for the scalar handoff count.
#' @param counted Optional counts accumulated by the accepted-table producer.
#' @return Bounded progress and explicit product/input dependencies.
#' @noRd
summarizeSavedDIAFiltering <- function(scope, prototype, protein_column, counted = NULL) {
    fields <- unique(c("Run", "Protein.Ids", "Stripped.Sequence", protein_column))
    identity <- newSavedWorkflowScientificIdentity(workflowTablePopulationId(scope),
        "observed-rows", digest::digest(list(fields, scope$metadata$column_metadata[fields]), algo = "sha256"),
        "peptide-filtering-counts-v1", digest::digest(list(deparse(body(newDIAFilteringAccumulator),
            control = c("keepInteger", "keepNA"), width.cutoff = 500L),
            R.version[c("major", "minor", "platform")]), algo = "sha256"))
    if (isSavedWorkflowReference(counted)) {
        supplied <- counted
        # A worker may have committed this product after the controller opened
        # its store. Validate and register that exact descriptor before lookup.
        validateSavedWorkflowReference(scope$store, supplied, payload = TRUE)
        hit <- resolveSavedWorkflowEntity(scope$store, "scientific_product", identity)
        if (!identical(hit$status, "hit") || !identical(hit$reference, supplied))
            cli::cli_abort("saved count reference differs from population",
                class = "saved_entity_corrupt")
        counted <- NULL
    }
    hit <- resolveSavedWorkflowEntity(scope$store, "scientific_product", identity)
    if (identical(hit$status, "hit")) {
        counted <- hit$value$value
        reference <- hit$reference
    } else {
        if (is.null(counted)) {
            accumulator <- newDIAFilteringAccumulator(readSavedWorkflowTablePrototype(scope), protein_column)
            streamSavedWorkflowTable(scope, fields, function(data, offset, row_names) accumulator$push(data))
            counted <- accumulator$finish()
        }
        if (counted$rows != scope$metadata$rows || as.numeric(object.size(counted)) > 67108864)
            cli::cli_abort("summary population or size differs", class = "saved_entity_corrupt")
        reference <- saveWorkflowConsumerEntity(scope$store,
            newSavedWorkflowScientificProduct(counted, "dia-filtering-counts"),
            basename(tempfile("dia-counts-")), identity, "scientific_product")
    }
    counted$dependencies <- Filter(Negate(is.null), list(reference, scope$reference,
        scope$physical_reference, if (!is.null(scope$view)) scope$view$rows$map))
    counted
}

#' Keep a large accepted filtering summary out of the worker result envelope.
#' @param store Saved-entity owner.
#' @param result Accepted table reference and producer-accumulated counts.
#' @param protein_column Active protein identity used by progress.
#' @return Inline counts when bounded, otherwise their durable product reference.
#' @noRd
saveDIALargeFilteringCountsReference <- function(store, result, protein_column) {
    counted <- result$counts
    if (is.null(counted) || as.numeric(object.size(counted)) <= 4 * 1024^2)
        return(counted)
    scope <- newWorkflowTableReadScope(store, result$reference, reader = "arrow")
    on.exit(releaseWorkflowTableReadScope(scope), add = TRUE)
    saved <- summarizeSavedDIAFiltering(scope, NULL, protein_column, counted)
    saved$dependencies[[1L]]
}
