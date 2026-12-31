#' @title Copy Files to Results Summary and Show Status
#' @description Copies specified files to results summary directory and displays copy status.
#'              It now derives paths from a global `project_dirs` object using `omic_type` and `experiment_label`.
#' @param omic_type Character string specifying the omics type (e.g., "proteomics", "metabolomics").
#' @param experiment_label Character string specifying the experiment label.
#' @param contrasts_tbl A tibble containing contrast information (typically from the global environment if not passed directly).
#' @param design_matrix A data frame for the design matrix (typically from the global environment if not passed directly).
#' @param force Logical; if TRUE, skips user confirmation for backup (default: FALSE).
#' @param current_rmd Optional path to the current .Rmd file being worked on; if NULL (default),
#'                    the function will attempt to detect and save the currently active .Rmd file in RStudio.
#' @param project_dirs_object_name The name of the list object in the global environment that holds the directory structures (typically the output of setupDirectories). Defaults to "project_dirs".
#' @param enrichment_files NULL (the default: every file of the pathway enrichment folder is copied and every enrichment
#'   table is put in the enrichment workbook), or a character vector of file names: only those files of the folder are
#'   copied and read into the workbook; the others stay on disk and are listed in the returned record
#'   `enrichment_not_current`.
#' @param not_made Character vector of display-name prefixes of files this analysis was not asked to make: one that is
#'   not there is logged as not made and is not a failure. None by default.
#' @param correlation_plot The correlation filter's figure to copy (proteomics). NULL takes the one in the current
#'   run's folder when there is one; `character(0)` copies none; a path that does not exist is reported as not copied.
#' @return Invisible list of failed copies for error handling. With `enrichment_files` and at least one file of the
#'   pathway enrichment folder left out, it also holds one record `list(type = "enrichment_not_current", files = ...,
#'   display_name = ...)` naming the files left out; it is not a failure.
#'   Earlier results in the results summary folder are moved to a backup folder first. When they cannot all be backed up,
#'   or cannot all be removed after the backup, the function returns at once with a record of `type`
#'   `backup_dir_creation`, `backup_content_copy` or `dir_clear_failure` whose `error` says what to do, warns, and copies
#'   nothing: the earlier results are complete in their folder again, or in the backup the record names.
#' @importFrom rlang abort
#' @importFrom tools file_path_as_absolute
#' @export
copyToResultsSummary <- function(omic_type,
                                 experiment_label,
                                 contrasts_tbl = NULL,
                                 design_matrix = NULL,
                                 force = FALSE,
                                 current_rmd = NULL,
                                 project_dirs_object_name = "project_dirs",
                                 enrichment_files = NULL,
                                 not_made = character(0),
                                 correlation_plot = NULL) {
    # --- Start: Path Derivation and Validation --- #
    if (missing(omic_type) || !is.character(omic_type) || length(omic_type) != 1 || omic_type == "") {
        rlang::abort("`omic_type` must be a single non-empty character string.")
    }
    if (missing(experiment_label) || !is.character(experiment_label) || length(experiment_label) != 1 || experiment_label == "") {
        rlang::abort("`experiment_label` must be a single non-empty character string.")
    }

    if (!is.null(enrichment_files) && !(is.character(enrichment_files) && !anyNA(enrichment_files))) {
        rlang::abort("`enrichment_files` must be NULL or a character vector of file names.")
    }

    # Use the new helper function with automatic fallback
    current_paths <- tryCatch(
        {
            getProjectPaths(
                omic_type = omic_type,
                experiment_label = experiment_label,
                project_dirs_object_name = project_dirs_object_name
            )
        },
        error = function(e) {
            rlang::abort(paste0("Failed to get project paths: ", e$message))
        }
    )

    # Validate that current_paths is a list and contains essential directory paths
    required_paths_in_current <- c(
        "results_dir", "results_summary_dir", "publication_graphs_dir",
        "time_dir", "qc_dir", "da_output_dir", "pathway_dir", "source_dir", "feature_qc_dir"
    )
    if (!is.list(current_paths) || !all(required_paths_in_current %in% names(current_paths))) {
        missing_req <- setdiff(required_paths_in_current, names(current_paths))
        rlang::abort(paste0("Essential paths missing from project_dirs: ", paste(missing_req, collapse = ", ")))
        rlang::abort(paste0("Essential paths missing from project_dirs: ", paste(missing_req, collapse = ", ")))
    }
    # --- End: Path Derivation and Validation ---

    # Create descriptive label for logging (optional, for user-friendly messages)
    omic_label <- if (!is.null(experiment_label) && nzchar(experiment_label)) {
        paste0(omic_type, "_", experiment_label)
    } else {
        omic_type
    }

    # Track failed copies
    failed_copies <- list()

    cat("\nRelevant directory paths:\n")
    cat("\nRelevant directory paths:\n")
    cat(sprintf("Results Dir: %s\n", current_paths$results_dir))
    cat(sprintf("Results Summary Dir: %s\n", current_paths$results_summary_dir))
    cat(sprintf("Publication Graphs Dir: %s\n", current_paths$publication_graphs_dir))
    cat(sprintf("Time Dir (current run): %s\n", current_paths$time_dir))
    cat(sprintf("DA Output Dir: %s\n", current_paths$da_output_dir))
    cat(sprintf("Pathway Dir: %s\n", current_paths$pathway_dir))
    cat(sprintf("Source (Scripts) Dir: %s\n", current_paths$source_dir))
    cat(sprintf("Feature QC Dir: %s\n", current_paths$feature_qc_dir))
    if (!is.null(current_paths$subfeature_qc_dir)) cat(sprintf("Sub-feature QC Dir: %s\n", current_paths$subfeature_qc_dir))
    cat("\n")

    # ROBUST: Try to get contrasts_tbl and design_matrix from environment first, then from files
    cat("Checking for required objects...\n")

    # Try contrasts_tbl from environment first
    if (is.null(contrasts_tbl)) {
        if (exists("contrasts_tbl", envir = parent.frame())) {
            contrasts_tbl <- get("contrasts_tbl", envir = parent.frame())
            cat("[OK] Using 'contrasts_tbl' from calling environment\n")
        } else if (exists("contrasts_tbl", envir = .GlobalEnv)) {
            contrasts_tbl <- get("contrasts_tbl", envir = .GlobalEnv)
            cat("[OK] Using 'contrasts_tbl' from global environment\n")
        } else {
            # Fallback: try to load from file
            contrasts_file_options <- c(
                file.path(current_paths$source_dir, "contrasts_tbl.tab"),
                file.path(current_paths$source_dir, "contrast_strings.tab"),
                file.path(current_paths$source_dir, "contrasts.tab")
            )

            contrasts_loaded <- FALSE
            for (contrasts_file in contrasts_file_options) {
                if (file.exists(contrasts_file)) {
                    tryCatch(
                        {
                            contrasts_tbl <- readr::read_tsv(contrasts_file, show_col_types = FALSE)
                            cat(sprintf("[OK] Loaded 'contrasts_tbl' from file: %s\n", basename(contrasts_file)))
                            contrasts_loaded <- TRUE
                            break
                        },
                        error = function(e) {
                            cat(sprintf("[WARNING] Failed to load contrasts from %s: %s\n", basename(contrasts_file), e$message))
                        }
                    )
                }
            }

            if (!contrasts_loaded) {
                cat("[FAIL] 'contrasts_tbl' not found in environment or files\n")
            }
        }
    } else {
        cat("[OK] Using provided 'contrasts_tbl' parameter\n")
    }

    # Try design_matrix from environment first
    if (is.null(design_matrix)) {
        if (exists("design_matrix", envir = parent.frame())) {
            design_matrix <- get("design_matrix", envir = parent.frame())
            cat("[OK] Using 'design_matrix' from calling environment\n")
        } else if (exists("design_matrix", envir = .GlobalEnv)) {
            design_matrix <- get("design_matrix", envir = .GlobalEnv)
            cat("[OK] Using 'design_matrix' from global environment\n")
        } else {
            # Fallback: try to load from file
            design_matrix_file <- file.path(current_paths$source_dir, "design_matrix.tab")

            if (file.exists(design_matrix_file)) {
                tryCatch(
                    {
                        design_matrix <- readr::read_tsv(design_matrix_file, show_col_types = FALSE)
                        cat(sprintf("[OK] Loaded 'design_matrix' from file: %s\n", basename(design_matrix_file)))
                    },
                    error = function(e) {
                        cat(sprintf("[FAIL] Failed to load design_matrix from %s: %s\n", basename(design_matrix_file), e$message))
                        design_matrix <- NULL
                    }
                )
            } else {
                cat(sprintf("[FAIL] 'design_matrix' not found in environment or at expected file location: %s\n", design_matrix_file))
            }
        }
    } else {
        cat("[OK] Using provided 'design_matrix' parameter\n")
    }

    # Handle current Rmd file
    if (is.null(current_rmd) && exists("rstudioapi") && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
        context <- rstudioapi::getActiveDocumentContext()
        if (!is.null(context) && !is.null(context$path) && grepl("\\.rmd$", context$path, ignore.case = TRUE)) {
            current_rmd <- context$path
            cat(sprintf("Detected active .Rmd file: %s\n", current_rmd))
        }
    }

    if (!is.null(current_rmd) && file.exists(current_rmd)) {
        tryCatch(
            {
                if (exists("rstudioapi") && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
                    context <- rstudioapi::getActiveDocumentContext()
                    if (!is.null(context) && !is.null(context$path) && normalizePath(tools::file_path_as_absolute(context$path)) == normalizePath(tools::file_path_as_absolute(current_rmd))) {
                        rstudioapi::documentSave(context$id)
                        cat(sprintf("Saved current Rmd file: %s\n", current_rmd))
                    } else {
                        doc <- rstudioapi::getSourceEditorContext()
                        if (!is.null(doc$path) && normalizePath(tools::file_path_as_absolute(doc$path)) == normalizePath(tools::file_path_as_absolute(current_rmd))) {
                            rstudioapi::documentSave(doc$id)
                            cat(sprintf("Saved Rmd file: %s\n", current_rmd))
                        }
                    }
                }
                dest_file <- file.path(current_paths$source_dir, basename(current_rmd))
                file.copy(current_rmd, dest_file, overwrite = TRUE)
                cat(sprintf("Copied Rmd file to project scripts directory: %s\n", dest_file))
            },
            error = function(e) {
                warning(sprintf("Failed to save/copy Rmd file: %s", e$message))
                # A108-04 (F108-01): the handler is a closure, so the record is assigned in the function's frame.
                failed_copies[[length(failed_copies) + 1]] <<- list(type = "rmd_copy", source = current_rmd, destination = current_paths$source_dir, display_name = "Current Rmd File", error = e$message)
            }
        )
    }

    # Define target directories using derived paths
    pub_tables_dir <- file.path(current_paths$results_summary_dir, "Publication_tables")

    # Ensure results_summary_dir exists before checking its contents (it should, from setupDirectories)
    if (!dir.exists(current_paths$results_summary_dir)) {
        dir.create(current_paths$results_summary_dir, recursive = TRUE, showWarnings = FALSE)
        logger::log_info(sprintf("Created results_summary_dir as it was missing: %s", current_paths$results_summary_dir))
    }

    # The earlier results are backed up and their folder cleared, or nothing is written over them: the function then
    # returns early with the failure's record.
    summary_dir <- current_paths$results_summary_dir
    refuse <- function(record) {
        logger::log_error(logger::skip_formatter(record$error))
        failed_copies[[length(failed_copies) + 1]] <<- record
        warning(sprintf("%d files/objects/directories failed to copy correctly", length(failed_copies)))
        invisible(failed_copies)
    }
    # the files of `from` that `to` does not hold at their size; a size that cannot be read is not equal
    not_same <- function(files, from, to) {
        wanted <- file.size(file.path(from, files))
        held <- file.size(file.path(to, files))
        files[is.na(wanted) | is.na(held) | wanted != held]
    }
    # puts back what a failed clearing took away, never over a file that is there
    put_back <- function(from, files, folders) {
        for (folder in c("", folders)) dir.create(file.path(summary_dir, folder), recursive = TRUE, showWarnings = FALSE)
        for (file in files[!file.exists(file.path(summary_dir, files))]) {
            target <- file.path(summary_dir, file)
            made <- isTRUE(suppressWarnings(file.copy(file.path(from, file), target, overwrite = FALSE, copy.mode = TRUE,
                copy.date = TRUE)))
            # a file half put back would pass for the earlier one
            if ((!made || length(not_same(file, from, summary_dir))) && file.exists(target)) unlink(path.expand(target), expand = FALSE)
        }
        all(file.exists(file.path(summary_dir, files)))
    }
    not_restored <- function(backup) {
        sprintf(paste("Not all of the earlier results could be moved out of %s and they could not all be put back, so",
            "nothing new was copied: the complete earlier results are in %s. Close any files open in either folder, then",
            "press 'Copy to Publication Directory' again."), summary_dir, backup)
    }
    # An earlier press left the folder incomplete: it is completed from the backup that press named, before anything else.
    note <- file.path(dirname(summary_dir), paste0(basename(summary_dir), "_complete_backup.txt"))
    if (file.exists(note)) {
        kept <- readLines(note, n = 1L, warn = FALSE)
        if (length(kept) && dir.exists(kept)) {
            files <- setdiff(list.files(kept, recursive = TRUE, all.files = TRUE, no.. = TRUE), "backup_info.txt")
            if (!put_back(kept, files, list.dirs(kept, full.names = FALSE))) {
                return(refuse(list(type = "dir_clear_failure", path = summary_dir, error = not_restored(kept))))
            }
        }
        unlink(path.expand(note), expand = FALSE)
    }

    # Check if the results_summary_dir has any content
    contents_of_summary_dir <- list.files(current_paths$results_summary_dir, recursive = TRUE, all.files = TRUE, no.. = TRUE)

    if (length(contents_of_summary_dir) > 0) {
        logger::log_info(sprintf("Results summary directory for %s (%s) contains existing files/folders.", omic_label, current_paths$results_summary_dir))
        backup_dirname <- paste0(omic_label, "_backup_", format(Sys.time(), "%Y%m%d_%H%M%S"))
        logger::log_info(sprintf("Results summary directory for %s (%s) contains existing files/folders.", omic_label, current_paths$results_summary_dir))
        backup_dirname <- paste0(omic_label, "_backup_", format(Sys.time(), "%Y%m%d_%H%M%S"))
        backup_dir <- file.path(dirname(current_paths$results_summary_dir), backup_dirname)

        should_proceed_with_backup <- if (!force) {
            cat(sprintf("\\nResults summary directory for %s contains content:\\n- %s\\n", omic_label, current_paths$results_summary_dir))
            cat(sprintf("\\nResults summary directory for %s contains content:\\n- %s\\n", omic_label, current_paths$results_summary_dir))
            repeat {
                response <- readline(prompt = "Do you want to backup existing directory and proceed by overwriting? (y/n): ")
                response <- tolower(substr(response, 1, 1))
                if (response %in% c("y", "n")) break
                cat("Please enter 'y' or 'n'\\n")
            }
            response == "y"
        } else {
            logger::log_info(sprintf("Force mode enabled - backing up and proceeding with overwrite for %s...", omic_label))
            logger::log_info(sprintf("Force mode enabled - backing up and proceeding with overwrite for %s...", omic_label))
            TRUE
        }

        if (!should_proceed_with_backup) {
            logger::log_info(sprintf("Overwrite of %s for %s cancelled by user. No backup made, original files untouched.", current_paths$results_summary_dir, omic_label))
            logger::log_info(sprintf("Overwrite of %s for %s cancelled by user. No backup made, original files untouched.", current_paths$results_summary_dir, omic_label))
            # Return a list indicating cancellation, which can be checked by the caller.
            return(invisible(list(status = "cancelled", omic_key = omic_label, message = paste0("Backup and overwrite for ", omic_label, " cancelled by user."))))
            return(invisible(list(status = "cancelled", omic_key = omic_label, message = paste0("Backup and overwrite for ", omic_label, " cancelled by user."))))
        }

        # a backup of this very second is not written over
        first_name <- backup_dir
        number <- 1L
        while (file.exists(backup_dir)) {
            number <- number + 1L
            backup_dir <- paste0(first_name, "_", number)
        }
        remove_backup <- function() {
            tryCatch(unlink(path.expand(backup_dir), recursive = TRUE, force = TRUE, expand = FALSE),
                error = function(e) logger::log_warn(sprintf("Could not remove %s: %s", backup_dir, e$message)))
        }
        earlier_files <- list.files(summary_dir, recursive = TRUE, all.files = TRUE, no.. = TRUE)
        earlier_folders <- list.dirs(summary_dir, full.names = FALSE)
        made <- dir.create(backup_dir, recursive = TRUE, showWarnings = FALSE)
        missed <- earlier_files
        if (made) {
            items_to_backup <- list.files(summary_dir, full.names = TRUE, all.files = TRUE, no.. = TRUE)
            copy_results <- file.copy(from = items_to_backup, to = backup_dir, overwrite = TRUE, recursive = TRUE,
                copy.mode = TRUE, copy.date = TRUE)
            # A file inside a folder can be missed or cut short without `file.copy` saying so: every file is compared.
            missed <- not_same(earlier_files, summary_dir, backup_dir)
            if (!length(missed)) missed <- basename(items_to_backup[!copy_results])
        }
        if (!made || length(missed)) {
            # only the folder this press made
            if (made) remove_backup()
            refusal <- sprintf(paste("The earlier results could not be backed up (not backed up: %s), so nothing was",
                "copied: close any files open in %s, check that the folder can be written to, that the disk is not full",
                "and that the path is not too long, then press 'Copy to Publication Directory' again."), missed[1L],
                summary_dir)
            return(refuse(if (made) list(type = "backup_content_copy", source = summary_dir, destination = backup_dir,
                error = refusal) else list(type = "backup_dir_creation", path = backup_dir, error = refusal)))
        }
        logger::log_info(sprintf("Successfully backed up content of %s to: %s", current_paths$results_summary_dir, backup_dir))
        backup_info <- data.frame(original_dir = current_paths$results_summary_dir, backup_time = Sys.time(), omic_key = omic_label, stringsAsFactors = FALSE)
        tryCatch(
            write.table(backup_info, file = file.path(backup_dir, "backup_info.txt"), sep = "\\t", row.names = FALSE, quote = FALSE),
            error = function(e) logger::log_warn(sprintf("Failed to write backup_info.txt: %s", e$message))
        )

        logger::log_info(sprintf("Clearing original results_summary_dir: %s", current_paths$results_summary_dir))
        # `unlink` reports a file it could not remove by its value, not by an error.
        cleared <- tryCatch(
            identical(as.integer(unlink(path.expand(current_paths$results_summary_dir), recursive = TRUE, force = TRUE,
                expand = FALSE)), 0L),
            error = function(e) {
                logger::log_error(sprintf("Error unlinking %s: %s", current_paths$results_summary_dir, e$message))
                FALSE
            }
        )
        if (!cleared) {
            left <- list.files(summary_dir, recursive = TRUE, all.files = TRUE, no.. = TRUE)
            if (put_back(backup_dir, earlier_files, earlier_folders) &&
                    !length(not_same(earlier_files, backup_dir, summary_dir))) {
                # the folder is complete again, so this press's backup would only be a second copy of it
                remove_backup()
                refusal <- if (length(left)) {
                    sprintf(paste("Not all of the earlier results could be moved out of %s (still there: %s), so",
                        "nothing new was copied and the earlier results are complete in that folder: close any files open",
                        "there, then press 'Copy to Publication Directory' again."), summary_dir, left[1L])
                } else {
                    sprintf(paste("The folder %s is itself in use by another program, so nothing new was copied and the",
                        "earlier results are complete in that folder: close any program using it, then press",
                        "'Copy to Publication Directory' again."), summary_dir)
                }
            } else {
                tryCatch(writeLines(backup_dir, note), error = function(e)
                    logger::log_warn(sprintf("Could not note the complete backup in %s: %s", note, e$message)))
                refusal <- not_restored(backup_dir)
            }
            return(refuse(list(type = "dir_clear_failure", path = summary_dir, error = refusal)))
        }
        if (!dir.create(current_paths$results_summary_dir, recursive = TRUE, showWarnings = FALSE) && !dir.exists(current_paths$results_summary_dir)) {
            warning_msg <- sprintf("CRITICAL: Failed to recreate results_summary_dir %s after backup and unlink. Subsequent operations will likely fail.", current_paths$results_summary_dir)
            logger::log_error(warning_msg)
            failed_copies[[length(failed_copies) + 1]] <- list(type = "critical_dir_recreation", path = current_paths$results_summary_dir, error = warning_msg)
            # Potentially stop execution or return an error status here
        } else {
            logger::log_info(sprintf("Successfully cleared and recreated results_summary_dir: %s", current_paths$results_summary_dir))
        }
    } else {
        logger::log_info(sprintf("Results summary directory for %s (%s) is empty. No backup needed. Proceeding to create subdirectories.", omic_label, current_paths$results_summary_dir))
        logger::log_info(sprintf("Results summary directory for %s (%s) is empty. No backup needed. Proceeding to create subdirectories.", omic_label, current_paths$results_summary_dir))
        # Ensure the main directory exists (it should if we got here and it was empty, or it was just created if missing)
        if (!dir.exists(current_paths$results_summary_dir)) {
            if (!dir.create(current_paths$results_summary_dir, recursive = TRUE, showWarnings = FALSE)) {
                warning_msg <- sprintf("CRITICAL: Failed to create initially empty results_summary_dir %s. Subsequent operations may fail.", current_paths$results_summary_dir)
                logger::log_error(warning_msg)
                failed_copies[[length(failed_copies) + 1]] <- list(type = "critical_empty_dir_creation", path = current_paths$results_summary_dir, error = warning_msg)
            }
        }
    }

    summary_subdirs <- c("QC_figures", "Publication_figures", "Publication_tables", "Study_report")
    sapply(summary_subdirs, \(subdir) {
        dir_path <- file.path(current_paths$results_summary_dir, subdir)
        if (!dir.create(dir_path, recursive = TRUE, showWarnings = FALSE) && !dir.exists(dir_path)) {
            warning(sprintf("Failed to create directory: %s", dir_path))
            failed_copies[[length(failed_copies) + 1]] <- list(type = "directory_creation", path = dir_path, error = "Failed to create directory")
        }
    })

    # Define common report files first; omic-specific artifact packs are added
    # below so metabolomics/lipidomics are not forced through proteomics paths.
    files_to_copy <- list(
        list(source = "contrasts_tbl", dest = "Study_report", type = "object", save_as = "contrasts_tbl.tab", display_name = "Contrasts Table"),
        list(source = "design_matrix", dest = "Study_report", type = "object", save_as = "design_matrix.tab", display_name = "Design Matrix"),
        list(source = file.path(current_paths$source_dir, "study_parameters.txt"), dest = "Study_report", is_dir = FALSE, display_name = "Study Parameters")
    )

    if (omic_type == "proteomics") {
        composite_pdf <- file.path(current_paths$feature_qc_dir, "composite_QC_figure.pdf")
        composite_png <- file.path(current_paths$feature_qc_dir, "composite_QC_figure.png")
        if (!file.exists(composite_pdf)) {
            composite_pdf <- file.path(current_paths$feature_qc_dir,
                "proteomics_composite_QC_figure.pdf")
        }
        if (!file.exists(composite_png)) {
            composite_png <- file.path(current_paths$feature_qc_dir,
                "proteomics_composite_QC_figure.png")
        }
        if (is.null(correlation_plot)) {
            correlation_plot <- file.path(current_paths$time_dir,
                "12_correlation_filtered_combined_plots.png")
            correlation_plot <- correlation_plot[file.exists(correlation_plot)]
        }
        if (length(correlation_plot)) {
            files_to_copy <- c(files_to_copy, list(list(source = correlation_plot,
                dest = "QC_figures", is_dir = FALSE,
                display_name = "Correlation Filtered Plots")))
        }
        # KIT-259 third pass (VAL-307, C01): the combined figure's list of replaced panels, which the report reads.
        composite_placeholders <- file.path(current_paths$feature_qc_dir, "proteomics_composite_QC_figure.placeholders")
        if (file.exists(composite_placeholders)) {
            files_to_copy <- c(files_to_copy, list(list(source = composite_placeholders, dest = "QC_figures", is_dir = FALSE,
                display_name = "Composite QC (replaced panels)", new_name = paste0(omic_type, "_composite_QC_figure.placeholders"))))
        }
        # KIT-327: the figure of the RUV factors against the design, when the run wrote one (the report's paragraph on
        # it is printed exactly when this copy exists).
        factors_design <- file.path(current_paths$feature_qc_dir, ruvFactorsDesignFileName())
        if (file.exists(factors_design)) {
            files_to_copy <- c(files_to_copy, list(list(source = factors_design, dest = "QC_figures", is_dir = FALSE,
                display_name = "RUV factors against the study design")))
        }
        # Only Save Heatmap writes this folder; without a saved heat map there is nothing to copy.
        heatmap_dir <- file.path(current_paths$publication_graphs_dir, "Heatmap")
        heatmap_saved <- length(list.files(heatmap_dir, recursive = TRUE)) > 0L
        files_to_copy <- c(files_to_copy, list(
            list(source = composite_pdf, dest = "QC_figures", is_dir = FALSE, display_name = "Composite QC (PDF)", new_name = paste0(omic_type, "_composite_QC_figure.pdf")),
            list(source = composite_png, dest = "QC_figures", is_dir = FALSE, display_name = "Composite QC (PNG)", new_name = paste0(omic_type, "_composite_QC_figure.png")),
            list(source = file.path(current_paths$publication_graphs_dir, "Interactive_Volcano_Plots"), dest = "Publication_figures/Interactive_Volcano_Plots", is_dir = TRUE, display_name = "Interactive Volcano Plots"),
            list(source = file.path(current_paths$publication_graphs_dir, "NumSigDaMolecules"), dest = "Publication_figures/NumSigDaMolecules", is_dir = TRUE, display_name = "Num Sig DA Molecules"),
            list(source = file.path(current_paths$publication_graphs_dir, "Volcano_Plots"), dest = "Publication_figures/Volcano_Plots", is_dir = TRUE, display_name = "Volcano Plots"),
            list(source = current_paths$pathway_dir, dest = "Publication_figures/Enrichment_Plots", is_dir = TRUE, display_name = "Pathway Enrichment Plots")
        ), if (heatmap_saved) list(
            list(source = heatmap_dir, dest = "Publication_figures/Heatmap", is_dir = TRUE, display_name = "Interactive Heatmaps")
        ))
    } else if (dir.exists(current_paths$pathway_dir) &&
        length(list.files(current_paths$pathway_dir, recursive = TRUE, all.files = TRUE, no.. = TRUE)) > 0) {
        files_to_copy <- c(files_to_copy, list(
            list(source = current_paths$pathway_dir, dest = "Publication_figures/Enrichment_Plots", is_dir = TRUE, display_name = "Pathway Enrichment Plots")
        ))
    }

    # KIT-219 (VAL-187): with `enrichment_files` only those files of the enrichment folder are copied (file by file, in
    # place of the folder); every other file stays on disk and is named in the record returned at the end.
    enrichment_left_out <- character()
    if (!is.null(enrichment_files)) {
        is_enrichment_folder <- vapply(files_to_copy, function(spec) identical(spec$display_name, "Pathway Enrichment Plots"),
            logical(1))
        files_to_copy <- files_to_copy[!is_enrichment_folder]
        on_disk <- if (dir.exists(current_paths$pathway_dir)) sort(list.files(current_paths$pathway_dir, recursive = TRUE)) else
            character()
        enrichment_left_out <- setdiff(on_disk, enrichment_files)
        files_to_copy <- c(files_to_copy, lapply(intersect(enrichment_files, on_disk), function(name) {
            list(source = file.path(current_paths$pathway_dir, name), dest = "Publication_figures/Enrichment_Plots",
                is_dir = FALSE, display_name = paste("Pathway Enrichment:", name))
        }))
    }

    # Logic to find and copy the num_sig_da_molecules tab file to Publication_tables
    num_sig_dir <- file.path(current_paths$publication_graphs_dir, "NumSigDaMolecules")
    if (dir.exists(num_sig_dir)) {
        # Look for the tab file
        sig_files <- list.files(num_sig_dir, pattern = "(_num_sig_da_molecules|_num_significant_differentially_abundant_all)\\.tab$", full.names = TRUE)
        if (length(sig_files) > 0) {
            # Use the first match
            files_to_copy <- c(files_to_copy, list(
                list(source = sig_files[1], dest = "Publication_tables", is_dir = FALSE, display_name = "Num Sig DA Molecules Tab", new_name = paste0("da_", omic_type, "_num_sig_da_molecules.tab"))
            ))
        }
    }

    if (omic_type == "proteomics") {
        # Check for both RUV and non-RUV filenames (conditional on whether RUV was applied)
        ruv_tsv_path <- file.path(current_paths$feature_qc_dir, "ruv_normalised_results_cln_with_replicates.tsv")
        norm_tsv_path <- file.path(current_paths$feature_qc_dir, "normalised_results_cln_with_replicates.tsv")
        ruv_rds_path <- file.path(current_paths$feature_qc_dir, "ruv_normalised_results_cln_with_replicates.RDS")
        norm_rds_path <- file.path(current_paths$feature_qc_dir, "normalised_results_cln_with_replicates.RDS")

        # KIT-271 (VAL-317): on DIA with limpa the correlation filter's table precedes any RUV step, so it is delivered as
        # the normalised table; a project written by an earlier build holds the `ruv_` file only, delivered the same
        # way (the new name first when both exist).
        limpa_tsv_paths <- Filter(file.exists, c(norm_tsv_path, ruv_tsv_path))

        # Determine which files exist and use appropriate naming
        if (identical(getDIAActiveManager()$workflow_type, "DIA_LIMPA") && length(limpa_tsv_paths) > 0L) {
            limpa_rds_path <- if (identical(limpa_tsv_paths[[1L]], norm_tsv_path)) norm_rds_path else ruv_rds_path
            files_to_copy <- c(files_to_copy, list(
                list(source = limpa_tsv_paths[[1L]], dest = "Publication_tables", is_dir = FALSE, display_name = "Normalised Results TSV", new_name = "normalised_results.tsv"),
                list(source = limpa_rds_path, dest = "Publication_tables", is_dir = FALSE, display_name = "Normalised Results RDS", new_name = "normalised_results.RDS")
            ))
            cat("COPY: Using normalized file names (DIA with limpa: the table precedes any RUV step)\n")
        } else if (file.exists(ruv_tsv_path)) {
            # RUV was applied - use RUV filenames
            files_to_copy <- c(files_to_copy, list(
                list(source = ruv_tsv_path, dest = "Publication_tables", is_dir = FALSE, display_name = "RUV Normalised Results TSV", new_name = "RUV_normalised_results.tsv"),
                list(source = ruv_rds_path, dest = "Publication_tables", is_dir = FALSE, display_name = "RUV Normalised Results RDS", new_name = "ruv_normalised_results.RDS")
            ))
            cat("COPY: Using RUV-normalized file names (RUV was applied)\n")
        } else if (file.exists(norm_tsv_path)) {
            # RUV was skipped - use normalized filenames
            files_to_copy <- c(files_to_copy, list(
                list(source = norm_tsv_path, dest = "Publication_tables", is_dir = FALSE, display_name = "Normalised Results TSV", new_name = "normalised_results.tsv"),
                list(source = norm_rds_path, dest = "Publication_tables", is_dir = FALSE, display_name = "Normalised Results RDS", new_name = "normalised_results.RDS")
            ))
            cat("COPY: Using normalized file names (RUV was skipped)\n")
        } else {
            # Neither exists - try RUV path anyway (will fail gracefully)
            files_to_copy <- c(files_to_copy, list(
                list(source = ruv_tsv_path, dest = "Publication_tables", is_dir = FALSE, display_name = "Normalised Results TSV", new_name = "normalised_results.tsv"),
                list(source = ruv_rds_path, dest = "Publication_tables", is_dir = FALSE, display_name = "Normalised Results RDS", new_name = "normalised_results.RDS")
            ))
            cat("COPY: Warning - neither RUV nor normalized files found, attempting RUV paths\n")
        }
        if (isDIANativeSession(getDIAActiveManager())) {
            files_to_copy <- Filter(\(entry) !entry$source %in% c(ruv_rds_path, norm_rds_path),
                files_to_copy)
            session_target <- file.path(current_paths$results_summary_dir, "Publication_tables", "filtered_session.msdia.tar")
            session_state <- diaNativeSessionFileState(getDIAActiveManager(), current_paths$source_dir)
            if (identical(session_state, "current")) {
                copyDIANativeSessionArtifact(current_paths$source_dir, session_target)
            } else {
                # an absent, older or unreadable session file is named, never copied as the current one
                why <- switch(session_state,
                    missing = "none could be made",
                    older = "the last one is older than the current table",
                    damaged = "the record of the last one cannot be read")
                named <- sprintf(paste("Session file to reopen this analysis (%s. Press 'Export Filtered Data",
                    "Session' on the Normalisation tab, then 'Copy to Publication Directory' again)"), why)
                if (isDIASessionOwnerPending(getDIAActiveManager())) named <- paste("Session file to reopen this analysis",
                    "(none can be made yet for a project started with 'Import Existing Design')")
                failed_copies[[length(failed_copies) + 1]] <- list(type = "session_file",
                    source = file.path(current_paths$source_dir, "filtered_session_latest.json"),
                    destination = session_target,
                    display_name = named,
                    error = session_state)
            }
        }
        # KIT-273 (VAL-317 (2), VAL-332): on DIA with limpa the matrix (RUV-III correction) or the design with the factors
        # (RUV-III covariates) the current differential analysis used, written from the store by that analysis's own record.
        if (identical(getDIAActiveManager()$workflow_type, "DIA_LIMPA")) {
            delivery <- writeDIARuvDeliveryTables(getDIAActiveManager(), current_paths$results_summary_dir)
            if (!is.null(delivery) && is.null(delivery$error)) {
                cat(delivery$console, "\n", sep = "")
            } else if (!is.null(delivery)) {
                failed_copies[[length(failed_copies) + 1]] <- list(type = "ruv_delivery", source = delivery$name,
                    destination = file.path(current_paths$results_summary_dir, dirname(delivery$name)),
                    display_name = delivery$display_name, error = delivery$error)
            }
        }
    } else if (omic_type == "metabolomics") {
        cat("COPY: Adding metabolomics-specific files\n")

        # Composite QC figure generated by the metabolomics normalization module.
        # KIT-077: the name the module writes (`savePlot` with omicType, mod_metabolomics.R) and the report reads.
        composite_file <- file.path(current_paths$feature_qc_dir, "metabolomics_composite_QC_figure.png")
        if (file.exists(composite_file)) {
            files_to_copy <- c(files_to_copy, list(
                list(source = composite_file, dest = "QC_figures", is_dir = FALSE, display_name = "Composite QC (PNG)", new_name = "metabolomics_composite_QC_figure.png")
            ))
            cat("COPY: Added metabolomics composite QC figure\n")
        } else {
            files_to_copy <- c(files_to_copy, list(
                list(source = composite_file, dest = "QC_figures", is_dir = FALSE, display_name = "Composite QC (PNG)", new_name = "metabolomics_composite_QC_figure.png")
            ))
            cat("COPY: Warning - Composite QC figure not found at", composite_file, "\n")
        }

        # Per-assay stage-based QC plots (pattern: *_pre_norm_*.png, *_post_norm_*.png, *_ruv_corrected_*.png)
        # Matches: lcms_neg_pre_norm_pca.png, lcms_pos_post_norm_density.png, etc.
        stage_qc_files <- list.files(current_paths$feature_qc_dir, pattern = "_(pre_norm|post_norm|ruv_corrected)_(pca|density|rle|correlation)\\.png$", full.names = TRUE)
        if (length(stage_qc_files) > 0) {
            for (qc_file in stage_qc_files) {
                files_to_copy <- c(files_to_copy, list(
                    list(source = qc_file, dest = "QC_figures", is_dir = FALSE, display_name = sprintf("Metab QC: %s", basename(qc_file)))
                ))
            }
            cat(sprintf("COPY: Added %d metabolomics stage-based QC files\n", length(stage_qc_files)))
        }
        # KIT-327: each assay's figure of the RUV factors against the design, when the run wrote one
        for (qc_file in list.files(current_paths$feature_qc_dir, pattern = "_ruv_factors_design\\.png$", full.names = TRUE)) {
            files_to_copy <- c(files_to_copy, list(
                list(source = qc_file, dest = "QC_figures", is_dir = FALSE, display_name = sprintf("Metab QC: %s", basename(qc_file)))
            ))
        }

        # Legacy patterns: Per-assay QC composites (pattern: *_assay_metrics.png, *_combined_plots.png)
        metab_qc_files <- list.files(current_paths$feature_qc_dir, pattern = "(assay_metrics|combined_plots)\\.png$", full.names = TRUE)
        if (length(metab_qc_files) > 0) {
            for (qc_file in metab_qc_files) {
                files_to_copy <- c(files_to_copy, list(
                    list(source = qc_file, dest = "QC_figures", is_dir = FALSE, display_name = sprintf("Metab QC: %s", basename(qc_file)))
                ))
            }
            cat(sprintf("COPY: Added %d metabolomics legacy QC files\n", length(metab_qc_files)))
        }

        # KIT-077: the filtering grids the application writes to the run directory.
        filtering_grids <- list.files(current_paths$time_dir %||% character(), pattern = "_combined_plots\\.png$", full.names = TRUE)
        for (grid_file in filtering_grids) {
            files_to_copy <- c(files_to_copy, list(
                list(source = grid_file, dest = "QC_figures", is_dir = FALSE, display_name = sprintf("Metab QC: %s", basename(grid_file)))
            ))
        }

        # ITSD normalization figures (pattern: itsd_*.png)
        itsd_files <- list.files(current_paths$feature_qc_dir, pattern = "itsd.*\\.png$", full.names = TRUE)
        if (length(itsd_files) > 0) {
            for (itsd_file in itsd_files) {
                files_to_copy <- c(files_to_copy, list(
                    list(source = itsd_file, dest = "QC_figures", is_dir = FALSE, display_name = sprintf("ITSD: %s", basename(itsd_file)))
                ))
            }
            cat(sprintf("COPY: Added %d ITSD normalization figures\n", length(itsd_files)))
        }

        # Correlation heatmaps per assay (legacy pattern for any correlation files not caught above)
        corr_files <- list.files(current_paths$feature_qc_dir, pattern = "^[^_]*_?correlation[^/]*\\.png$", full.names = TRUE)
        # Filter out files already added by stage_qc_files pattern
        corr_files <- setdiff(corr_files, stage_qc_files)
        if (length(corr_files) > 0) {
            for (corr_file in corr_files) {
                files_to_copy <- c(files_to_copy, list(
                    list(source = corr_file, dest = "QC_figures", is_dir = FALSE, display_name = sprintf("Correlation: %s", basename(corr_file)))
                ))
            }
            cat(sprintf("COPY: Added %d additional correlation heatmap files\n", length(corr_files)))
        }

        files_to_copy <- c(files_to_copy, omicsDaHeatmapCopySpec(current_paths))

        # The significant-metabolite counts and their figure, which the report reads
        num_sig_de_dir <- file.path(current_paths$publication_graphs_dir, "NumSigDeMolecules")
        if (dir.exists(num_sig_de_dir)) {
            files_to_copy <- c(files_to_copy, list(
                list(source = num_sig_de_dir, dest = "Publication_figures/NumSigDeMolecules", is_dir = TRUE, display_name = "Num Sig DE Molecules")
            ))
            sig_files <- list.files(num_sig_de_dir, pattern = "_num_sig_de_molecules\\.tab$", full.names = TRUE)
            if (length(sig_files) > 0) {
                files_to_copy <- c(files_to_copy, list(
                    list(source = sig_files[1], dest = "Publication_tables", is_dir = FALSE, display_name = "Num Sig DE Molecules Tab", new_name = paste0("da_", omic_type, "_num_sig_de_molecules.tab"))
                ))
            }
        }

        # Normalized results (check for RUV vs non-RUV like proteomics)
        ruv_tsv_path <- file.path(current_paths$feature_qc_dir, "ruv_normalised_results.tsv")
        norm_tsv_path <- file.path(current_paths$feature_qc_dir, "normalised_results.tsv")
        ruv_rds_path <- file.path(current_paths$feature_qc_dir, "ruv_normalised_results.RDS")
        norm_rds_path <- file.path(current_paths$feature_qc_dir, "normalised_results.RDS")

        if (file.exists(ruv_rds_path)) {
            files_to_copy <- c(files_to_copy, list(
                list(source = ruv_rds_path, dest = "Publication_tables", is_dir = FALSE, display_name = "RUV Normalised Results RDS (Metab)", new_name = "ruv_normalised_results.RDS")
            ))
            if (file.exists(ruv_tsv_path)) {
                files_to_copy <- c(files_to_copy, list(
                    list(source = ruv_tsv_path, dest = "Publication_tables", is_dir = FALSE, display_name = "RUV Normalised Results TSV (Metab)", new_name = "RUV_normalised_results.tsv")
                ))
            }
            cat("COPY: Using RUV-normalized file for metabolomics\n")
        } else if (file.exists(norm_rds_path)) {
            files_to_copy <- c(files_to_copy, list(
                list(source = norm_rds_path, dest = "Publication_tables", is_dir = FALSE, display_name = "Normalised Results RDS (Metab)", new_name = "normalised_results.RDS")
            ))
            if (file.exists(norm_tsv_path)) {
                files_to_copy <- c(files_to_copy, list(
                    list(source = norm_tsv_path, dest = "Publication_tables", is_dir = FALSE, display_name = "Normalised Results TSV (Metab)", new_name = "normalised_results.tsv")
                ))
            }
            cat("COPY: Using normalized file for metabolomics (RUV skipped)\n")
        } else {
            cat("COPY: Warning - no normalized RDS files found for metabolomics\n")
        }
    } else if (omic_type == "lipidomics") {
        cat("COPY: Adding lipidomics-specific files\n")

        stage_qc_files <- list.files(
            current_paths$feature_qc_dir,
            pattern = "_(pre_norm|post_norm|ruv_corrected)_(pca|density|rle|correlation)\\.png$",
            full.names = TRUE
        )
        if (length(stage_qc_files) > 0) {
            for (qc_file in stage_qc_files) {
                files_to_copy <- c(files_to_copy, list(
                    list(source = qc_file, dest = "QC_figures", is_dir = FALSE, display_name = sprintf("Lipid QC: %s", basename(qc_file)))
                ))
            }
            cat(sprintf("COPY: Added %d lipidomics stage-based QC files\n", length(stage_qc_files)))
        }
        # KIT-327: each assay's figure of the RUV factors against the design, when the run wrote one
        for (qc_file in list.files(current_paths$feature_qc_dir, pattern = "_ruv_factors_design\\.png$", full.names = TRUE)) {
            files_to_copy <- c(files_to_copy, list(
                list(source = qc_file, dest = "QC_figures", is_dir = FALSE, display_name = sprintf("Lipid QC: %s", basename(qc_file)))
            ))
        }

        lipid_qc_files <- list.files(
            current_paths$feature_qc_dir,
            pattern = "(assay_metrics|combined_plots|correlation_filtered|composite_QC_figure)\\.(png|pdf)$",
            full.names = TRUE
        )
        lipid_qc_files <- setdiff(lipid_qc_files, stage_qc_files)
        if (length(lipid_qc_files) > 0) {
            for (qc_file in lipid_qc_files) {
                files_to_copy <- c(files_to_copy, list(
                    list(source = qc_file, dest = "QC_figures", is_dir = FALSE, display_name = sprintf("Lipid QC: %s", basename(qc_file)))
                ))
            }
            cat(sprintf("COPY: Added %d lipidomics QC files\n", length(lipid_qc_files)))
        }

        # KIT-077: the filtering grids the application writes to the run directory.
        filtering_grids <- list.files(current_paths$time_dir %||% character(), pattern = "_combined_plots\\.png$", full.names = TRUE)
        for (grid_file in filtering_grids) {
            files_to_copy <- c(files_to_copy, list(
                list(source = grid_file, dest = "QC_figures", is_dir = FALSE, display_name = sprintf("Lipid QC: %s", basename(grid_file)))
            ))
        }

        itsd_files <- list.files(current_paths$feature_qc_dir, pattern = "itsd.*\\.png$", full.names = TRUE)
        if (length(itsd_files) > 0) {
            for (itsd_file in itsd_files) {
                files_to_copy <- c(files_to_copy, list(
                    list(source = itsd_file, dest = "QC_figures", is_dir = FALSE, display_name = sprintf("Lipid ITSD: %s", basename(itsd_file)))
                ))
            }
            cat(sprintf("COPY: Added %d lipidomics ITSD figures\n", length(itsd_files)))
        }

        files_to_copy <- c(files_to_copy, omicsDaHeatmapCopySpec(current_paths))

        num_sig_de_dir <- file.path(current_paths$publication_graphs_dir, "NumSigDeMolecules")
        if (dir.exists(num_sig_de_dir)) {
            files_to_copy <- c(files_to_copy, list(
                list(source = num_sig_de_dir, dest = "Publication_figures/NumSigDeMolecules", is_dir = TRUE, display_name = "Num Sig DE Molecules")
            ))

            sig_files <- list.files(
                num_sig_de_dir,
                pattern = "(_num_sig_da_molecules|_num_sig_de_molecules|_num_significant_differentially_abundant_all)\\.tab$",
                full.names = TRUE
            )
            if (length(sig_files) > 0) {
                files_to_copy <- c(files_to_copy, list(
                    list(source = sig_files[1], dest = "Publication_tables", is_dir = FALSE, display_name = "Num Sig DE Molecules Tab", new_name = paste0("da_", omic_type, "_num_sig_de_molecules.tab"))
                ))
            }
        } else {
            files_to_copy <- c(files_to_copy, list(
                list(source = num_sig_de_dir, dest = "Publication_figures/NumSigDeMolecules", is_dir = TRUE, display_name = "Num Sig DE Molecules")
            ))
        }

        ruv_tsv_path <- file.path(current_paths$feature_qc_dir, "ruv_normalised_results.tsv")
        norm_tsv_path <- file.path(current_paths$feature_qc_dir, "normalised_results.tsv")
        ruv_rds_path <- file.path(current_paths$feature_qc_dir, "ruv_normalised_results.RDS")
        norm_rds_path <- file.path(current_paths$feature_qc_dir, "normalised_results.RDS")

        if (file.exists(ruv_rds_path)) {
            files_to_copy <- c(files_to_copy, list(
                list(source = ruv_rds_path, dest = "Publication_tables", is_dir = FALSE, display_name = "RUV Normalised Results RDS (Lipid)", new_name = "ruv_normalised_results.RDS")
            ))
            if (file.exists(ruv_tsv_path)) {
                files_to_copy <- c(files_to_copy, list(
                    list(source = ruv_tsv_path, dest = "Publication_tables", is_dir = FALSE, display_name = "RUV Normalised Results TSV (Lipid)", new_name = "RUV_normalised_results.tsv")
                ))
            }
            cat("COPY: Using RUV-normalized file for lipidomics\n")
        } else if (file.exists(norm_rds_path)) {
            files_to_copy <- c(files_to_copy, list(
                list(source = norm_rds_path, dest = "Publication_tables", is_dir = FALSE, display_name = "Normalised Results RDS (Lipid)", new_name = "normalised_results.RDS")
            ))
            if (file.exists(norm_tsv_path)) {
                files_to_copy <- c(files_to_copy, list(
                    list(source = norm_tsv_path, dest = "Publication_tables", is_dir = FALSE, display_name = "Normalised Results TSV (Lipid)", new_name = "normalised_results.tsv")
                ))
            }
            cat("COPY: Using normalized file for lipidomics (RUV skipped)\n")
        } else {
            cat("COPY: Warning - no normalized RDS files found for lipidomics\n")
        }
    } else if (omic_type == "transcriptomics") {
        # KIT-097: the transcriptomics output map (KIT-095's publication operations' files).
        cat("COPY: Adding transcriptomics-specific files\n")
        files_to_copy <- c(files_to_copy, transcriptomicsResultsSummaryFiles(current_paths))
    }

    # Excel files paths
    da_results_excel_path <- file.path(pub_tables_dir, paste0("DA_results_", omic_type, ".xlsx"))
    enrichment_excel_path <- file.path(pub_tables_dir, paste0("Pathway_enrichment_results_", omic_type, ".xlsx"))

    # Create combined DA workbook
    da_wb <- openxlsx::createWorkbook()
    openxlsx::addWorksheet(da_wb, "DA_Results_Index")
    da_index_data <- data.frame(Sheet = character(), Description = character(), stringsAsFactors = FALSE)
    da_files <- list.files(path = current_paths$da_output_dir, pattern = paste0("(da|de)_.+_long_annot\\.xlsx$"), full.names = TRUE)
    # KIT-097: the transcriptomics DE tables are the notebook's per-contrast CSVs.
    if (omic_type == "transcriptomics") da_files <- list.files(path = current_paths$da_output_dir, pattern = "^de_results_.+\\.csv$", full.names = TRUE)

    # KIT-108 W5: one sheet at a time. The read's garbage is collected before the sheet is written, and the sheet's data
    # and the write's garbage before the next sheet is read, so no two of these transients overlap (the report step's
    # memory, kit-108/memory). The index, sheet names and order are unchanged. A failed read warns as before and, since
    # A108-04 (F108-01), its record reaches `failed_copies` (in the former purrr::imap closure it was assigned to a local
    # copy and lost).
    for (idx in seq_along(da_files)) {
        file <- da_files[[idx]]
        sheet_name <- sprintf("DA_Sheet%d", idx)
        base_name <- basename(file) |>
            stringr::str_remove("^da_") |>
            stringr::str_remove("^de_") |>
            stringr::str_remove("_long_annot\\.xlsx$")
        if (grepl("\\.csv$", file)) base_name <- sub("^de_results_(.*)\\.csv$", "\\1", basename(file))
        da_index_data <- rbind(da_index_data, data.frame(Sheet = sheet_name, Description = base_name, stringsAsFactors = FALSE))
        data_content <- tryCatch(if (grepl("\\.csv$", file)) resultsSummaryReadCsv(file) else openxlsx::read.xlsx(file),
            error = function(e) NULL)
        gc(FALSE)
        if (!is.null(data_content)) {
            openxlsx::addWorksheet(da_wb, sheet_name)
            openxlsx::writeData(da_wb, sheet_name, data_content)
        } else {
            warning(paste0("Failed to read DA Excel file: ", file))
            failed_copies[[length(failed_copies) + 1]] <- list(type = "da_excel_read", source = file, error = "Failed to read")
        }
        rm(data_content)
        gc(FALSE)
    }
    openxlsx::writeData(da_wb, "DA_Results_Index", da_index_data)
    openxlsx::setColWidths(da_wb, "DA_Results_Index", cols = 1:2, widths = c(15, 50))
    openxlsx::addStyle(da_wb, "DA_Results_Index", style = openxlsx::createStyle(textDecoration = "bold"), rows = 1, cols = 1:2)

    # Create combined Enrichment workbook
    enrichment_wb <- openxlsx::createWorkbook()
    openxlsx::addWorksheet(enrichment_wb, "Enrichment_Index")
    enrichment_index_data <- data.frame(Sheet = character(), Contrast = character(), Direction = character(), stringsAsFactors = FALSE)
    enrichment_tsv_files <- list.files(path = current_paths$pathway_dir, pattern = "_enrichment_results\\.tsv$", full.names = TRUE)
    # KIT-219: with `enrichment_files` only those tables are read into the workbook (an index only when none is).
    if (!is.null(enrichment_files)) enrichment_tsv_files <- enrichment_tsv_files[basename(enrichment_tsv_files) %in% enrichment_files]

    purrr::imap(enrichment_tsv_files, \(file, idx) {
        base_name <- basename(file) |> stringr::str_remove("_enrichment_results\\.tsv$")
        direction <- ifelse(stringr::str_ends(base_name, "_up"), "up", ifelse(stringr::str_ends(base_name, "_down"), "down", "unknown"))
        contrast_label <- stringr::str_replace(base_name, "_(up|down)$", "")
        sheet_name <- sprintf("Enrich_Sheet%d", idx)
        enrichment_index_data <<- rbind(enrichment_index_data, data.frame(Sheet = sheet_name, Contrast = contrast_label, Direction = direction, stringsAsFactors = FALSE))
        data_content <- tryCatch(resultsSummaryReadTsv(file), error = function(e) NULL)
        if (!is.null(data_content)) {
            openxlsx::addWorksheet(enrichment_wb, sheet_name)
            openxlsx::writeData(enrichment_wb, sheet_name, data_content)
        } else {
            warning(paste0("Failed to read Enrichment TSV file: ", file))
            failed_copies[[length(failed_copies) + 1]] <<- list(type = "enrichment_tsv_read", source = file, error = "Failed to read")
        }
    })
    openxlsx::writeDataTable(enrichment_wb, "Enrichment_Index", enrichment_index_data, tableStyle = "TableStyleLight9", headerStyle = openxlsx::createStyle(textDecoration = "bold"), withFilter = TRUE)
    openxlsx::writeData(enrichment_wb, "Enrichment_Index", data.frame(Note = "Contrast represents the comparison (e.g., Group1_minus_Group2). Direction shows up-regulated or down-regulated genes."), startRow = nrow(enrichment_index_data) + 3)

    dir.create(pub_tables_dir, recursive = TRUE, showWarnings = FALSE)
    # No differential analysis tables, no workbook (it held only the index sheet's header row), as for enrichment below.
    if (length(da_files) > 0L) tryCatch(
        {
            # openxlsx only warns when the file cannot be written.
            if (!isTRUE(openxlsx::saveWorkbook(da_wb, da_results_excel_path, overwrite = TRUE, returnValue = TRUE))) {
                stop("the file could not be written")
            }
            cat(paste("Successfully saved DA results to:", da_results_excel_path, "\n"))
        },
        error = function(e) {
            warning(sprintf("Failed to save differential abundance results workbook %s: %s", da_results_excel_path, e$message))
            failed_copies[[length(failed_copies) + 1]] <<- list(type = "workbook_save", path = da_results_excel_path, error = e$message)
        }
    )

    # The report tells a workbook that could not be saved from an analysis that saved no result table by this note.
    enrichment_not_saved <- file.path(pub_tables_dir, reportEnrichmentNotSavedName(omic_type))
    if (file.exists(enrichment_not_saved)) unlink(path.expand(as.character(enrichment_not_saved)), expand = FALSE)

    # KIT-326: no enrichment tables, no enrichment workbook (it held an empty index sheet; transcriptomics and metabolomics
    # have no enrichment step).
    if (length(enrichment_tsv_files) > 0L) tryCatch(
        {
            if (!isTRUE(openxlsx::saveWorkbook(enrichment_wb, enrichment_excel_path, overwrite = TRUE, returnValue = TRUE))) {
                stop("the file could not be written")
            }
            cat(paste("Successfully saved Enrichment results to:", enrichment_excel_path, "\n"))
        },
        error = function(e) {
            warning(sprintf("Failed to save Enrichment results workbook %s: %s", enrichment_excel_path, e$message))
            failed_copies[[length(failed_copies) + 1]] <<- list(type = "workbook_save", path = enrichment_excel_path, error = e$message)
            try(writeLines("The enrichment results workbook could not be saved.", enrichment_not_saved), silent = TRUE)
        }
    )
    rm(da_wb, enrichment_wb)
    gc(FALSE)

    # Before a differential analysis its figures and tables were never made: that is not a failed copy (every omic).
    if (!workflowSummaryHasDaResults(current_paths, omic_type)) {
        da_made <- c("Interactive Volcano Plots", "Num Sig DA Molecules", "Volcano Plots", "Num Sig DE Molecules",
            "Top DE Genes")
        files_to_copy <- Filter(function(spec) !isTRUE(spec$display_name %in% da_made) || file.exists(spec$source),
            files_to_copy)
    }

    cat("\nCopying individual files/folders to Results Summary for ", omic_label, "...\n")
    cat("\nCopying individual files/folders to Results Summary for ", omic_label, "...\n")
    cat("==============================================================\n\n")

    for (file_spec in files_to_copy) {
            if (any(startsWith(file_spec$display_name, not_made)) && !file.exists(file_spec$source)) {
                cat(sprintf("%-35s not made: this analysis did not run the export that writes it\n", file_spec$display_name))
                next
            }
            dest_dir_final <- gsub("//", "/", file.path(current_paths$results_summary_dir, file_spec$dest))
            file_spec$source <- gsub("//", "/", file_spec$source)
            source_display <- file_spec$source # For display purposes

            copy_success <- TRUE
            error_msg <- NULL
            not_written <- NULL

            if (!is.null(file_spec$type) && file_spec$type == "object") {
                # ENHANCED: Use robust object sourcing - check environment first, then file
                obj <- NULL
                source_exists <- FALSE

                # KIT-030: the contrasts table and design matrix this function resolved above (its arguments,
                # else the caller's or a script's binding, else the files) are the objects to copy; the
                # by-name lookups below remain for other object sources and for scripts.
                own_object <- switch(file_spec$source, contrasts_tbl = contrasts_tbl, design_matrix = design_matrix, NULL)
                if (!is.null(own_object)) {
                    obj <- own_object
                    source_exists <- TRUE
                    cat(sprintf("    [OK] Using resolved '%s'\n", file_spec$source))
                } else if (!is.null(get0(file_spec$source, envir = parent.frame()))) {
                    obj <- get(file_spec$source, envir = parent.frame())
                    source_exists <- TRUE
                    cat(sprintf("    [OK] Found '%s' in calling environment\n", file_spec$source))
                } else if (!is.null(get0(file_spec$source, envir = .GlobalEnv))) {
                    obj <- get(file_spec$source, envir = .GlobalEnv)
                    source_exists <- TRUE
                    cat(sprintf("    [OK] Found '%s' in global environment\n", file_spec$source))
                } else {
                    # Fallback: try to load from file
                    if (file_spec$source == "design_matrix") {
                        design_matrix_file <- file.path(current_paths$source_dir, "design_matrix.tab")
                        if (file.exists(design_matrix_file)) {
                            tryCatch(
                                {
                                    obj <- readr::read_tsv(design_matrix_file, show_col_types = FALSE)
                                    source_exists <- TRUE
                                    cat(sprintf("    [OK] Loaded '%s' from file: %s\n", file_spec$source, basename(design_matrix_file)))
                                },
                                error = function(e) {
                                    error_msg <- sprintf("Failed to load %s from file %s: %s", file_spec$source, basename(design_matrix_file), e$message)
                                    cat(sprintf("    [FAIL] %s\n", error_msg))
                                }
                            )
                        } else {
                            error_msg <- sprintf("Object '%s' not found in environment and file not found: %s", file_spec$source, design_matrix_file)
                        }
                    } else if (file_spec$source == "contrasts_tbl") {
                        contrasts_file_options <- c(
                            file.path(current_paths$source_dir, "contrasts_tbl.tab"),
                            file.path(current_paths$source_dir, "contrast_strings.tab"),
                            file.path(current_paths$source_dir, "contrasts.tab")
                        )

                        for (contrasts_file in contrasts_file_options) {
                            if (file.exists(contrasts_file)) {
                                tryCatch(
                                    {
                                        obj <- readr::read_tsv(contrasts_file, show_col_types = FALSE)
                                        source_exists <- TRUE
                                        cat(sprintf("    [OK] Loaded '%s' from file: %s\n", file_spec$source, basename(contrasts_file)))
                                        break
                                    },
                                    error = function(e) {
                                        cat(sprintf("    [WARNING] Failed to load contrasts from %s: %s\n", basename(contrasts_file), e$message))
                                    }
                                )
                            }
                        }

                        if (!source_exists) {
                            error_msg <- sprintf("Object '%s' not found in environment and no readable contrasts files found", file_spec$source)
                        }
                    } else {
                        # For other objects, keep original behavior
                        error_msg <- sprintf("Object '%s' not found in parent/global environment", file_spec$source)
                    }
                }

                if (!source_exists) {
                    if (is.null(error_msg)) {
                        error_msg <- sprintf("Object '%s' not found in environment or files", file_spec$source)
                    }
                }
            } else {
                source_exists <- if (file_spec$is_dir) dir.exists(file_spec$source) else file.exists(file_spec$source)
                if (!source_exists) error_msg <- sprintf("Source %s not found: %s", if (file_spec$is_dir) "directory" else "file", file_spec$source)
            }

            if (source_exists) {
                dir.create(dest_dir_final, recursive = TRUE, showWarnings = FALSE)
                if (!is.null(file_spec$type) && file_spec$type == "object") {
                    tryCatch(
                        {
                            # Use the already-loaded object instead of getting from environment again
                            if (is.null(obj)) {
                                obj <- get(file_spec$source, envir = parent.frame()) # Fallback for other objects
                            }
                            dest_path <- file.path(dest_dir_final, file_spec$save_as)
                            write.table(obj, file = dest_path, sep = "\t", row.names = FALSE, quote = FALSE)
                            if (!file.exists(dest_path) || (file.exists(dest_path) && file.size(dest_path) == 0 && nrow(obj) > 0)) {
                                copy_success <- FALSE
                                error_msg <- "Failed to write object or file is empty"
                            }
                        },
                        error = function(e) {
                            copy_success <<- FALSE
                            error_msg <<- sprintf("Error writing object: %s", e$message)
                        }
                    )
                } else if (file_spec$is_dir) {
                    # REWRITTEN: Robust directory copy logic using relative paths
                    all_source_files_rel <- list.files(file_spec$source, recursive = TRUE, full.names = FALSE)

                    if (length(all_source_files_rel) > 0) {
                        failed_in_dir <- 0

                        copy_results <- sapply(all_source_files_rel, function(rel_path) {
                            src_file <- file.path(file_spec$source, rel_path)
                            dest_file <- file.path(dest_dir_final, rel_path)

                            # Ensure destination directory exists
                            dir.create(dirname(dest_file), recursive = TRUE, showWarnings = FALSE)

                            # Copy the file
                            success <- file.copy(src_file, dest_file, overwrite = TRUE)
                            if (!success) failed_in_dir <<- failed_in_dir + 1
                            return(success)
                        })

                        if (!all(copy_results)) {
                            not_written <- file.path(dest_dir_final, all_source_files_rel[!unlist(copy_results)])
                            copy_success <- FALSE
                            error_msg <- sprintf("Failed to copy %d/%d files from %s", failed_in_dir, length(all_source_files_rel), file_spec$source)
                        } else {
                            # Verify counts match roughly
                            dest_files_count <- length(list.files(dest_dir_final, recursive = TRUE))
                            if (dest_files_count < length(all_source_files_rel)) {
                                # This might happen if overwrite failed silently or something odd, but file.copy returned true?
                                # We rely on file.copy return value mostly.
                            }
                        }
                    } else {
                        message(sprintf("Source directory %s is empty. Nothing to copy.", file_spec$source))
                    }
                } else {
                    dest_path <- file.path(dest_dir_final, if (!is.null(file_spec$new_name)) file_spec$new_name else basename(file_spec$source))
                    if (!file.copy(from = file_spec$source, to = dest_path, overwrite = TRUE)) {
                        copy_success <- FALSE
                        error_msg <- "Failed to copy file"
                    } else if (file.exists(file_spec$source) && file.exists(dest_path) && file.size(file_spec$source) != file.size(dest_path)) {
                        copy_success <- FALSE
                        error_msg <- sprintf("File size mismatch: source=%d, dest=%d bytes", file.size(file_spec$source), file.size(dest_path))
                    }
                }
            }

            if (!source_exists || !copy_success) {
                # The files that were not written, for the page.
                if (is.null(not_written) && !isTRUE(file_spec$is_dir)) not_written <- file.path(dest_dir_final,
                    file_spec$save_as %||% file_spec$new_name %||% basename(file_spec$source))
                failed_copies[[length(failed_copies) + 1]] <- list(files = not_written, type = if (!is.null(file_spec$type) && file_spec$type == "object") "object" else if (file_spec$is_dir) "directory" else "file", source = source_display, destination = dest_dir_final, display_name = file_spec$display_name, error = error_msg)
            }
            cat(sprintf("%-35s [%s -> %s] %s\n", file_spec$display_name, if (source_exists) "[OK]" else "[FAIL]", if (copy_success && source_exists) "[OK]" else "[FAIL]", if (!is.null(file_spec$type) && file_spec$type == "object") "Object" else if (file_spec$is_dir) "Directory" else "File"))
            if (!is.null(error_msg)) cat(sprintf("%35s Error: %s\n", "", error_msg))
    }

    cat("\nLegend: [OK] = exists/success, [FAIL] = missing/failed\n")
    cat("Arrow (->) shows source -> destination status\n")

    if (length(failed_copies) > 0) {
        cat("\nFailed Copies Summary:\n")
        cat("\nFailed Copies Summary:\n")
        cat("=====================================\n")
        lapply(failed_copies, function(failure) {
            cat(sprintf("\n%s: %s\n", failure$display_name, failure$error))
            cat(sprintf("  Source: %s\n", as.character(failure$source))) # Ensure source is char
            cat(sprintf("  Destination Attempted: %s\n", failure$destination))
        })
        warning(sprintf("%d files/objects/directories failed to copy correctly", length(failed_copies)))
        warning(sprintf("%d files/objects/directories failed to copy correctly", length(failed_copies)))
    }
    cat("--- End of copyToResultsSummary ---\n\n")
    cat("--- End of copyToResultsSummary ---\n\n")
    # KIT-219: the files left out are a record, not a failure (the summary and the warning above count failures only).
    if (length(enrichment_left_out) > 0L) {
        failed_copies[[length(failed_copies) + 1L]] <- list(type = "enrichment_not_current", files = enrichment_left_out,
            display_name = "Enrichment files not made by the current enrichment")
    }
    invisible(failed_copies)
}

#' The heat maps of lipidomics and metabolomics: those the differential analysis writes (`Heatmaps/`) and those saved
#' with Save Heatmap (`Heatmap/`), each listed when its folder holds any. Their absence is not a failed copy (the Summary
#' says that none is included).
#' @param current_paths The experiment's paths.
#' @return A list of file specifications in `copyToResultsSummary`'s shape, possibly empty.
#' @noRd
omicsDaHeatmapCopySpec <- function(current_paths) {
    shown <- c(Heatmaps = "Differential abundance heatmaps", Heatmap = "Saved Heatmaps")
    specs <- lapply(names(shown), function(folder) {
        source <- file.path(current_paths$publication_graphs_dir, folder)
        if (!length(list.files(source, recursive = TRUE))) return(NULL)
        list(source = source, dest = paste0("Publication_figures/", folder), is_dir = TRUE, display_name = shown[[folder]])
    })
    Filter(Negate(is.null), specs)
}

#' Whether the analysis record in `source_dir` says that the RUVs step applied no factor. FALSE without a record.
#' @noRd
trxRecordSaysNoRuv <- function(source_dir) {
    path <- if (length(source_dir) == 1L) file.path(source_dir, "analysis_record.json") else ""
    if (!file.exists(path)) return(FALSE)
    record <- tryCatch(jsonlite::read_json(path, simplifyVector = FALSE), error = function(error) NULL)
    ruvs <- Filter(function(step) identical(step$operation, "trx_ruvs"), record$steps %||% list())
    if (!length(ruvs)) return(FALSE)
    outcomes <- ruvs[[length(ruvs)]]$outcomes
    isFALSE(outcomes$ruv_applied) || identical(as.numeric(unlist(outcomes$k)), 0)
}

#' The transcriptomics results-summary files (KIT-097's output map): KIT-095's publication operations' files by the
#' notebook's names. The Glimma pages are store assets, not files, and are not copied.
#' @param current_paths The experiment's paths.
#' @return File specifications in `copyToResultsSummary`'s shape.
#' @noRd
transcriptomicsResultsSummaryFiles <- function(current_paths) {
    graphs <- current_paths$publication_graphs_dir
    qc <- current_paths$gene_qc_dir %||% current_paths$feature_qc_dir
    da <- current_paths$da_output_dir
    file <- function(dir, name, dest, label) list(source = file.path(dir, name), dest = dest, is_dir = FALSE, display_name = label)
    folder <- function(name, label) list(source = file.path(graphs, name), dest = file.path("Publication_figures", name), is_dir = TRUE, display_name = label)
    figures <- function(dir, stem, dest, label) lapply(c(".png", ".pdf"), function(ext) file(dir, paste0(stem, ext), dest, paste(label, ext)))
    de_tables <- list.files(da, pattern = "^de_results_.+\\.csv$")
    specs <- c(list(file(graphs, "canonical_correlation_optimization_summary.xlsx", "Publication_tables", "RUV Grid Optimisation Workbook"),
            # T-4: the name the run wrote; a project of an earlier version holds the first name whether RUV ran or not
            trxResultsDisplayTable(file, qc, trxRecordSaysNoRuv(current_paths$source_dir)),
            file(da, "top_de_genes.tsv", "Publication_tables", "Top DE Genes"),
            folder("Volcano_Plots", "Volcano Plots"), folder("NumSigDeMolecules", "Num Sig DE Molecules")),
        figures(graphs, "canonical_correlation_panels", "Publication_figures", "CCA Panels"),
        figures(graphs, "normalization_comparison_grid", "QC_figures", "Normalisation Comparison Grid"),
        figures(graphs, "ruviii_before_and_after", "QC_figures", "RUVIII Before and After"),
        lapply(de_tables, function(name) file(da, name, "Publication_tables", paste("Differential abundance results", name))))
    # KIT-326: the canonical-correlation workbook and panels are written only by the earlier RUV grid (the declared RUV
    # design, the default, has none), so they are listed only when they exist; every other file is still required.
    grid_only <- startsWith(vapply(specs, function(spec) spec$display_name, ""), "CCA Panels") |
        vapply(specs, function(spec) identical(spec$display_name, "RUV Grid Optimisation Workbook"), logical(1))
    specs <- specs[!(grid_only & !vapply(specs, function(spec) file.exists(spec$source), logical(1)))]
    # KIT-327: the figure of the RUV factors against the design, listed only when the run wrote one
    factors_design <- file.path(graphs, ruvFactorsDesignFileName())
    # The sample-correlation figures of the stages, and the heat maps saved with 'Save Heatmap': each only when there.
    # The three normalisation stages only: an export's own figure (ruviii) can be of an earlier normalisation.
    correlations <- list.files(qc %||% character(), pattern = "^trx_(raw|tmm|ruvs)_correlation\\.png$")
    c(specs, if (file.exists(factors_design)) list(file(graphs, ruvFactorsDesignFileName(), "QC_figures",
        "RUV factors against the study design")),
        lapply(correlations, function(name) file(qc, name, "QC_figures", paste("Sample correlation", name))),
        omicsDaHeatmapCopySpec(current_paths))
}

#' The columns of the result tables that hold identifiers or names: they are read as text into the workbooks, so that
#' 1.10 stays 1.10.
#' @noRd
RESULTS_SUMMARY_ID_COLUMNS <- c("GeneID", "GeneName", "DisplaySymbol", "term_id", "term_name", "ID", "Description",
    "geneID", "core_enrichment", "intersection")

#' @noRd
resultsSummaryReadCsv <- function(file) {
    headers <- names(utils::read.csv(file, check.names = FALSE, nrows = 1L))
    utils::read.csv(file, check.names = FALSE,
        colClasses = ifelse(headers %in% RESULTS_SUMMARY_ID_COLUMNS, "character", NA_character_))
}

#' @noRd
resultsSummaryReadTsv <- function(file) {
    headers <- names(readr::read_tsv(file, n_max = 0L, show_col_types = FALSE))
    ids <- intersect(headers, RESULTS_SUMMARY_ID_COLUMNS)
    readr::read_tsv(file, show_col_types = FALSE, col_types = do.call(readr::cols,
        stats::setNames(lapply(ids, function(x) readr::col_character()), ids)))
}

#' The transcriptomics display table Copy takes: the one of the name the run recorded writes (a table of the other name,
#' left by an earlier run, is not preferred), else the one the folder holds.
#' @noRd
trxResultsDisplayTable <- function(file, qc, no_ruv) {
    names <- trxDisplayLogCpmFiles(!no_ruv)
    name <- if (length(qc) && !file.exists(file.path(qc, names[[1L]])) && file.exists(file.path(qc, names[[2L]]))) {
        names[[2L]]
    } else names[[1L]]
    file(qc, name, "Publication_tables", if (no_ruv || identical(name, "normalised_log_values.tsv")) {
        "TMM logCPM, no RUV applied (display only)"
    } else "RUVs-corrected logCPM (display only)")
}
