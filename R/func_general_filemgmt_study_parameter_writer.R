# KIT-263: the configuration sections of the other omics that every proteomics project copies in from the package's
# config.ini (its Metabolomics and Transcriptomics blocks); a proteomics study_parameters.txt does not print them.
#' @noRd
studyParameterForeignSections <- list(proteomics = c("metaboliteIntensityFiltering",
    "removeMetabolitesWithOnlyOneReplicate", "transcriptIntensityFiltering", "removeTranscriptsWithOnlyOneReplicate"))

# Updated function to extract parameters from S4 @args slot
#' @title Create workflow arguments from config
#' @param workflow_name Character string, name of the workflow
#' @param description Character string, description of the analysis
#' @param organism_name Character string, organism name (optional)
#' @param taxon_id Character string or numeric, taxon ID (optional)
#' @param source_dir_path Character string, path to save the study_parameters.txt file
#' @param final_s4_object S4 object containing workflow parameters in @args slot (optional)
#' @param contrasts_tbl Data frame, contrasts table (optional)
#' @param workflow_data List containing workflow state and optimization results (optional)
#' @param omic_type The omic whose study parameters are written; for `"proteomics"` the configuration sections of the other omics are not printed. `NULL` (the default, as for scripted calls) prints every section, as before.
#' @export
createWorkflowArgsFromConfig <- function(workflow_name, description = "",
                                         organism_name = NULL, taxon_id = NULL,
                                         source_dir_path = NULL,
                                         final_s4_object = NULL,
                                         contrasts_tbl = NULL,
                                         workflow_data = NULL,
                                         omic_type = NULL) {
    # Validate required inputs
    if (missing(workflow_name) || !is.character(workflow_name) || length(workflow_name) != 1) {
        stop("workflow_name must be a single character string")
    }

    if (is.null(source_dir_path) || !is.character(source_dir_path) || length(source_dir_path) != 1) {
        stop("source_dir_path must be a single character string")
    }

    if (!dir.exists(source_dir_path)) {
        stop("source_dir_path directory does not exist: ", source_dir_path)
    }

    cat("WORKFLOW ARGS: Starting parameter extraction\n")
    # What a loaded `.rds` recorded of its run (NULL for a run of this session or of an archive).
    loaded <- if (!is.null(workflow_data)) shiny::isolate(workflow_data$session_norm_tab$ruv_inputs)
    if (!isTRUE(loaded$from_rds)) loaded <- NULL

    # KIT-033: on the on-disk DIA path the analysis record is the source; values are written in full with the
    # record's own formatter and the record's step parameters are added. Other owners keep the current writer.
    manager <- if (!is.null(workflow_data)) shiny::isolate(workflow_data$state_manager) else NULL
    analysis_record <- if (inherits(manager, "DIAStateAdapter") && usesDIAReferenceStates(manager))
        tryCatch(buildWorkflowAnalysisRecord(manager), error = function(e) {
            cat(sprintf("WORKFLOW ARGS: analysis record unavailable: %s\n", conditionMessage(e)))
            NULL
        }) else NULL
    # Enrichment settings are printed for an enrichment of the current analysis only: a record without an enrichment
    # step holds none, whatever an earlier run left in the window. Without a record nothing is left out.
    enrichment_current <- is.null(analysis_record) ||
        any(vapply(analysis_record$steps, function(step) identical(step$operation, "enrichment"), logical(1)))

    # Extract parameters from S4 object @args if provided
    s4_params <- list()
    component_parameters <- isSavedWorkflowReference(final_s4_object) &&
        usesDIAReferenceStates(workflow_data$state_manager)
    if (component_parameters) s4_params <- omicsAnalysisArgs(readDIAStateMetadata(
        workflow_data$state_manager, final_s4_object)$data$slots$args)
    # Check if final_s4_object has @args slot
    s4_has_args <- tryCatch(
        {
            component_parameters || (!is.null(final_s4_object) && isS4(final_s4_object) &&
                !is.null(final_s4_object@args))
        },
        error = function(e) {
            FALSE
        }
    )

    if (s4_has_args) {
        cat("WORKFLOW ARGS: Extracting parameters from S4 @args slot\n")

        tryCatch(
            {
                if (!component_parameters) s4_params <- omicsAnalysisArgs(final_s4_object@args)
                cat(sprintf("WORKFLOW ARGS: Found %d function groups in S4 @args\n", length(s4_params)))

                # Log the function groups for debugging
                for (func_name in names(s4_params)) {
                    param_count <- length(s4_params[[func_name]])
                    cat(sprintf("WORKFLOW ARGS: Function '%s' has %d parameters\n", func_name, param_count))
                }
            },
            error = function(e) {
                cat(sprintf("WORKFLOW ARGS: Error extracting S4 params: %s\n", e$message))
                s4_params <- list()
            }
        )
    } else {
        cat("WORKFLOW ARGS: No S4 object provided or S4 @args is NULL\n")
    }

    # Fallback config_list: the workflow bus (the application), else the global environment (scripts)
    config_list <- if (!is.null(workflow_data) && is.list(workflow_data$config_list)) {
        workflow_data$config_list
    } else if (exists("config_list", envir = .GlobalEnv)) {
        get("config_list", envir = .GlobalEnv)
    } else {
        list()
    }

    cat(sprintf("WORKFLOW ARGS: Fallback config_list has %d sections\n", length(config_list)))

    # KIT-263: the other omics' sections are left out of the two printed blocks; local copies only, the object's
    # @args and the bus's config_list are not changed.
    if (identical(omic_type, "proteomics")) {
        foreign <- studyParameterForeignSections$proteomics
        s4_params <- s4_params[!seq_along(s4_params) %in% which(names(s4_params) %in% foreign)]
        config_list <- config_list[!seq_along(config_list) %in% which(names(config_list) %in% foreign)]
    }

    # KIT-324: on the DIA with limpa route the sections of steps it does not run are left out of the printed blocks.
    workflow_type <- studyParameterWorkflowType(s4_params, config_list)
    if (!is.na(workflow_type) && !is.null(studyParameterUnusedSections[[workflow_type]])) {
        unused <- studyParameterUnusedSections[[workflow_type]]
        s4_params <- s4_params[!seq_along(s4_params) %in% which(names(s4_params) %in% unused)]
        config_list <- config_list[!seq_along(config_list) %in% which(names(config_list) %in% unused)]
    }
    if (!is.null(omic_type) && !identical(omic_type, "proteomics")) {
        limpa <- c("limpaDpcQuant", "limpaProteinNormalisation")
        s4_params <- s4_params[!seq_along(s4_params) %in% which(names(s4_params) %in% limpa)]
        config_list <- config_list[!seq_along(config_list) %in% which(names(config_list) %in% limpa)]
    }
    if (!enrichment_current) {
        s4_params <- s4_params[!seq_along(s4_params) %in% which(names(s4_params) %in% "enrichmentAnalysisUI")]
        config_list <- config_list[!seq_along(config_list) %in% which(names(config_list) %in% "enrichmentAnalysisUI")]
    }
    recorded <- c(s4_params, config_list)
    limpa_method <- studyParameterRecordOutcome(analysis_record, "protein_between_sample_normalisation", "norm_method")
    s4_params <- studyParameterUsedValues(s4_params, recorded, limpa_method)
    config_list <- studyParameterUsedValues(config_list, recorded, limpa_method)
    facts <- studyParameterFacts(analysis_record, manager)
    by_step <- studyParameterStepSections(s4_params, config_list,
        if (identical(omic_type, "proteomics")) facts, workflow_type)
    s4_params <- by_step$s4_params
    config_list <- by_step$config_list

    # Every formula printed is the one the analysis record says was fitted: the settings the object and the
    # configuration carry can be the design's, edited since on the analysis page. Local copies only.
    # Transcriptomics' record holds the fitted formula with the fitted model, not among the settings.
    fitted <- if (identical(omic_type, "transcriptomics")) {
        as.character(unlist(analysis_record$analyses$differential_abundance$model$formula_used))
    } else studyParameterFittedFormula(analysis_record)
    # Transcriptomics fits the omic's own model: with no analysis yet, a formula typed in an older project is not
    # printed at all.
    if (identical(omic_type, "transcriptomics") && !omicsDesignScalarString(fitted)) {
        for (name in c("deAnalysisParameters", "daAnalysisUI", "differentialAbundanceAnalysis",
            "differentialAbundanceAnalysisHelper")) {
            if (!is.null(s4_params[[name]]$formula_string)) s4_params[[name]]$formula_string <- NULL
            if (!is.null(config_list[[name]]$formula_string)) config_list[[name]]$formula_string <- NULL
        }
    }
    if (omicsDesignScalarString(fitted)) {
        s4_params <- setStudyParameterFormula(s4_params, fitted)
        config_list <- setStudyParameterFormula(config_list, fitted)
    }

    # And the comparisons and thresholds are those of the analysis record: the object's arguments hold those of the
    # first analysis run on the table.
    if (identical(omic_type, "proteomics")) s4_params <- studyParameterAnalysedValues(s4_params, analysis_record)
    # The same for the thresholds of the differential analysis settings, for every omic: the configuration holds the
    # shipped ones.
    if (inherits(manager, "DIAStateAdapter") && usesDIAReferenceStates(manager)) {
        s4_params <- studyParameterDeValues(s4_params, analysis_record, omic_type)
        config_list <- studyParameterDeValues(config_list, analysis_record, omic_type)
    }

    # Extract RUV optimization results from workflow_data if available
    ruv_optimization_result <- NULL
    if (!is.null(workflow_data)) {
        cat("WORKFLOW ARGS: Checking for RUV optimization results in workflow_data\n")

        # KIT-018: on the on-disk DIA default the accepted normalisation product is the source.
        accepted_ruv <- tryCatch(resolveDIARuvOptimizationResult(workflow_data$state_manager), error = function(e) NULL)
        # Check multiple possible locations for RUV optimization results
        # First check for plural (metabolomics per-assay format)
        if (!is.null(accepted_ruv)) {
            ruv_optimization_result <- accepted_ruv
            cat("WORKFLOW ARGS: Found RUV optimization results in the accepted normalisation product\n")
        } else if (!is.null(workflow_data$ruv_optimization_results)) {
            ruv_optimization_result <- workflow_data$ruv_optimization_results
            cat("WORKFLOW ARGS: Found RUV optimization results in workflow_data$ruv_optimization_results (plural)\n")
        } else if (!is.null(workflow_data$ruv_optimization_result)) {
            ruv_optimization_result <- workflow_data$ruv_optimization_result
            cat("WORKFLOW ARGS: Found RUV optimization results in workflow_data$ruv_optimization_result\n")
        } else if (!is.null(workflow_data$state_manager)) {
            # Try to get RUV results from state manager config
            tryCatch(
                {
                    current_state_config <- workflow_data$state_manager$getStateConfig(workflow_data$state_manager$current_state)
                    if (!is.null(current_state_config$ruv_optimization_result)) {
                        ruv_optimization_result <- current_state_config$ruv_optimization_result
                        cat("WORKFLOW ARGS: Found RUV optimization results in state manager config\n")
                    }
                },
                error = function(e) {
                    cat(sprintf("WORKFLOW ARGS: Could not extract RUV results from state manager: %s\n", e$message))
                }
            )
        }

        # Also check if there's a saved RUV file
        if (is.null(ruv_optimization_result) && !is.null(source_dir_path)) {
            ruv_file <- file.path(source_dir_path, "ruv_optimization_results.RDS")
            if (file.exists(ruv_file)) {
                tryCatch(
                    {
                        loaded_result <- readRDS(ruv_file)
                        # Check if loaded result indicates RUV was skipped
                        if (isTRUE(loaded_result$ruv_skipped)) {
                            cat(sprintf("WORKFLOW ARGS: Loaded RUV skip result from file: %s\n", ruv_file))
                            ruv_optimization_result <- loaded_result
                        } else {
                            # Only use file if it's NOT a skip result (backwards compatibility)
                            ruv_optimization_result <- loaded_result
                            cat(sprintf("WORKFLOW ARGS: Loaded RUV optimization results from file: %s\n", ruv_file))
                        }
                    },
                    error = function(e) {
                        cat(sprintf("WORKFLOW ARGS: Could not load RUV file: %s\n", e$message))
                    }
                )
            }
        }
    }
    # On DIA with limpa the bus and the project folder can hold an earlier RUV run; the table analysed names its own.
    if (inherits(manager, "DIAStateAdapter") && usesDIAReferenceStates(manager) &&
        identical(manager$workflow_type, "DIA_LIMPA") && !isTRUE(ruv_optimization_result$ruv_skipped)) {
        ruv_optimization_result <- tryCatch(studyParameterTableRuvResult(manager),
            error = function(e) {
                cat(sprintf("WORKFLOW ARGS: RUV result of the table unavailable: %s\n", conditionMessage(e)))
                NULL
            })
    }

    # Merge S4 parameters with config_list (S4 takes precedence)
    merged_config <- config_list

    if (length(s4_params) > 0) {
        cat("WORKFLOW ARGS: Merging S4 parameters with config_list\n")

        # S4 parameters override config_list parameters
        for (func_name in names(s4_params)) {
            if (is.list(s4_params[[func_name]]) && length(s4_params[[func_name]]) > 0) {
                merged_config[[func_name]] <- s4_params[[func_name]]
                cat(sprintf(
                    "WORKFLOW ARGS: Updated '%s' section with %d S4 parameters\n",
                    func_name, length(s4_params[[func_name]])
                ))
            }
        }
    }

    git_info <- resolveWorkflowGitInfo()

    # VAL-1184 D4: the organism and taxon the project records (the analysis record, so that the two files agree), else the
    # workflow's own (the import screen's), are read before any global.
    if (is.null(organism_name)) organism_name <- analysis_record$organism$organism_name
    if (is.null(taxon_id)) taxon_id <- analysis_record$organism$taxon_id
    if (!is.null(workflow_data)) {
        if (is.null(organism_name)) organism_name <- workflow_data$organism_name
        if (is.null(taxon_id)) taxon_id <- workflow_data$taxon_id
    }

    # Get organism information from session if not provided
    if (is.null(organism_name) && exists("organism_name", envir = .GlobalEnv)) {
        organism_name <- get("organism_name", envir = .GlobalEnv)
    }

    if (is.null(taxon_id) && exists("taxon_id", envir = .GlobalEnv)) {
        taxon_id <- get("taxon_id", envir = .GlobalEnv)
    }

    # Get contrasts_tbl if not provided
    if (is.null(contrasts_tbl)) {
        if (exists("contrasts_tbl", envir = parent.frame())) {
            contrasts_tbl <- get("contrasts_tbl", envir = parent.frame())
        } else if (exists("contrasts_tbl", envir = .GlobalEnv)) {
            contrasts_tbl <- get("contrasts_tbl", envir = .GlobalEnv)
        }
    }

    # Build the output content
    output_lines <- c(
        "Study Parameters",
        "================",
        "",
        "Basic Information:",
        "-----------------",
        paste("Workflow Name:", workflow_name),
        paste("Description:", if (nzchar(description)) description else "N/A"),
        paste("Timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
        ""
    )

    # Add git/version information
    if (!is.null(git_info) && is.list(git_info)) {
        git_lines <- c(
            "Version Information:",
            "--------------------",
            paste("Repository:", ifelse(!is.null(git_info$repo) && !is.na(git_info$repo), git_info$repo, "N/A")),
            paste("Branch:", ifelse(!is.null(git_info$branch) && !is.na(git_info$branch), git_info$branch, "N/A")),
            paste("Commit:", ifelse(!is.null(git_info$commit_sha) && !is.na(git_info$commit_sha), substr(git_info$commit_sha, 1, 7), "N/A")),
            paste("Commit Timestamp:", ifelse(!is.null(git_info$timestamp) && !is.na(git_info$timestamp), git_info$timestamp, "N/A"))
        )

        # Add package version if available
        if (!is.null(git_info$package_version)) {
            git_lines <- c(git_lines, paste("Package Version:", git_info$package_version))
        }

        # Add source info (local_git or package_info)
        if (!is.null(git_info$source)) {
            source_text <- if (git_info$source == "local_git") {
                "Local Git Repository"
            } else {
                "Installed Package"
            }
            git_lines <- c(git_lines, paste("Source:", source_text))
        }

        git_lines <- c(git_lines, "")
        output_lines <- c(output_lines, git_lines)
    }

    # Add organism information
    if (!is.null(organism_name) && !is.na(organism_name) && nzchar(organism_name)) {
        organism_lines <- c(
            "Organism Information:",
            "---------------------",
            paste("Organism Name:", organism_name)
        )
        if (!is.null(taxon_id) && !is.na(taxon_id) && nzchar(taxon_id)) {
            organism_lines <- c(organism_lines, paste("Taxon ID:", taxon_id))
        }
        organism_lines <- c(organism_lines, "")
        output_lines <- c(output_lines, organism_lines)
    }

    # -- Metabolomics-Specific Sections --
    metab_params <- NULL
    if (!is.null(final_s4_object) && inherits(final_s4_object, "MetaboliteAssayData")) {
        cat("WORKFLOW ARGS: Detected MetaboliteAssayData - extracting metabolomics parameters\n")
        metab_params <- extractMetabS4Params(final_s4_object)

        # Add Assay Information section
        if (!is.null(metab_params$assay_info)) {
            assay_info <- metab_params$assay_info
            assay_lines <- c(
                "Assay Information:",
                "-------------------",
                paste("* Number of Assays:", assay_info$num_assays %||% "N/A"),
                paste("* Assay Names:", assay_info$assay_names %||% "N/A"),
                paste("* Total Metabolites:", assay_info$total_metabolites %||% "N/A")
            )

            # Add per-assay metabolite counts
            if (!is.null(assay_info$metabolites_per_assay) && length(assay_info$metabolites_per_assay) > 0) {
                assay_lines <- c(assay_lines, "* Metabolites per Assay:")
                for (assay_name in names(assay_info$metabolites_per_assay)) {
                    count <- assay_info$metabolites_per_assay[[assay_name]]
                    assay_lines <- c(assay_lines, sprintf("    - %s: %s", assay_name, count))
                }
            }

            assay_lines <- c(assay_lines, "")
            output_lines <- c(output_lines, assay_lines)
            cat("WORKFLOW ARGS: Added Assay Information section\n")
        }

        # Add ITSD Normalization section
        if (!is.null(metab_params$itsd_normalization)) {
            itsd <- metab_params$itsd_normalization
            itsd_lines <- c(
                "ITSD Normalization:",
                "-------------------",
                studyParameterAppliedLine(itsd$applied),
                # G1-16: the count per assay, also where it is 0 and nothing was applied. It stands before the features
                # list, which the report parsers read as a section of its own.
                if (!is.null(itsd$used_per_assay)) paste("* Standards Used Per Assay:", itsd$used_per_assay)
            )

            if (isTRUE(itsd$applied)) {
                itsd_lines <- c(
                    itsd_lines,
                    paste("* Method Type:", itsd$method_type %||% "N/A"),
                    paste("* Aggregation:", itsd$aggregation %||% "N/A"),
                    paste("* Pattern Columns:", itsd$pattern_columns %||% "N/A"),
                    paste("* ITSD Removed After Normalization:", if (isTRUE(itsd$removed_after_norm)) "Yes" else if (isFALSE(itsd$removed_after_norm)) "No" else "Not recorded")
                )
                if (!is.null(itsd$timestamp) && !is.na(itsd$timestamp)) {
                    itsd_lines <- c(itsd_lines, paste("* Timestamp:", itsd$timestamp))
                }
                # KIT-260 (VAL-241, OD-3 (a)): the analysis record's note, where the stored pattern matched names through the
                # alternatives the corrected MS-DIAL default removed (no line otherwise: the block is as before).
                itsd_note <- omicsItsdRecordNote(analysis_record)
                if (!is.null(itsd_note)) itsd_lines <- c(itsd_lines, paste("* Note:", itsd_note))

                # Add per-assay ITSD feature names
                if (!is.null(itsd$features_per_assay) && is.list(itsd$features_per_assay) && length(itsd$features_per_assay) > 0) {
                    itsd_lines <- c(itsd_lines, "* ITSD Features Per Assay:")
                    for (assay_name in names(itsd$features_per_assay)) {
                        features <- itsd$features_per_assay[[assay_name]]
                        count <- length(features)
                        # Show first few feature names, truncate if many
                        preview <- if (count <= 5) {
                            paste(features, collapse = ", ")
                        } else {
                            paste(c(head(features, 5), sprintf("... +%d more", count - 5)), collapse = ", ")
                        }
                        itsd_lines <- c(itsd_lines, sprintf("    - %s (%d features): %s", assay_name, count, preview))
                    }
                    cat(sprintf("WORKFLOW ARGS: Added ITSD features for %d assays\n", length(itsd$features_per_assay)))
                }
            }

            itsd_lines <- c(itsd_lines, "")
            output_lines <- c(output_lines, itsd_lines)
            cat("WORKFLOW ARGS: Added ITSD Normalization section\n")
        }

        # Add Log Transformation section
        if (!is.null(metab_params$log_transformation)) {
            log_trans <- metab_params$log_transformation
            log_lines <- c(
                "Log Transformation:",
                "------------------",
                studyParameterAppliedLine(log_trans$applied)
            )

            if (isTRUE(log_trans$applied)) {
                # KIT-172: plain log2 (offset 0) is stated as such; a recorded offset above 0 as before.
                log_lines <- c(
                    log_lines,
                    if (isTRUE(log_trans$offset == 0)) "* Transform: log2" else paste("* Offset:", log_trans$offset %||% "N/A")
                )
            }

            log_lines <- c(log_lines, "")
            output_lines <- c(output_lines, log_lines)
            cat("WORKFLOW ARGS: Added Log Transformation section\n")
        }

        # Add Between-Sample Normalization section
        # An analysis loaded from an `.rds`: the object may not name the method; the file's own setting is then the record.
        if (!is.null(loaded) && (is.null(metab_params$normalisation_method) || is.na(metab_params$normalisation_method))) {
            metab_params$normalisation_method <- loaded$norm_method %||% "not recorded"
        }
        if (!is.null(metab_params$normalisation_method) && !is.na(metab_params$normalisation_method)) {
            norm_lines <- c(
                "Between-Sample Normalization:",
                "-----------------------------",
                paste("* Method:", metab_params$normalisation_method),
                ""
            )
            output_lines <- c(output_lines, norm_lines)
            cat("WORKFLOW ARGS: Added Normalization Method section\n")
        }

        # KIT-255 (VAL-283): the samples the correlation filter set missing in one assay (nothing is written without any).
        output_lines <- c(output_lines, omicsCorrelationExclusionStudyLines(metab_params$correlation_exclusions))

        # Add Metadata section
        if (!is.null(metab_params$metadata) && length(metab_params$metadata) > 0) {
            meta <- metab_params$metadata
            meta_lines <- c(
                "Metabolomics Metadata:",
                "----------------------",
                paste("* Metabolite ID Column:", meta$metabolite_id_column %||% "N/A"),
                paste("* Annotation ID Column:", meta$annotation_id_column %||% "N/A"),
                paste("* Database Identifier Type:", meta$database_identifier_type %||% "N/A"),
                paste("* Sample ID Column:", meta$sample_id %||% "N/A"),
                paste("* Group ID Column:", meta$group_id %||% "N/A")
            )

            if (!is.null(meta$n_samples)) {
                meta_lines <- c(
                    meta_lines,
                    paste("* Number of Samples:", meta$n_samples),
                    paste("* Number of Groups:", meta$n_groups %||% "N/A"),
                    paste("* Group Names:", meta$group_names %||% "N/A")
                )
            }

            if (!is.null(meta$internal_standard_regex) && !is.na(meta$internal_standard_regex)) {
                meta_lines <- c(
                    meta_lines,
                    paste("* Internal Standard Regex:", meta$internal_standard_regex)
                )
            }

            meta_lines <- c(meta_lines, "")
            output_lines <- c(output_lines, meta_lines)
            cat("WORKFLOW ARGS: Added Metabolomics Metadata section\n")
        }

        # Add RUV-III Batch Correction section from S4 params (metabolomics-specific)
        if (!is.null(metab_params$ruv_params) && isTRUE(metab_params$ruv_params$applied)) {
            ruv_section <- c(
                "RUV-III Batch Correction:",
                "-------------------------",
                "* Status: Applied"
            )

            if (isTRUE(metab_params$ruv_params$per_assay)) {
                # Per-assay RUV parameters
                ruv_section <- c(
                    ruv_section,
                    paste("* Grouping Variable:", metab_params$ruv_params$grouping_variable %||% "N/A"),
                    "* Per-Assay Parameters:"
                )
                for (assay_name in names(metab_params$ruv_params$k_per_assay)) {
                    k_val <- metab_params$ruv_params$k_per_assay[[assay_name]]
                    ctrl_count <- if (!is.null(metab_params$ruv_params$ctrl_per_assay[[assay_name]])) {
                        metab_params$ruv_params$ctrl_per_assay[[assay_name]]
                    } else {
                        "N/A"
                    }
                    ruv_section <- c(
                        ruv_section,
                        sprintf("    - %s: k=%s, controls=%s", assay_name,
                            if (is.numeric(k_val) && length(k_val) == 1L && !is.na(k_val)) k_val else "not recorded", ctrl_count)
                    )
                }
                cat("WORKFLOW ARGS: Added per-assay RUV-III section\n")
            } else {
                # Single RUV value
                ruv_section <- c(
                    ruv_section,
                    paste("* Grouping Variable:", metab_params$ruv_params$grouping_variable %||% "N/A"),
                    paste("* k value:", metab_params$ruv_params$number_k %||% "N/A"),
                    paste("* Control features:", metab_params$ruv_params$ctrl_count %||% "N/A")
                )
                cat("WORKFLOW ARGS: Added single RUV-III section\n")
            }

            ruv_section <- c(ruv_section, "")
            output_lines <- c(output_lines, ruv_section)
        } else if (!is.null(metab_params) && !identical(loaded$ruv_mode_recorded, "not recorded") &&
            (is.null(metab_params$ruv_params) || !isTRUE(metab_params$ruv_params$applied))) {
            # Metabolomics without RUV applied
            ruv_section <- c(
                "RUV-III Batch Correction:",
                "-------------------------",
                if (isTRUE(is.na(metab_params$ruv_params$applied))) "* Status: not recorded" else "* Status: Not Applied",
                ""
            )
            output_lines <- c(output_lines, ruv_section)
            cat("WORKFLOW ARGS: RUV not applied for metabolomics\n")
        }
    }

    # -- Lipidomics-Specific Sections --
    lipid_params <- NULL
    if (!is.null(final_s4_object) && inherits(final_s4_object, "LipidomicsAssayData")) {
        cat("WORKFLOW ARGS: Detected LipidomicsAssayData - extracting lipidomics parameters\n")
        lipid_params <- extractLipidS4Params(final_s4_object)

        # Add Assay Information section
        if (!is.null(lipid_params$assay_info)) {
            assay_info <- lipid_params$assay_info
            assay_lines <- c(
                "Assay Information:",
                "-------------------",
                paste("* Number of Assays:", assay_info$num_assays %||% "N/A"),
                paste("* Assay Names:", assay_info$assay_names %||% "N/A"),
                paste("* Total Lipids:", assay_info$total_lipids %||% "N/A")
            )

            # Add per-assay lipid counts
            if (!is.null(assay_info$lipids_per_assay) && length(assay_info$lipids_per_assay) > 0) {
                assay_lines <- c(assay_lines, "* Lipids per Assay:")
                for (assay_name in names(assay_info$lipids_per_assay)) {
                    count <- assay_info$lipids_per_assay[[assay_name]]
                    assay_lines <- c(assay_lines, sprintf("    - %s: %s", assay_name, count))
                }
            }

            assay_lines <- c(assay_lines, "")
            output_lines <- c(output_lines, assay_lines)
            cat("WORKFLOW ARGS: Added Lipidomics Assay Information section\n")
        }

        # Add ITSD Normalization section
        if (!is.null(lipid_params$itsd_normalization)) {
            itsd <- lipid_params$itsd_normalization
            itsd_lines <- c(
                "ITSD Normalization:",
                "-------------------",
                studyParameterAppliedLine(itsd$applied),
                # G1-16: the count per assay, also where it is 0 and nothing was applied. It stands before the features
                # list, which the report parsers read as a section of its own.
                if (!is.null(itsd$used_per_assay)) paste("* Standards Used Per Assay:", itsd$used_per_assay)
            )

            if (isTRUE(itsd$applied)) {
                itsd_lines <- c(
                    itsd_lines,
                    paste("* Method Type:", itsd$method_type %||% "N/A"),
                    paste("* Aggregation:", itsd$aggregation %||% "N/A"),
                    paste("* Pattern Columns:", itsd$pattern_columns %||% "N/A"),
                    paste("* ITSD Removed After Normalization:", if (isTRUE(itsd$removed_after_norm)) "Yes" else if (isFALSE(itsd$removed_after_norm)) "No" else "Not recorded")
                )
                if (!is.null(itsd$timestamp) && !is.na(itsd$timestamp)) {
                    itsd_lines <- c(itsd_lines, paste("* Timestamp:", itsd$timestamp))
                }
                # KIT-260 (VAL-241, OD-3 (a)): the analysis record's note, where the stored pattern matched names through the
                # alternatives the corrected MS-DIAL default removed (no line otherwise: the block is as before).
                itsd_note <- omicsItsdRecordNote(analysis_record)
                if (!is.null(itsd_note)) itsd_lines <- c(itsd_lines, paste("* Note:", itsd_note))

                # Add per-assay ITSD feature names
                if (!is.null(itsd$features_per_assay) && is.list(itsd$features_per_assay) && length(itsd$features_per_assay) > 0) {
                    itsd_lines <- c(itsd_lines, "* ITSD Features Per Assay:")
                    for (assay_name in names(itsd$features_per_assay)) {
                        features <- itsd$features_per_assay[[assay_name]]
                        count <- length(features)
                        # Show first few feature names, truncate if many
                        preview <- if (count <= 5) {
                            paste(features, collapse = ", ")
                        } else {
                            paste(c(head(features, 5), sprintf("... +%d more", count - 5)), collapse = ", ")
                        }
                        itsd_lines <- c(itsd_lines, sprintf("    - %s (%d features): %s", assay_name, count, preview))
                    }
                    cat(sprintf("WORKFLOW ARGS: Added ITSD features for %d assays\n", length(itsd$features_per_assay)))
                }
            }

            itsd_lines <- c(itsd_lines, "")
            output_lines <- c(output_lines, itsd_lines)
            cat("WORKFLOW ARGS: Added ITSD Normalization section\n")
        }

        # Add Log Transformation section
        if (!is.null(lipid_params$log_transformation)) {
            log_trans <- lipid_params$log_transformation
            log_lines <- c(
                "Log Transformation:",
                "------------------",
                studyParameterAppliedLine(log_trans$applied)
            )

            if (isTRUE(log_trans$applied)) {
                # KIT-172: plain log2 (offset 0) is stated as such; a recorded offset above 0 as before.
                log_lines <- c(
                    log_lines,
                    if (isTRUE(log_trans$offset == 0)) "* Transform: log2" else paste("* Offset:", log_trans$offset %||% "N/A")
                )
            }

            log_lines <- c(log_lines, "")
            output_lines <- c(output_lines, log_lines)
            cat("WORKFLOW ARGS: Added Log Transformation section\n")
        }

        # Add Between-Sample Normalization section
        # An analysis loaded from an `.rds`: the object may not name the method; the file's own setting is then the record.
        if (!is.null(loaded) && (is.null(lipid_params$normalisation_method) || is.na(lipid_params$normalisation_method))) {
            lipid_params$normalisation_method <- loaded$norm_method %||% "not recorded"
        }
        if (!is.null(lipid_params$normalisation_method) && !is.na(lipid_params$normalisation_method)) {
            norm_lines <- c(
                "Between-Sample Normalization:",
                "-----------------------------",
                paste("* Method:", lipid_params$normalisation_method),
                ""
            )
            output_lines <- c(output_lines, norm_lines)
            cat("WORKFLOW ARGS: Added Normalization Method section\n")
        }

        # KIT-255 (VAL-283): the samples the correlation filter set missing in one assay (nothing is written without any).
        output_lines <- c(output_lines, omicsCorrelationExclusionStudyLines(lipid_params$correlation_exclusions))

        # Add Metadata section
        if (!is.null(lipid_params$metadata) && length(lipid_params$metadata) > 0) {
            meta <- lipid_params$metadata
            meta_lines <- c(
                "Lipidomics Metadata:",
                "----------------------",
                paste("* Lipid ID Column:", meta$lipid_id_column %||% "N/A"),
                paste("* Annotation ID Column:", meta$annotation_id_column %||% "N/A"),
                paste("* Database Identifier Type:", meta$database_identifier_type %||% "N/A"),
                paste("* Sample ID Column:", meta$sample_id %||% "N/A"),
                paste("* Group ID Column:", meta$group_id %||% "N/A")
            )

            if (!is.null(meta$n_samples)) {
                meta_lines <- c(
                    meta_lines,
                    paste("* Number of Samples:", meta$n_samples),
                    paste("* Number of Groups:", meta$n_groups %||% "N/A"),
                    paste("* Group Names:", meta$group_names %||% "N/A")
                )
            }

            if (!is.null(meta$internal_standard_regex) && !is.na(meta$internal_standard_regex)) {
                meta_lines <- c(
                    meta_lines,
                    paste("* Internal Standard Regex:", meta$internal_standard_regex)
                )
            }

            meta_lines <- c(meta_lines, "")
            output_lines <- c(output_lines, meta_lines)
            cat("WORKFLOW ARGS: Added Lipidomics Metadata section\n")
        }

        # Add RUV-III Batch Correction section from S4 params (lipidomics-specific)
        if (!is.null(lipid_params$ruv_params) && isTRUE(lipid_params$ruv_params$applied)) {
            ruv_section <- c(
                "RUV-III Batch Correction:",
                "-------------------------",
                "* Status: Applied"
            )

            if (isTRUE(lipid_params$ruv_params$per_assay)) {
                # Per-assay RUV parameters
                ruv_section <- c(
                    ruv_section,
                    paste("* Grouping Variable:", lipid_params$ruv_params$grouping_variable %||% "N/A"),
                    "* Per-Assay Parameters:"
                )
                for (assay_name in names(lipid_params$ruv_params$k_per_assay)) {
                    k_val <- lipid_params$ruv_params$k_per_assay[[assay_name]]
                    ctrl_count <- if (!is.null(lipid_params$ruv_params$ctrl_per_assay[[assay_name]])) {
                        lipid_params$ruv_params$ctrl_per_assay[[assay_name]]
                    } else {
                        "N/A"
                    }
                    ruv_section <- c(
                        ruv_section,
                        sprintf("    - %s: k=%s, controls=%s", assay_name,
                            if (is.numeric(k_val) && length(k_val) == 1L && !is.na(k_val)) k_val else "not recorded", ctrl_count)
                    )
                }
                cat("WORKFLOW ARGS: Added per-assay RUV-III section\n")
            } else {
                # Single RUV value
                ruv_section <- c(
                    ruv_section,
                    paste("* Grouping Variable:", lipid_params$ruv_params$grouping_variable %||% "N/A"),
                    paste("* k value:", lipid_params$ruv_params$number_k %||% "N/A"),
                    paste("* Control features:", lipid_params$ruv_params$ctrl_count %||% "N/A")
                )
                cat("WORKFLOW ARGS: Added single RUV-III section\n")
            }

            ruv_section <- c(ruv_section, "")
            output_lines <- c(output_lines, ruv_section)
        } else if (!is.null(lipid_params) && !identical(loaded$ruv_mode_recorded, "not recorded") &&
            (is.null(lipid_params$ruv_params) || !isTRUE(lipid_params$ruv_params$applied))) {
            # Lipidomics without RUV applied
            ruv_section <- c(
                "RUV-III Batch Correction:",
                "-------------------------",
                if (isTRUE(is.na(lipid_params$ruv_params$applied))) "* Status: not recorded" else "* Status: Not Applied",
                ""
            )
            output_lines <- c(output_lines, ruv_section)
            cat("WORKFLOW ARGS: RUV not applied for lipidomics\n")
        }
    }

    if (!is.null(ruv_optimization_result) && is.list(ruv_optimization_result)) {
        output_lines <- c(
            output_lines,
            buildWorkflowRuvOptimizationLines(ruv_optimization_result, s4_params)
        )
    } else {
        cat("WORKFLOW ARGS: No RUV optimization results available\n")
    }
    # KIT-129 sixth pass item 4: a new RUV design's fields in words, once, beside the RUV sections (no line for today's
    # design: the file is then as before).
    output_lines <- c(output_lines, workflowRuvDesignStudyLines(analysis_record))
    # KIT-341: the samples the analyst removed in the sample quality check (no line when none).
    output_lines <- c(output_lines, workflowSampleRemovalStudyLines(analysis_record))

    output_lines <- c(output_lines, studyParameterQuantityLines(workflow_type, analysis_record))

    # Add FASTA Processing Information
    if (!is.null(workflow_data) && !is.null(workflow_data$fasta_metadata)) {
        cat("WORKFLOW ARGS: Adding FASTA processing information\n")
        fasta_lines <- c(
            "FASTA File Processing:",
            "---------------------",
            paste("* Format:", workflow_data$fasta_metadata$fasta_format),
            paste("* Sequences:", workflow_data$fasta_metadata$num_sequences),
            paste("* Protein Evidence Available:", workflow_data$fasta_metadata$has_protein_evidence),
            paste("* Gene Names Available:", workflow_data$fasta_metadata$has_gene_names),
            paste("* Isoform Information Available:", workflow_data$fasta_metadata$has_isoform_info),
            paste("* Status Information Available:", workflow_data$fasta_metadata$has_status_info),
            ""
        )
        output_lines <- c(output_lines, fasta_lines)
    } else {
        cat("WORKFLOW ARGS: No FASTA metadata available\n")
    }

    # [OK] NEW: Add Mixed Species FASTA Analysis section
    if (!is.null(workflow_data) && !is.null(workflow_data$mixed_species_analysis)) {
        cat("WORKFLOW ARGS: Adding mixed species analysis information\n")
        mixed_species_info <- workflow_data$mixed_species_analysis

        mixed_species_lines <- c(
            "Mixed Species FASTA Analysis:",
            "-----------------------------",
            paste("* Multi-Species FASTA Used:", ifelse(isTRUE(mixed_species_info$enabled), "Yes", "No"))
        )

        if (isTRUE(mixed_species_info$enabled)) {
            mixed_species_lines <- c(
                mixed_species_lines,
                paste("* Selected Primary Organism:", mixed_species_info$selected_organism %||% "N/A"),
                paste("* Selected Taxon ID:", mixed_species_info$selected_taxon_id %||% "N/A"),
                paste("* Filtered at Import:", ifelse(isTRUE(mixed_species_info$filter_applied_at_import), "Yes", "No"))
            )

            # Add organism distribution summary if available
            if (!is.null(mixed_species_info$organism_distribution) &&
                is.data.frame(mixed_species_info$organism_distribution) &&
                nrow(mixed_species_info$organism_distribution) > 0) {
                mixed_species_lines <- c(
                    mixed_species_lines,
                    "",
                    "  Organism Distribution in FASTA:"
                )

                # Add top organisms (limit to top 5)
                top_orgs <- utils::head(mixed_species_info$organism_distribution, 5)
                for (i in seq_len(nrow(top_orgs))) {
                    org_line <- sprintf(
                        "    - %s (Taxon %s): %d proteins (%.1f%%)",
                        top_orgs$organism_name[i] %||% "Unknown",
                        top_orgs$taxon_id[i] %||% "N/A",
                        top_orgs$protein_count[i] %||% 0,
                        top_orgs$percentage[i] %||% 0
                    )
                    mixed_species_lines <- c(mixed_species_lines, org_line)
                }
            }
        }

        mixed_species_lines <- c(mixed_species_lines, "")
        output_lines <- c(output_lines, mixed_species_lines)
    }

    # [OK] NEW: Add Enrichment Organism Filtering section
    # The filter's counts are of one enrichment run: a new table (Reset, Undo, another run) leaves them behind.
    if (enrichment_current && !is.null(workflow_data) && !is.null(workflow_data$enrichment_organism_filter) &&
        (!usesDIAReferenceStates(manager) || studyParameterEnrichmentIsCurrent(manager))) {
        cat("WORKFLOW ARGS: Adding enrichment organism filtering information\n")
        filter_info <- workflow_data$enrichment_organism_filter

        filter_lines <- c(
            "Enrichment Analysis - Organism Filtering:",
            "-----------------------------------------",
            paste("* Organism Filter Enabled:", ifelse(isTRUE(filter_info$enabled), "Yes", "No"))
        )

        if (isTRUE(filter_info$filter_applied)) {
            filter_lines <- c(
                filter_lines,
                paste("* Filter Applied:", "Yes"),
                paste("* Target Taxon ID:", filter_info$target_taxon_id %||% "N/A"),
                paste("* Proteins Before Filtering:", filter_info$proteins_before %||% "N/A"),
                paste("* Proteins After Filtering:", filter_info$proteins_after %||% "N/A"),
                paste("* Proteins Removed:", filter_info$proteins_removed %||% "N/A")
            )

            if (!is.null(filter_info$proteins_before) && filter_info$proteins_before > 0) {
                retention_pct <- round((filter_info$proteins_after / filter_info$proteins_before) * 100, 1)
                filter_lines <- c(
                    filter_lines,
                    paste("* Retention Rate:", paste0(retention_pct, "%"))
                )
            }
        }

        filter_lines <- c(filter_lines, "")
        output_lines <- c(output_lines, filter_lines)
    }

    # Add Accession Cleanup Results
    accession <- workflow_data$accession_cleanup_results %||% studyParameterRecordCleanup(analysis_record)
    if (!is.null(accession)) {
        cat("WORKFLOW ARGS: Adding accession cleanup results\n")
        cleanup_lines <- c(
            "Protein Accession Cleanup:",
            "-------------------------",
            paste("* Cleanup Applied:", accession$cleanup_applied),
            paste("* Aggregation Method:", accession$aggregation_method),
            paste("* Delimiter Used:", accession$delimiter_used),
            # KIT-324: the peptide-level cleanup's results carry no counts; its record step does.
            paste("* Proteins Before Cleanup:", studyParameterCleanupCount(accession, "before", analysis_record)),
            paste("* Proteins After Cleanup:", studyParameterCleanupCount(accession, "after", analysis_record)),
            paste("* Full UniProt Metadata:", accession$had_full_metadata %||% "N/A"),
            ""
        )
        output_lines <- c(output_lines, cleanup_lines)
    } else {
        cat("WORKFLOW ARGS: No accession cleanup results available\n")
    }

    # Add Protein Filtering Summary
    output_lines <- c(output_lines, studyParameterProteinCountLines(studyParameterAnalysedProteins(manager, analysis_record), analysis_record))

    if (length(by_step$lines)) output_lines <- c(output_lines, by_step$lines, "")

    # Add configuration parameters (now includes S4 parameters)
    config_lines <- c(
        "Workflow Parameters:",
        "-------------------",
        ""
    )

    # Clean the merged config (remove problematic objects)
    clean_config <- merged_config
    # Remove the internal source dir if it exists
    if (!is.null(clean_config$internal_workflow_source_dir)) {
        clean_config$internal_workflow_source_dir <- NULL
    }

    # Add special section for S4-derived parameters
    if (length(s4_params) > 0) {
        cat("WORKFLOW ARGS: About to format S4 parameters using functional approach\n")

        config_lines <- c(
            config_lines,
            "  Parameters from Final S4 Object:",
            "  --------------------------------"
        )

        formatParameterValue <- if (!is.null(analysis_record)) function(value)
            workflowRecordValueText(encodeWorkflowRecordValue(value), 15) else formatWorkflowParameterValue
        s4_sections <- if (requireNamespace("purrr", quietly = TRUE)) {
            purrr::imap(s4_params, function(func_params, func_name) {
                tryCatch(
                    {
                        if (!is.list(func_params) || length(func_params) == 0) {
                            return("")
                        }

                        cat(sprintf("WORKFLOW ARGS: Processing S4 function group '%s'\n", func_name))
                        header <- sprintf("[%s]", func_name)

                        # Use map instead of imap_chr for safer handling
                        param_lines <- purrr::imap(func_params, function(param_value, param_name) {
                            tryCatch(
                                {
                                    param_str <- formatParameterValue(param_value)
                                    sprintf("  %s = %s", param_name, param_str)
                                },
                                error = function(e) {
                                    cat(sprintf("WORKFLOW ARGS: Error formatting parameter '%s' in '%s': %s\n", param_name, func_name, e$message))
                                    sprintf("  %s = [ERROR: %s]", param_name, e$message)
                                }
                            )
                        })

                        # Convert list to character vector safely
                        param_lines_char <- unlist(param_lines)
                        paste(c(header, param_lines_char, ""), collapse = "\n")
                    },
                    error = function(e) {
                        cat(sprintf("WORKFLOW ARGS: Error processing S4 function group '%s': %s\n", func_name, e$message))
                        sprintf("[%s]\n  [ERROR: %s]\n", func_name, e$message)
                    }
                )
            })
        } else {
            # Fallback using base R if purrr not available
            lapply(names(s4_params), function(func_name) {
                func_params <- s4_params[[func_name]]
                if (!is.list(func_params) || length(func_params) == 0) {
                    return("")
                }

                header <- sprintf("[%s]", func_name)

                param_lines <- lapply(names(func_params), function(param_name) {
                    param_value <- func_params[[param_name]]
                    param_str <- formatParameterValue(param_value)
                    sprintf("  %s = %s", param_name, param_str)
                })

                paste(c(header, unlist(param_lines), ""), collapse = "\n")
            })
        }

        # Add all S4 sections at once - safely handle list from purrr::imap()
        s4_sections_char <- tryCatch(
            {
                if (is.list(s4_sections)) {
                    # Convert list to character vector
                    unlist(s4_sections)
                } else {
                    s4_sections
                }
            },
            error = function(e) {
                cat(sprintf("WORKFLOW ARGS: Error converting S4 sections: %s\n", e$message))
                "[ERROR: Could not process S4 sections]"
            }
        )

        config_lines <- c(config_lines, unlist(strsplit(paste(s4_sections_char, collapse = ""), "\n")))

        cat("WORKFLOW ARGS: S4 parameters formatted successfully\n")
    }

    # Add UI parameters from workflow_data if available (DE and Enrichment UI inputs)
    if (!is.null(workflow_data)) {
        cat("WORKFLOW ARGS: Checking for UI parameters in workflow_data\n")
        ui_sections <- c()

        # Check for DE UI parameters
        if (!is.null(workflow_data$da_ui_params)) {
            cat("WORKFLOW ARGS: Found DE UI parameters in workflow_data\n")
            da_ui_lines <- c(
                "[Differential Expression UI Parameters]",
                sprintf("  q_value_threshold = %s", ifelse(!is.null(workflow_data$da_ui_params$q_value_threshold), workflow_data$da_ui_params$q_value_threshold, "N/A")),
                sprintf("  log_fold_change_cutoff = %s", ifelse(!is.null(workflow_data$da_ui_params$log_fold_change_cutoff), workflow_data$da_ui_params$log_fold_change_cutoff, "N/A")),
                sprintf("  treat_enabled = %s", ifelse(!is.null(workflow_data$da_ui_params$treat_enabled), workflow_data$da_ui_params$treat_enabled, "N/A")),
                ""
            )
            ui_sections <- c(ui_sections, da_ui_lines)
        }

        # Check for Enrichment UI parameters
        if (enrichment_current && !is.null(workflow_data$enrichment_ui_params)) {
            cat("WORKFLOW ARGS: Found Enrichment UI parameters in workflow_data\n")
            enrichment_ui_lines <- c(
                "[Enrichment Analysis UI Parameters]",
                sprintf("  up_log2fc_cutoff = %s", ifelse(!is.null(workflow_data$enrichment_ui_params$up_log2fc_cutoff), workflow_data$enrichment_ui_params$up_log2fc_cutoff, "N/A")),
                sprintf("  down_log2fc_cutoff = %s", ifelse(!is.null(workflow_data$enrichment_ui_params$down_log2fc_cutoff), workflow_data$enrichment_ui_params$down_log2fc_cutoff, "N/A")),
                sprintf("  q_value_cutoff = %s", ifelse(!is.null(workflow_data$enrichment_ui_params$q_value_cutoff), workflow_data$enrichment_ui_params$q_value_cutoff, "N/A")),
                sprintf("  organism_selected = %s", ifelse(!is.null(workflow_data$enrichment_ui_params$organism_selected), workflow_data$enrichment_ui_params$organism_selected, "N/A")),
                sprintf("  database_source = %s", ifelse(!is.null(workflow_data$enrichment_ui_params$database_source), workflow_data$enrichment_ui_params$database_source, "N/A")),
                ""
            )
            ui_sections <- c(ui_sections, enrichment_ui_lines)
        }

        # Add UI sections to config_lines if any were found
        if (length(ui_sections) > 0) {
            config_lines <- c(
                config_lines,
                "  User Interface Parameters:",
                "  -------------------------",
                ui_sections
            )
            cat("WORKFLOW ARGS: Added UI parameters to output\n")
        } else {
            cat("WORKFLOW ARGS: No UI parameters found in workflow_data\n")
        }
    }

    # Format the remaining config list
    cat("WORKFLOW ARGS: About to format remaining config list\n")
    if (length(clean_config) > 0) {
        config_lines <- c(
            config_lines,
            "Additional Configuration Parameters:",
            "-----------------------------------"
        )

        cat("WORKFLOW ARGS: Calling formatConfigList...\n")
        tryCatch(
            {
                # Check if formatConfigList exists before calling
                if (!is.null(analysis_record)) {
                    # KIT-033: the same layout as formatConfigList, every value in full (the record's formatter).
                    title <- function(name) tools::toTitleCase(gsub("[._]", " ", name))
                    full <- function(items, indent) unlist(lapply(setdiff(names(items), c("internal_workflow_source_dir",
                        "core_utilisation", "seqinr_obj")), function(name) {
                        value <- items[[name]]
                        pad <- strrep(" ", indent)
                        if (is.list(value) && !is.data.frame(value) && length(value) && !is.null(names(value)))
                            c(paste0(pad, title(name), ":"), full(value, indent + 2L)) else
                            paste0(pad, title(name), ": ", workflowRecordValueText(encodeWorkflowRecordValue(value), 15))
                    }))
                    config_lines <- c(config_lines, full(clean_config, 0L))
                } else if (exists("formatConfigList", mode = "function")) {
                    config_params <- formatConfigList(clean_config)
                    config_lines <- c(config_lines, config_params)
                    cat("WORKFLOW ARGS: formatConfigList completed successfully\n")
                } else {
                    cat("WORKFLOW ARGS: formatConfigList function not found, using basic formatting\n")
                    # Basic fallback formatting without for loops
                    basic_config <- unlist(clean_config, recursive = TRUE)
                    config_lines <- c(config_lines, names(basic_config), " = ", as.character(basic_config))
                }
            },
            error = function(e) {
                cat(sprintf("WORKFLOW ARGS: formatConfigList failed: %s\n", e$message))
                # KIT-269: `<<-` so the line reaches the writer's own config_lines (a plain `<-` was discarded).
                # DRAFT wording (owner's pass). For an rlang condition the message already holds its parents' causes.
                reason <- trimws(gsub("[[:space:]]+", " ", cli::ansi_strip(conditionMessage(e))))
                config_lines <<- c(config_lines, paste("The configuration settings could not be listed here:", reason))
            }
        )
    } else {
        config_lines <- c(config_lines, "No additional configuration parameters available")
    }

    cat("WORKFLOW ARGS: Adding config lines to output\n")
    output_lines <- c(output_lines, studyParameterMarkUnknown(config_lines, by_step$unknown))
    if (!identical(omic_type, "proteomics")) output_lines <- studyParameterOmicsStatus(output_lines, facts)

    # KIT-033: every step of the analysis record with its declared parameters, values as the record carries them.
    if (!is.null(analysis_record)) {
        record_lines <- c("", "Analysis Record:", "----------------", "")
        if (!is.null(analysis_record$quality_control_note))
            record_lines <- c(record_lines, analysis_record$quality_control_note, "")
        # A loaded session that holds no history: its earlier steps are missing below, and that is said.
        if (is.null(analysis_record$quality_control_note) && !reportRecordFacts(analysis_record)$complete &&
                any(vapply(analysis_record$steps, function(step) identical(step$operation, "legacy"), logical(1))))
            record_lines <- c(record_lines, paste("The steps before the loaded state are not listed, because the loaded",
                "session does not hold them."), "")
        for (step in analysis_record$steps) {
            if (identical(step$operation, "legacy") || !length(step$parameters) && !length(step$preceded_by)) next
            record_lines <- c(record_lines, sprintf("[%s. %s: %s]", step$order, step$state, step$operation))
            for (previous in step$preceded_by %||% list()) for (parameter in previous$parameters)
                record_lines <- c(record_lines, sprintf("  %s.%s [%s] = %s", previous$operation, parameter$name,
                    parameter$provenance, studyParameterRecordValueText(parameter, step$order)))
            for (parameter in step$parameters) record_lines <- c(record_lines, sprintf("  %s [%s] = %s", parameter$name,
                parameter$provenance, studyParameterRecordValueText(parameter, step$order)))
            if (!is.null(step$outcomes$replicate_min_groups)) record_lines <- c(record_lines, sprintf(
                "  replicate_min_groups [used] = %s", unlist(step$outcomes$replicate_min_groups)))
            record_lines <- c(record_lines, "")
        }
        for (name in names(analysis_record$analyses)) {
            analysis <- analysis_record$analyses[[name]]
            # KIT-213: the step that produced the analysis's inputs is the record step of its source state.
            source_order <- Find(function(step) identical(step$state, analysis$source_state), analysis_record$steps,
                right = TRUE)$order
            record_lines <- c(record_lines, sprintf("[%s: %s]", name, analysis$operation))
            for (parameter in analysis$parameters) record_lines <- c(record_lines, sprintf("  %s [%s] = %s", parameter$name,
                parameter$provenance, studyParameterRecordValueText(parameter, source_order %||% NA_integer_)))
            left_out <- daReplicateLeftOutText(analysis$model$replicate_averaging) # VAL-1262
            if (nzchar(left_out)) record_lines <- c(record_lines, paste0("  ", left_out))
            record_lines <- c(record_lines, "")
        }
        output_lines <- c(output_lines, record_lines)
    }

    # VAL-1253: the pooled and QC samples the design marks and the blank and empty samples it removed.
    roleNote <- if (!is.null(workflow_data)) {
        omicsSavedSampleRoleNote(shiny::isolate(workflow_data$design_matrix), shiny::isolate(workflow_data$config_list), omic_type)
    }
    if (!is.null(roleNote)) output_lines <- c(output_lines, "", "Sample types:", "-------------", roleNote)

    # Add contrasts information
    cat("WORKFLOW ARGS: Processing contrasts information\n")
    if (!is.null(contrasts_tbl) && (is.data.frame(contrasts_tbl) || tibble::is_tibble(contrasts_tbl)) && nrow(contrasts_tbl) > 0) {
        cat("WORKFLOW ARGS: Adding contrasts to output\n")
        contrasts_lines <- c(
            "",
            "Contrasts:",
            "----------"
        )

        contrasts_info <- tryCatch(
            formatStudyParameterContrasts(contrasts_tbl),
            error = function(e) {
                paste("  [Error extracting contrasts:", e$message, "]")
            }
        )
        contrasts_lines <- c(contrasts_lines, contrasts_info)

        output_lines <- c(output_lines, contrasts_lines)
        cat("WORKFLOW ARGS: Contrasts added successfully\n")
    } else {
        cat("WORKFLOW ARGS: No contrasts to add\n")
    }

    # Write to file
    cat("WORKFLOW ARGS: About to write file\n")
    output_file <- file.path(source_dir_path, "study_parameters.txt")
    cat(sprintf("WORKFLOW ARGS: Target file path: %s\n", output_file))

    tryCatch(
        {
            cat("WORKFLOW ARGS: Calling writeLines...\n")
            writeLines(output_lines, output_file)
            cat(sprintf("WORKFLOW ARGS: Study parameters saved to: %s\n", output_file))
            return(output_file)
        },
        error = function(e) {
            cat(sprintf("WORKFLOW ARGS: Error writing file: %s\n", e$message))
            stop("Failed to write study parameters file: ", e$message)
        }
    )
}

#' The formula of the analysis record's differential analysis, or NULL.
#' @noRd
studyParameterFittedFormula <- function(analysis_record) {
    parameters <- analysis_record$analyses$differential_abundance$parameters
    parameter <- Find(function(entry) identical(entry$name, "formula"), parameters)
    formula <- decodeWorkflowRecordValue(parameter$value)
    if (omicsDesignScalarString(formula)) formula
}

#' The parameter sections with `formula` in every differential-analysis `formula_string`; unchanged when NULL.
#' @noRd
setStudyParameterFormula <- function(sections, formula) {
    if (is.null(formula)) return(sections)
    for (name in intersect(names(sections), c("deAnalysisParameters", "daAnalysisUI", "differentialAbundanceAnalysis",
        "differentialAbundanceAnalysisHelper"))) {
        if (!is.null(sections[[name]]$formula_string)) sections[[name]]$formula_string <- formula
    }
    sections
}

#' The value text of one analysis-record parameter in study_parameters.txt (KIT-213, VAL-169 (1)). A parameter that
#' holds an earlier result's identifier in the session's store (`pairs`, `logcpm`, `grid` and `results`, of provenance
#' `input`) is printed as a label naming the step that produced it: the identifier differs between sessions and
#' projects and is not a checksum of the result. The label is made from the record alone; every other value, and a
#' NULL, empty or `NA` value of the four, is printed by the record's formatter as before.
#' @param parameter One parameter of the record (`name`, `provenance`, `value` as encoded).
#' @param step_order The record `order` of the step whose block prints the line (for an analysis, the step of its
#'   source state), or `NA`.
#' @return The text after `= ` on the line.
#' @noRd
studyParameterRecordValueText <- function(parameter, step_order) {
    text <- workflowRecordValueText(parameter$value, 15)
    labels <- c(pairs = "the sample-pair correlations computed %s", logcpm = "the TMM log counts per million computed %s",
        grid = "the RUV choice made %s")
    if (!identical(parameter$provenance, "input") || !isTRUE(parameter$name %in% c(names(labels), "results"))) return(text)
    value <- decodeWorkflowRecordValue(parameter$value)
    if (!is.atomic(value) || !length(value) || all(is.na(value))) return(text)
    if (identical(parameter$name, "results")) {
        contrast <- names(value)
        label <- if (is.null(contrast)) rep("the differential abundance results in this analysis", length(value)) else
            sprintf("the differential abundance results of contrast %s in this analysis", contrast)
        label[is.na(value)] <- "NA"
        return(paste(if (is.null(contrast)) label else paste0(contrast, "=", label), collapse = ", "))
    }
    where <- if (length(step_order) == 1L && !is.na(step_order)) sprintf("in step %s of this analysis", step_order) else
        "in this analysis"
    sprintf(labels[[parameter$name]], where)
}
