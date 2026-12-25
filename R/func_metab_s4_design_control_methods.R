#' @title Clean Design Matrix for MetaboliteAssayData
#' @name cleanDesignMatrix,MetaboliteAssayData-method
#' @importFrom dplyr inner_join select rename filter all_of any_of
#' @importFrom rlang sym !!
#' @importFrom methods slot
#' @importFrom tibble tibble
#' @export
#' @param theObject Runtime inputs used by this function; see the usage section for accepted values.
setMethod(
    f = "cleanDesignMatrix",
    signature = "MetaboliteAssayData",
    definition = function(theObject) {
        assay_list <- methods::slot(theObject, "metabolite_data")
        design_matrix <- methods::slot(theObject, "design_matrix")
        sample_id_col_name <- methods::slot(theObject, "sample_id")
        metabolite_id_col_name <- methods::slot(theObject, "metabolite_id_column") # Needed to exclude from sample cols

        if (length(assay_list) == 0) {
            warning("cleanDesignMatrix: No assays found in `metabolite_data`. Returning object unchanged.")
            return(theObject)
        }

        # Assume sample columns are consistent across assays (enforced by validity)
        # Get sample columns from the first assay
        first_assay <- assay_list[[1]]

        # --- Identify Sample Columns in the Assay --- #
        design_samples <- tryCatch(as.character(design_matrix[[sample_id_col_name]]), error = function(e) {
            character(0)
        })
        if (length(design_samples) == 0) {
            warning(sprintf("cleanDesignMatrix: Could not extract valid sample IDs from design matrix column '%s'. Returning object unchanged.", sample_id_col_name), immediate. = TRUE)
            return(theObject)
        }
        all_assay_cols <- colnames(first_assay)
        sample_cols_in_assay <- intersect(all_assay_cols, design_samples)
        if (length(sample_cols_in_assay) == 0) {
            warning("cleanDesignMatrix: No sample columns identified in the first assay matching design matrix sample IDs. Returning object unchanged.")
            return(theObject)
        }
        # Ensure columns are treated as character for join consistency
        sample_cols_vector <- as.character(sample_cols_in_assay)

        # --- Filter and Reorder Design Matrix --- #
        # Ensure the sample ID column in the original design matrix is character for join
        design_matrix_char_id <- design_matrix |>
            dplyr::mutate(!!rlang::sym(sample_id_col_name) := as.character(!!rlang::sym(sample_id_col_name)))

        cleaned_design_matrix <- tryCatch(
            {
                # Create a tibble with just the sample IDs in the order they appear in the data
                sample_order_tibble <- tibble::tibble(temp_sample_id = sample_cols_vector)

                # Join with the design matrix to filter and reorder
                sample_order_tibble |>
                    dplyr::inner_join(design_matrix_char_id,
                        by = c("temp_sample_id" = sample_id_col_name)
                    )
            },
            error = function(e) {
                warning(sprintf("cleanDesignMatrix: Error during inner_join: %s. Returning object unchanged.", e$message))
                return(NULL) # Signal error
            }
        )

        if (is.null(cleaned_design_matrix)) {
            return(theObject) # Return original if join failed
        }

        # Rename the temporary column back to the original sample ID column name
        cleaned_design_matrix <- cleaned_design_matrix |>
            dplyr::rename(!!rlang::sym(sample_id_col_name) := "temp_sample_id")

        # Final check to ensure only expected samples remain (redundant but safe)
        final_cleaned_design <- cleaned_design_matrix |>
            dplyr::filter(!!rlang::sym(sample_id_col_name) %in% sample_cols_vector)

        theObject@design_matrix <- as.data.frame(final_cleaned_design) # Ensure it's stored as data.frame

        return(theObject)
    }
)

#' Get Negative Control Features using ANOVA (Metabolites)
#'
#' Identifies potential negative control features (metabolites) for RUV correction
#' based on ANOVA across a specified grouping variable. Features are ranked by a
#' one-way ANOVA across the grouping variable: features with a Benjamini-Hochberg
#' q-value above the cutoff, observed in at least two groups, ranked by p-value,
#' highest first, ties broken by feature identifier, so the table's row order
#' does not decide (features observed in one group score p = 1 in the family and
#' are not chosen).
#'
#' This method iterates through each assay in the `MetaboliteAssayData` object. Samples of
#' groups whose name contains "pool" are left out of the ANOVA. A grouping column
#' absent from the design, or fewer than two groups left after leaving out the
#' pools, is refused with an error of class `multischolar_ruv_grouping_unusable`.
#' Records made before this rule (which took the first rows of the table) replay
#' with the selection they recorded; that earlier rule is set only in process,
#' by the replay of such a record, and no argument selects it.
#'
#' @param theObject A `MetaboliteAssayData` object.
#' @param ruv_grouping_variable Character string. The column name in the
#'   `design_matrix` to use for grouping in the ANOVA (e.g., biological replicate
#'   group, batch). Defaults are looked up via `checkParamsObjectFunctionSimplify`
#'   using the key `"ruv_grouping_variable"`.
#' @param percentage_as_neg_ctrl Numeric (0-100). The percentage of total features
#'   to select as negative controls based on ANOVA p-value ranking. Overridden by
#'   `num_neg_ctrl` if provided. Defaults are looked up via
#'   `checkParamsObjectFunctionSimplify` using the key `"metabolites_percentage_as_neg_ctrl"`.
#' @param num_neg_ctrl Integer. The absolute number of features to select as
#'   negative controls. Overrides `percentage_as_neg_ctrl`. Defaults are looked up via
#'   `checkParamsObjectFunctionSimplify` using the key `"metabolites_num_neg_ctrl"`.
#' @param ruv_qval_cutoff Numeric. The q-value (adjusted p-value) threshold used
#'   internally by the ANOVA helper function (typically for filtering before ranking,
#'   though ranking is the primary selection method here). Defaults are looked up via
#'   `checkParamsObjectFunctionSimplify` using the key `"ruv_qval_cutoff"`.
#' @param ruv_fdr_method Character string. The method used for p-value adjustment
#'   (e.g., "BH", "fdr"). Defaults are looked up via
#'   `checkParamsObjectFunctionSimplify` using the key `"ruv_fdr_method"`.
#'
#' @return A named list, where each element corresponds to an assay in the input
#'   object. Each element contains a logical vector indicating which features
#'   (metabolites) in that assay were selected as negative controls. The vector
#'   is named with the feature IDs.
#'
#' @importFrom methods slot
#' @importFrom purrr map set_names map_lgl
#' @importFrom tibble column_to_rownames as_tibble is_tibble
#' @importFrom dplyr pull select filter all_of any_of mutate across
#' @importFrom rlang sym !!
#' @importFrom logger log_info log_warn
#' @describeIn getNegCtrlMetabAnova Method for MetaboliteAssayData
#' @export
setMethod(
    f = "getNegCtrlMetabAnova",
    signature = "MetaboliteAssayData",
    definition = function(theObject,
                          ruv_grouping_variable = NULL, # These args are now effectively ignored for default resolution
                          percentage_as_neg_ctrl = NULL,
                          num_neg_ctrl = NULL,
                          ruv_qval_cutoff = NULL,
                          ruv_fdr_method = NULL) {

        assay_list <- methods::slot(theObject, "metabolite_data")
        metabolite_id_col_name <- methods::slot(theObject, "metabolite_id_column")
        design_matrix <- methods::slot(theObject, "design_matrix")
        group_id <- methods::slot(theObject, "group_id") # Needed for helper
        sample_id <- methods::slot(theObject, "sample_id")


        # --- Resolve Global Parameters (Mimicking Protein version exactly) ---
        # Get values from object args slot, falling back to hardcoded defaults.
        ruv_grouping_variable_final <- checkParamsObjectFunctionSimplify(theObject, "ruv_grouping_variable", default_value = "group") # Hardcoded default
        ruv_qval_cutoff_final <- checkParamsObjectFunctionSimplify(theObject, "ruv_qval_cutoff", default_value = 0.05) # Hardcoded default
        ruv_fdr_method_final <- checkParamsObjectFunctionSimplify(theObject, "ruv_fdr_method", default_value = "BH") # Hardcoded default


        # Update object args with resolved values (Mimicking Protein version)
        theObject <- updateParamInObject(theObject, "ruv_grouping_variable") # Correct: Only 2 args
        theObject <- updateParamInObject(theObject, "ruv_qval_cutoff") # Correct: Only 2 args
        theObject <- updateParamInObject(theObject, "ruv_fdr_method") # Correct: Only 2 args

        log_info("Starting Negative Control selection using ANOVA for metabolites.")
        log_info("Parameters (Resolved):")
        log_info(sprintf("  - RUV Grouping Variable: %s", ruv_grouping_variable_final))
        log_info(sprintf("  - RUV Q-value Cutoff: %s", ruv_qval_cutoff_final))
        log_info(sprintf("  - RUV FDR Method: %s", ruv_fdr_method_final))
        # Percentage/Num are resolved per assay

        if (length(assay_list) == 0) {
            log_warn("No assays found in `metabolite_data` slot. Returning empty list.")
            return(list())
        }
        # Ensure list is named
        assay_names <- names(assay_list)
        if (is.null(assay_names)) {
            assay_names <- paste0("Assay_", seq_along(assay_list))
            log_warn("Assay list was unnamed. Using default names.")
        }

        # KIT-242 (VAL-373 Q-A): why an assay was skipped, kept for the RUV search under the current rule.
        skip_collector <- new.env(parent = emptyenv())
        skip_collector$reasons <- list()

        # --- Process Each Assay ---
        control_features_list <- lapply(seq_along(assay_list), function(i) {
            assay_name <- assay_names[i]
            assay_tibble <- assay_list[[i]]
            message(sprintf("-- Processing assay for NegCtrl ANOVA: %s", assay_name))

            # --- Basic Checks ---
            if (!tibble::is_tibble(assay_tibble)) {
                log_warn(sprintf("Assay '%s' is not a tibble. Attempting coercion.", assay_name))
                assay_tibble <- tryCatch(tibble::as_tibble(assay_tibble), error = function(e) {
                    log_warn(sprintf("Failed to coerce assay '%s' to tibble: %s. Skipping.", assay_name, e$message))
                    return(NULL)
                })
                if (is.null(assay_tibble)) {
                    return(NULL)
                } # Skip assay
            }
            if (!metabolite_id_col_name %in% colnames(assay_tibble)) {
                log_warn(sprintf("Assay '%s': Metabolite ID column '%s' not found. Skipping.", assay_name, metabolite_id_col_name))
                return(NULL)
            }
            if (nrow(assay_tibble) == 0) {
                log_warn(sprintf("Assay '%s': Contains zero rows (features). Skipping.", assay_name))
                return(NULL)
            }

            # --- Identify Sample Columns ---
            design_samples <- tryCatch(as.character(design_matrix[[sample_id]]), error = function(e) {
                character(0)
            })
            if (length(design_samples) == 0) {
                log_warn(sprintf("Assay '%s': Could not extract valid sample IDs from design matrix column '%s'. Skipping.", assay_name, sample_id))
                return(NULL)
            }
            all_assay_cols <- colnames(assay_tibble)
            sample_cols <- intersect(all_assay_cols, design_samples)
            if (length(sample_cols) < 2) { # Need at least 2 samples for ANOVA
                log_warn(sprintf("Assay '%s': Fewer than 2 sample columns identified matching design matrix. Skipping ANOVA.", assay_name))
                return(NULL)
            }
            # Ensure sample columns are numeric
            non_numeric_samples <- sample_cols[!purrr::map_lgl(assay_tibble[sample_cols], is.numeric)]
            if (length(non_numeric_samples) > 0) {
                log_warn(sprintf("Assay '%s': Non-numeric sample columns found: %s. Attempting coercion.", assay_name, paste(non_numeric_samples, collapse=', ')))
                assay_tibble <- assay_tibble |>
                    dplyr::mutate(dplyr::across(dplyr::all_of(non_numeric_samples), as.numeric))
            }

            # --- Prepare Matrix for Helper ---
            assay_matrix <- tryCatch(
                {
                    assay_tibble |>
                        dplyr::select(dplyr::all_of(c(metabolite_id_col_name, sample_cols))) |>
                        tibble::column_to_rownames(var = metabolite_id_col_name) |>
                        as.matrix()
                },
                error = function(e) {
                    log_warn(sprintf("Assay '%s': Error converting tibble to matrix: %s. Skipping.", assay_name, e$message))
                    skip_collector$reasons[[assay_name]] <- list(reason = "not_read")
                    return(NULL)
                }
            )
            if (is.null(assay_matrix)) {
                return(NULL)
            }

            assay_matrix[!is.finite(assay_matrix)] <- NA

            # Check for sufficient valid data
            valid_rows <- rowSums(!is.na(assay_matrix)) > 1
            valid_cols <- colSums(!is.na(assay_matrix)) > 1
            if (sum(valid_rows) < 2 || sum(valid_cols) < 2) {
                log_warn(sprintf("Assay '%s': Insufficient non-NA data points (<2 features or <2 samples with data) for ANOVA. Skipping.", assay_name))
                skip_collector$reasons[[assay_name]] <- list(reason = "too_little_data")
                return(NULL)
            }
            assay_matrix_filt <- assay_matrix[valid_rows, valid_cols, drop = FALSE]

            # Filter design matrix to match valid columns in assay_matrix_filt
            design_matrix_filtered <- design_matrix |>
                dplyr::filter(!!rlang::sym(sample_id) %in% colnames(assay_matrix_filt)) |>
                as.data.frame() # Helper might expect data.frame

            # Check if grouping variable has enough levels/samples after filtering
            if (!ruv_grouping_variable_final %in% colnames(design_matrix_filtered)) {
                cli::cli_abort(
                    "Control features cannot be chosen for {assay_name}: the design has no column '{ruv_grouping_variable_final}', so the features cannot be compared between groups. Choose a grouping column that is in the design.",
                    class = c("multischolar_ruv_grouping_unusable", "multischolar_refusal")
                )
            }
            # VAL-1257: the groups counted are those of the ordinary samples.
            counted <- omicsOrdinaryRows(design_matrix_filtered)
            counted_groups <- counted[[ruv_grouping_variable_final]]
            if (nrow(counted) < nrow(design_matrix_filtered)) counted_groups <- as.character(counted_groups)
            group_counts <- table(counted_groups)
            if (length(group_counts) < 2 || any(group_counts < 2)) {
                log_warn(sprintf("Assay '%s': Insufficient groups (%s) or samples per group (<2) for ANOVA based on '%s' after filtering. Skipping.", assay_name, length(group_counts), ruv_grouping_variable_final))
                all_groups <- unique(as.character(omicsOrdinaryRows(design_matrix)[[ruv_grouping_variable_final]]))
                skip_collector$reasons[[assay_name]] <- list(reason = "group_counts", groups = unique(c(names(group_counts)[group_counts < 2],
                    setdiff(all_groups[!is.na(all_groups)], names(group_counts)))))
                return(NULL)
            }


            # --- Resolve Assay-Specific Parameters (Revised for flexible percentage) ---

            # Determine the percentage for *this specific assay*
            percentage_to_use_for_assay <- NULL

            # Check 1: Explicit function argument provided?
            if (!is.null(percentage_as_neg_ctrl)) {
                if ((is.list(percentage_as_neg_ctrl) || is.vector(percentage_as_neg_ctrl)) && !is.null(names(percentage_as_neg_ctrl))) {
                    # Check 1a: Named list/vector provided - try to match name
                    if (assay_name %in% names(percentage_as_neg_ctrl)) {
                        percentage_to_use_for_assay <- percentage_as_neg_ctrl[[assay_name]]
                        log_info(sprintf("   Assay '%s': Using percentage from named argument: %s", assay_name, paste(percentage_to_use_for_assay, collapse = ", ")))
                    }
                } else if (is.vector(percentage_as_neg_ctrl) && is.null(names(percentage_as_neg_ctrl)) && length(percentage_as_neg_ctrl) == length(assay_list)) {
                    # Check 1b: Unnamed vector of correct length provided - use position
                    percentage_to_use_for_assay <- percentage_as_neg_ctrl[[i]]
                    log_info(sprintf("   Assay '%s': Using percentage from positional argument: %s", assay_name, paste(percentage_to_use_for_assay, collapse = ", ")))
                } else if (is.numeric(percentage_as_neg_ctrl) && length(percentage_as_neg_ctrl) == 1) {
                    # Check 1c: Single numeric value provided
                    percentage_to_use_for_assay <- percentage_as_neg_ctrl
                    log_info(sprintf("   Assay '%s': Using single percentage value from argument: %s", assay_name, percentage_to_use_for_assay))
                }
            }

            # Check 2: Fallback to config/default if not found in explicit args
            if (is.null(percentage_to_use_for_assay)) {
                percentage_to_use_for_assay <- checkParamsObjectFunctionSimplify(
                    theObject, "percentage_as_neg_ctrl",
                    default_value = 10
                ) # Generic key, hardcoded default 10
                log_info(sprintf("   Assay '%s': Using percentage from config/default: %s", assay_name, paste(percentage_to_use_for_assay, collapse = ", ")))
                # Update object args only if we resolved from config/default
                # Avoid overwriting if a specific value was passed via function arg
                if (is.null(percentage_as_neg_ctrl)) { # Only update args if function call arg was NULL
                    theObject <- updateParamInObject(theObject, "percentage_as_neg_ctrl")
                }
            }

            # Validate the resolved percentage
            if (!is.numeric(percentage_to_use_for_assay) || length(percentage_to_use_for_assay) != 1 || is.na(percentage_to_use_for_assay) || percentage_to_use_for_assay < 0 || percentage_to_use_for_assay > 100) {
                log_warn(sprintf("   Assay '%s': Invalid percentage resolved (%s). Must be numeric between 0 and 100. Skipping assay.", assay_name, paste(percentage_to_use_for_assay, collapse = ", ")))
                return(NULL)
            }

            # Calculate default num_neg_ctrl based on resolved percentage and *filtered* matrix
            # We use the *resolved* percentage for this assay now
            default_num_neg_ctrl <- round(nrow(assay_matrix_filt) * percentage_to_use_for_assay / 100, 0)

            # Resolve num_neg_ctrl (prioritize function arg, then config, then calculated default)
            num_neg_ctrl_assay <- NULL
            if (!is.null(num_neg_ctrl)) { # Check explicit function arg first
                # Add similar logic here if you want num_neg_ctrl to also be per-assay via list/vector
                # For now, assume num_neg_ctrl function arg is single value if provided
                if (is.numeric(num_neg_ctrl) && length(num_neg_ctrl) == 1 && !is.na(num_neg_ctrl) && num_neg_ctrl >= 0) {
                    num_neg_ctrl_assay <- num_neg_ctrl
                    log_info(sprintf("   Assay '%s': Using num_neg_ctrl from argument: %s", assay_name, num_neg_ctrl_assay))
                } else {
                    log_warn(sprintf("   Assay '%s': Invalid num_neg_ctrl argument provided. Ignoring.", assay_name))
                }
            }
            if (is.null(num_neg_ctrl_assay)) { # If not provided or invalid in args, check config/default
                num_neg_ctrl_assay <- checkParamsObjectFunctionSimplify(
                    theObject, "num_neg_ctrl",
                    default_value = default_num_neg_ctrl
                ) # Generic key
                log_info(sprintf("   Assay '%s': Using num_neg_ctrl from config/calculated default: %s", assay_name, paste(num_neg_ctrl_assay, collapse = ", ")))
                # Update object args only if resolved from config/default and function arg was NULL/invalid
                if (is.null(num_neg_ctrl) || !(is.numeric(num_neg_ctrl) && length(num_neg_ctrl) == 1 && !is.na(num_neg_ctrl) && num_neg_ctrl >= 0)) {
                    theObject <- updateParamInObject(theObject, "num_neg_ctrl")
                }
            }
            # Validate the resolved num_neg_ctrl
            if (!is.numeric(num_neg_ctrl_assay) || length(num_neg_ctrl_assay) != 1 || is.na(num_neg_ctrl_assay) || num_neg_ctrl_assay < 0) {
                log_warn(sprintf("   Assay '%s': Invalid num_neg_ctrl resolved (%s). Must be non-negative integer. Skipping assay.", assay_name, paste(num_neg_ctrl_assay, collapse = ", ")))
                return(NULL)
            }
            # Ensure integer
            num_neg_ctrl_assay <- as.integer(num_neg_ctrl_assay)

            log_info(sprintf("  Assay '%s': Final Neg Ctrl Count: %s (based on percentage: %s%%)", assay_name, num_neg_ctrl_assay, percentage_to_use_for_assay))


            # --- Prepare Design Matrix for Helper ---
            # Helper expects rownames = sample IDs and reads the grouping column, so only that column is passed
            # (as the proteomics method does). The earlier rule removed group_id, which is the grouping column on
            # every route, so the helper saw no grouping and took the first rows; it is reached only through the
            # option set when replaying records made with it (KIT-190).
            design_matrix_for_helper <- tryCatch(
                {
                    if (identical(getOption("MultiScholaR.ruv_control_grouping", "kept"), "dropped")) {
                        design_matrix_filtered |>
                            tibble::column_to_rownames(var = sample_id) |>
                            dplyr::select(-dplyr::any_of(group_id)) # Remove group_id if it exists
                    } else {
                        design_matrix_filtered |>
                            tibble::column_to_rownames(var = sample_id) |>
                            # VAL-1257: with the sample types, so that they decide, not a group's name.
                            dplyr::select(dplyr::all_of(ruv_grouping_variable_final), dplyr::any_of(OMICS_SAMPLE_ROLE_COLUMN))
                    }
                },
                error = function(e) {
                    log_warn(sprintf("Assay '%s': Error preparing design matrix for helper: %s. Skipping.", assay_name, e$message))
                    return(NULL)
                }
            )
            if (is.null(design_matrix_for_helper)) {
                return(NULL)
            }


            # --- Call Helper ---
            # **ASSUMPTION**: getNegCtrlProtAnovaHelper can handle the data
            # VAL-1257: pooled and QC samples take no part in choosing the controls.
            left_out <- omicsExcludedRuns(design_matrix_filtered, sample_id)
            control_indices_assay <- tryCatch(
                {
                    getNegCtrlProtAnovaHelper(
                        assay_matrix_filt[, !colnames(assay_matrix_filt) %in% left_out, drop = FALSE],
                        design_matrix = design_matrix_for_helper[!rownames(design_matrix_for_helper) %in% left_out, , drop = FALSE],
                        grouping_variable = ruv_grouping_variable_final,
                        # Pass the specifically resolved percentage and number for *this* assay
                        percentage_as_neg_ctrl = percentage_to_use_for_assay,
                        num_neg_ctrl = num_neg_ctrl_assay,
                        ruv_qval_cutoff = ruv_qval_cutoff_final,
                        ruv_fdr_method = ruv_fdr_method_final,
                        # KIT-190 rule (d) (VAL-110, VAL-126); the earlier rule keeps the earlier ranking.
                        candidate_rule = if (identical(getOption("MultiScholaR.ruv_control_grouping", "kept"), "dropped"))
                            "q_table_order" else "p_id_two_groups"
                    )
                },
                error = function(e) {
                    # Within this method only the helper's pool check raises this class: the method refuses an
                    # absent column itself and passes the column to the helper.
                    if (inherits(e, "multischolar_ruv_grouping_unusable")) {
                        cli::cli_abort(
                            c(
                                "Control features cannot be chosen for {assay_name}: after leaving out the pooled samples, fewer than two groups of '{ruv_grouping_variable_final}' remain.",
                                i = "Choose a grouping column with at least two groups that are not pools."
                            ),
                            parent = e,
                            class = c("multischolar_ruv_grouping_unusable", "multischolar_refusal")
                        )
                    }
                    log_warn(sprintf("Assay '%s': Error calling getNegCtrlProtAnovaHelper: %s. Skipping.", assay_name, e$message))
                    return(NULL) # Return NULL for this assay on error
                }
            )

            num_ctrl_selected <- sum(control_indices_assay, na.rm = TRUE)
            log_info(sprintf("  Assay '%s': Selected %s control features.", assay_name, sum(control_indices_assay, na.rm = TRUE)))
            return(control_indices_assay)
        })

        # Set names for the list of results
        names(control_features_list) <- assay_names

        # Remove NULL elements (skipped assays)
        final_control_list <- control_features_list[!sapply(control_features_list, is.null)]
        # KIT-242 (VAL-373 Q-A): under the current rule the skipped assays' reasons travel with the list (none: no attribute).
        if (length(skip_collector$reasons) && omicsRuvFallbackCurrent()) attr(final_control_list, "skipped") <- skip_collector$reasons

        log_info(sprintf("Finished Negative Control selection for %s assay(s).", length(final_control_list)))
        return(final_control_list)
    }
)

