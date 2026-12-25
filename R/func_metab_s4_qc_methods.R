#' @title Metabolite Intensity Filtering Method for MetaboliteAssayData
#'
#' @description
#' Filters metabolites in *all* assays of a MetaboliteAssayData object.
#' It removes metabolites that have intensities below a certain percentile threshold
#' in a proportion of the design's samples exceeding a defined cutoff. The threshold is calculated
#' independently for each assay. A metabolite is also removed unless at least `metabolites_min_groups` groups
#' of the design each have a value (not missing) in at least `metabolites_min_values_per_group` of their
#' samples (in every sample, if the group is smaller); groups named like "pool" are not counted, and
#' a design without a group column is refused.
#'
#' @describeIn metaboliteIntensityFiltering Method for MetaboliteAssayData
#'
#' @param theObject A MetaboliteAssayData object.
#' @param metabolites_intensity_cutoff_percentile See generic definition.
#' @param metabolites_proportion_of_samples_below_cutoff See generic definition.
#' @param metabolites_min_values_per_group See generic definition.
#' @param metabolites_min_groups See generic definition.
#'
#' @importFrom dplyr pull select all_of across
#' @importFrom rlang sym
#' @importFrom stats quantile
#'
#' @return An updated MetaboliteAssayData object.
#' @export
setMethod(
    f = "metaboliteIntensityFiltering",
    signature = "MetaboliteAssayData",
    definition = function(theObject, metabolites_intensity_cutoff_percentile = NULL, metabolites_proportion_of_samples_below_cutoff = NULL,
                          metabolites_min_values_per_group = NULL, metabolites_min_groups = NULL) {
        # --- Parameter Resolution (Done once) ---
        config_intensity_percentile <- "metabolites_intensity_cutoff_percentile"
        raw_intensity_percentile <- checkParamsObjectFunctionSimplify(
            theObject,
            config_intensity_percentile,
            metabolites_intensity_cutoff_percentile
        )
        message("Raw intensity percentile from config/param: ", raw_intensity_percentile)
        cleaned_intensity_percentile <- trimws(sub("#.*$", "", raw_intensity_percentile))
        intensity_cutoff_percentile_final <- as.numeric(cleaned_intensity_percentile)

        config_proportion_cutoff <- "metabolites_proportion_of_samples_below_cutoff"
        raw_proportion_cutoff <- checkParamsObjectFunctionSimplify(
            theObject,
            config_proportion_cutoff,
            metabolites_proportion_of_samples_below_cutoff
        )
        message("Raw proportion cutoff from config/param: ", raw_proportion_cutoff)
        cleaned_proportion_cutoff <- trimws(sub("#.*$", "", raw_proportion_cutoff))
        proportion_of_samples_below_cutoff_final <- as.numeric(cleaned_proportion_cutoff)

        if (is.na(intensity_cutoff_percentile_final)) {
            stop("Failed to convert cleaned metabolites_intensity_cutoff_percentile ('", cleaned_intensity_percentile, "' from raw '", raw_intensity_percentile, "') to numeric. Check config.ini or parameter value.")
        }
        if (is.na(proportion_of_samples_below_cutoff_final)) {
            stop("Failed to convert cleaned metabolites_proportion_of_samples_below_cutoff ('", cleaned_proportion_cutoff, "' from raw '", raw_proportion_cutoff, "') to numeric. Check config.ini or parameter value.")
        }

        # --- Update Object Parameters (Done once) ---
        theObject <- updateParamInObject(theObject, config_intensity_percentile)
        theObject <- updateParamInObject(theObject, config_proportion_cutoff)

        # --- Process Each Assay in the List ---
        metabolite_id_col <- theObject@metabolite_id_column
        original_assay_list <- theObject@metabolite_data
        original_assay_names <- names(original_assay_list)

        if (length(original_assay_list) == 0) {
            warning("MetaboliteAssayData object has no assays in 'metabolite_data' slot. No filtering performed.")
            return(theObject)
        }

        design_samples <- as.character(theObject@design_matrix[[theObject@sample_id]])
        # KIT-217 (VAL-173 (2)): the per-group count of present values: values required per group (default 2) and groups
        # required (default 1), resolved after today's two, then checked against the design's groups (pool groups and
        # samples without a group not counted; no group column, or only pool groups, refused) before any assay. Both are
        # written to the object's arguments. A record made before replays with the earlier rule, which reads neither.
        group_labels_of <- function(sample_cols) NULL
        count_settings <- list(min_values_per_group = NULL, min_groups = NULL)
        if (omicsIntensityFilterCountsInForce()) {
            config_min_values <- "metabolites_min_values_per_group"
            config_min_groups <- "metabolites_min_groups"
            raw_min_values <- checkParamsObjectFunctionSimplify(theObject, config_min_values, 2L)
            raw_min_groups <- checkParamsObjectFunctionSimplify(theObject, config_min_groups, 1L)
            design_matrix <- theObject@design_matrix
            group_id <- theObject@group_id
            has_group_column <- group_id %in% names(design_matrix)
            count_settings <- omicsIntensityFilterCountSettings(if (has_group_column)
                    omicsFilterGroupLabels(design_matrix, group_id, design_samples, theObject@sample_id),
                raw_min_values, raw_min_groups, group_id, has_group_column)
            theObject <- updateParamInObject(theObject, config_min_values)
            theObject <- updateParamInObject(theObject, config_min_groups)
            group_labels_of <- function(sample_cols) omicsFilterGroupLabels(design_matrix, group_id, sample_cols, theObject@sample_id)
        }
        # KIT-312: the supplied controls each assay's filter kept although they failed it.
        exempt_entries <- list()
        # Iterate using indices
        filtered_assay_list <- lapply(seq_along(original_assay_list), function(i) {
            assay_table <- original_assay_list[[i]]
            # Determine assay name for messages (use index if no name)
            assay_name_for_msg <- if (!is.null(original_assay_names) && nzchar(original_assay_names[i])) {
                original_assay_names[i]
            } else {
                as.character(i) # Use index as fallback name
            }
            message("\nProcessing assay: ", assay_name_for_msg)

            if (!(metabolite_id_col %in% names(assay_table))) {
                warning("Metabolite ID column '", metabolite_id_col, "' not found in assay '", assay_name_for_msg, "'. Skipping this assay.")
                return(assay_table) # Return the original table if ID is missing
            }

            # KIT-202 (VAL-118 (1)): the design's samples of this assay, less the id column (every numeric column under
            # the earlier rule of a record made before); an absent or non-numeric design sample is refused.
            assay_table <- omicsEarlierRuleTable(assay_table, c(metabolite_id_col, theObject@annotation_id_column),
                "intensity_filter_samples")
            sample_cols <- omicsIntensityFilterSampleColumns(names(assay_table),
                names(assay_table)[sapply(assay_table, is.numeric)], design_samples, metabolite_id_col, assay_name_for_msg)

            if (length(sample_cols) == 0) {
                warning("No numeric sample columns found in assay '", assay_name_for_msg, "'. Skipping filtering for this assay.")
                return(assay_table)
            }

            # Extract intensity values for this assay
            threshold_cols <- omicsOrdinarySamples(sample_cols, theObject@design_matrix, theObject@sample_id)
            all_intensity_values <- assay_table |>
                dplyr::select(all_of(threshold_cols)) |>
                unlist()

            if (length(all_intensity_values) == 0 || all(is.na(all_intensity_values))) {
                warning("No valid intensity values found in assay '", assay_name_for_msg, "' to calculate threshold. Skipping filtering for this assay.")
                return(assay_table)
            }

            # Calculate threshold specifically for this assay. KIT-032 (user decision 2026-10-28): the threshold is the
            # quantile itself; the ceiling() that rounded it up to the next integer intensity is removed.
            min_metabolite_intensity_threshold <- quantile(all_intensity_values,
                na.rm = TRUE,
                probs = c(intensity_cutoff_percentile_final / 100)
            )[1]

            message("Calculated minimum intensity threshold for assay '", assay_name_for_msg, "': ", min_metabolite_intensity_threshold)

            # Filter using Helper
            filtered_assay <- metaboliteIntensityFilteringHelper(
                assay_table = assay_table,
                min_metabolite_intensity_threshold = min_metabolite_intensity_threshold,
                metabolites_proportion_of_samples_below_cutoff = proportion_of_samples_below_cutoff_final,
                metabolite_id_column = metabolite_id_col,
                sample_columns = sample_cols,
                group_labels = group_labels_of(sample_cols),
                min_values_per_group = count_settings$min_values_per_group,
                min_groups = count_settings$min_groups,
                protected_ids = theObject@args[[QC_PROTECTED_ARGS_KEY]]
            )
            exempt_entries[[length(exempt_entries) + 1L]] <<- attr(filtered_assay, "kept_by_exemption")

            message("Filtered assay '", assay_name_for_msg, "'. Original rows: ", nrow(assay_table), ", Filtered rows: ", nrow(filtered_assay))
            return(filtered_assay)
        })

        # Restore original names if they existed
        if (!is.null(original_assay_names)) {
            names(filtered_assay_list) <- original_assay_names
        }

        # Assign the list of filtered assays back to the object
        theObject@metabolite_data <- filtered_assay_list
        theObject <- qcSetKeptByExemption(theObject, "metab_intensity_filter", qcCombineKeptByExemption(exempt_entries))

        # Optional: Call a generic cleanup/design matrix function if applicable
        # theObject <- cleanDesignMatrix(theObject) # If a generic method exists

        return(theObject)
    }
)

#' @title Resolve Duplicate Features for MetaboliteAssayData
#' @name resolveDuplicateFeatures,MetaboliteAssayData-method
#' @export
#' @param theObject,itsd_pattern_columns Runtime inputs used by this function; see the usage section for accepted values.
setMethod("resolveDuplicateFeatures",
    signature = "MetaboliteAssayData",
    definition = function(theObject, itsd_pattern_columns = NULL) {
        assay_list <- methods::slot(theObject, "metabolite_data")
        id_col <- methods::slot(theObject, "metabolite_id_column") # e.g., database_identifier
        annot_col_slot_name <- methods::slot(theObject, "annotation_id_column") # Name stored in slot
        specific_name_col <- "metabolite" # *** Still assuming this holds the descriptive name ***
        itsd_regex <- methods::slot(theObject, "internal_standard_regex")
        sample_id_col <- methods::slot(theObject, "sample_id")
        design_matrix <- methods::slot(theObject, "design_matrix")

        # --- Determine which columns to check for ITSD pattern --- #
        columns_to_check_for_itsd <- itsd_pattern_columns
        if (is.null(columns_to_check_for_itsd)) {
            columns_to_check_for_itsd <- annot_col_slot_name
            message(sprintf("Parameter `itsd_pattern_columns` is NULL. Defaulting to check column specified in slot `annotation_id_column`: '%s'", annot_col_slot_name))
        } else {
            if (!is.character(columns_to_check_for_itsd)) {
                stop("`itsd_pattern_columns` must be NULL or a character vector.")
            }
            message(sprintf("Checking for ITSD regex in user-specified columns: %s", paste(columns_to_check_for_itsd, collapse = ", ")))
        }
        # ---------------------------------------------------- #

        if (length(assay_list) == 0) {
            warning("No assays found in `metabolite_data` slot. Returning object unchanged.")
            return(theObject)
        }
        if (is.na(itsd_regex) || itsd_regex == "") {
            message("No internal standard regex provided. No special handling for ITSDs will occur.")
        }

        # Ensure list is named
        assay_names <- names(assay_list)
        if (is.null(assay_names)) {
            assay_names <- paste0("Assay_", seq_along(assay_list))
            names(assay_list) <- assay_names
            warning("Assay list was unnamed. Using default names...", immediate. = TRUE)
        } else if (any(assay_names == "")) {
            needs_name <- which(assay_names == "")
            assay_names[needs_name] <- paste0("Assay_", needs_name)
            names(assay_list) <- assay_names
            warning("Some assays were unnamed. Using default names...", immediate. = TRUE)
        }

        resolved_assay_list <- purrr::map(assay_names, function(assay_name) {
            message(sprintf("-- Processing Assay: %s --", assay_name))
            assay_tibble <- assay_list[[assay_name]]
            # S-5: without an annotation column in the table, the identifier column is searched.
            if (is.null(itsd_pattern_columns)) {
                columns_to_check_for_itsd <- omicsItsdSearchColumn(colnames(assay_tibble), id_col, annot_col_slot_name)
            }

            # --- Check required columns (primary ID and specific name col are always needed) ---
            required_cols <- c(id_col, specific_name_col)
            # Also check if the columns targeted for ITSD pattern matching exist
            itsd_check_cols_exist <- columns_to_check_for_itsd %in% colnames(assay_tibble)
            missing_itsd_check_cols <- columns_to_check_for_itsd[!itsd_check_cols_exist]

            if (length(missing_itsd_check_cols) > 0) {
                warning(sprintf(
                    "Specified ITSD pattern column(s) missing from assay '%s': %s. Cannot check these columns for ITSDs.",
                    assay_name, paste(missing_itsd_check_cols, collapse = ", ")
                ), immediate. = TRUE)
                # Adjust columns to check to only those that exist
                columns_to_check_for_itsd <- columns_to_check_for_itsd[itsd_check_cols_exist]
                if (length(columns_to_check_for_itsd) == 0) {
                    message("No valid columns remain for ITSD pattern checking.")
                }
            }

            missing_req_cols <- required_cols[!required_cols %in% colnames(assay_tibble)]
            if (length(missing_req_cols) > 0) {
                warning(sprintf(
                    "Required column(s) missing from assay '%s': %s. Skipping assay.",
                    assay_name, paste(missing_req_cols, collapse = ", ")
                ), immediate. = TRUE)
                return(assay_tibble)
            }
            # -------------------------------------------------------------------------------------- #

            # --- Identify Sample Columns --- #
            design_samples <- as.character(design_matrix[[sample_id_col]])
            all_assay_cols <- colnames(assay_tibble)
            sample_cols <- intersect(all_assay_cols, design_samples)
            if (length(sample_cols) == 0) {
                warning(sprintf("No sample columns found matching design matrix. Skipping assay."), immediate. = TRUE)
                return(assay_tibble)
            }
            # -------------------------------- #

            # --- Ensure sample columns are numeric --- #
            assay_tibble_numeric <- assay_tibble %>%
                dplyr::mutate(dplyr::across(dplyr::any_of(sample_cols), as.numeric))
            # --------------------------------------- #

            # --- Add unique row identifier before splitting --- #
            assay_tibble_numeric <- assay_tibble_numeric %>%
                dplyr::mutate(.original_row_id = dplyr::row_number())
            # --------------------------------------------- #

            # --- Separate ITSDs --- #
            is_itsd_present <- FALSE
            itsd_rows <- NULL
            non_itsd_rows <- assay_tibble_numeric # Start assuming all are non-ITSD

            if (!is.na(itsd_regex) && itsd_regex != "" && length(columns_to_check_for_itsd) > 0) {
                # Apply regex to each specified column and combine results
                list_of_matches <- purrr::map(columns_to_check_for_itsd, function(col_name) {
                    values <- assay_tibble_numeric[[col_name]]
                    # Handle potential non-character columns gracefully
                    if (!is.character(values)) {
                        warning(sprintf("Column '%s' used for ITSD check is not character. Coercing.", col_name), immediate. = TRUE)
                        values <- as.character(values)
                    }
                    matches <- stringr::str_detect(values, itsd_regex)
                    matches[is.na(matches)] <- FALSE # Treat NA as no match
                    return(matches)
                })

                # Combine matches with OR logic: TRUE if it matches in *any* column
                itsd_indices <- purrr::reduce(list_of_matches, `|`)

                if (any(itsd_indices)) {
                    message(sprintf("Identified ITSDs using regex '%s' on column(s): %s.", itsd_regex, paste(columns_to_check_for_itsd, collapse = ", ")))
                    is_itsd_present <- TRUE
                    itsd_rows <- assay_tibble_numeric %>% dplyr::filter(itsd_indices)
                    non_itsd_rows <- assay_tibble_numeric %>% dplyr::filter(!itsd_indices)
                    message(sprintf("Separated %d ITSD row(s) and %d non-ITSD row(s).", nrow(itsd_rows), nrow(non_itsd_rows)))
                } else {
                    message(sprintf("No ITSDs found using regex '%s' on column(s): %s.", itsd_regex, paste(columns_to_check_for_itsd, collapse = ", ")))
                }
            }
            # ---------------------- #

            # --- Process ITSDs (if separated) --- #
            # Where the identifier is the searched column, it is what later steps match, so it is kept and only numbered.
            itsd_name_col <- if (identical(columns_to_check_for_itsd, id_col)) id_col else specific_name_col

            processed_itsd_rows <- NULL
            if (is_itsd_present && !is.null(itsd_rows) && nrow(itsd_rows) > 0) {
                message("Processing ITSD rows...")
                # Calculate average intensity first
                itsd_rows_intensity <- itsd_rows %>%
                    dplyr::rowwise() %>%
                    dplyr::mutate(
                        avg_intensity = mean(dplyr::c_across(dplyr::any_of(sample_cols)), na.rm = TRUE)
                    ) %>%
                    dplyr::ungroup() %>%
                    dplyr::mutate(avg_intensity = ifelse(is.nan(.data$avg_intensity), -Inf, .data$avg_intensity))

                # itsd_name_col (above) is the basis for checking duplicates among ITSDs
                itsd_specific_name_counts <- itsd_rows_intensity %>% dplyr::count(!!rlang::sym(itsd_name_col), name = "itsd_specific_count")
                duplicate_itsd_specific_names <- itsd_specific_name_counts %>%
                    dplyr::filter(.data$itsd_specific_count > 1) %>%
                    dplyr::pull(!!rlang::sym(itsd_name_col))

                if (length(duplicate_itsd_specific_names) > 0) {
                    message(sprintf(
                        "Found %d duplicated descriptive ITSD name(s) in column '%s': %s",
                        length(duplicate_itsd_specific_names), itsd_name_col, paste(duplicate_itsd_specific_names, collapse = ", ")
                    ))
                    message("Appending intensity rank suffix (_1, _2, ...) to descriptive name before updating ID column.")

                    # Process duplicates: Rank within each descriptive name group and create suffixed name
                    duplicates_to_rename <- itsd_rows_intensity %>%
                        dplyr::filter(!!rlang::sym(itsd_name_col) %in% duplicate_itsd_specific_names) %>%
                        dplyr::group_by(!!rlang::sym(itsd_name_col)) %>%
                        dplyr::arrange(dplyr::desc(.data$avg_intensity), .by_group = TRUE) %>%
                        dplyr::ungroup()

                    # Get non-duplicates
                    non_duplicates_itsd <- itsd_rows_intensity %>%
                        dplyr::filter(!(!!rlang::sym(itsd_name_col) %in% duplicate_itsd_specific_names)) %>% # Should not have .new_itsd_id yet
                        dplyr::mutate(.new_itsd_id = !!rlang::sym(itsd_name_col)) # Use specific name directly as new ID

                    # Numbers already in use, by another standard or an ordinary feature, are skipped.
                    duplicates_to_rename$.new_itsd_id <- omicsNumberRepeatedIds(duplicates_to_rename[[itsd_name_col]],
                        c(non_duplicates_itsd$.new_itsd_id, non_itsd_rows[[id_col]]))
                    if (identical(itsd_name_col, id_col)) omicsWarnNumberedIdsUnmatched(duplicates_to_rename$.new_itsd_id, itsd_regex)

                    # Combine and overwrite the main ID column (id_col)
                    processed_itsd_rows_temp <- dplyr::bind_rows(non_duplicates_itsd, duplicates_to_rename) %>%
                        dplyr::mutate(!!rlang::sym(id_col) := .data$.new_itsd_id) %>% # Overwrite id_col (e.g. database_identifier)
                        dplyr::select(-.data$.new_itsd_id, -.data$avg_intensity) # Clean up temp columns
                } else {
                    message("No duplicate descriptive ITSD names found.")
                    # Just overwrite id_col with the specific name if no duplicates
                    processed_itsd_rows_temp <- itsd_rows_intensity %>% # Use the one with intensity calculated
                        dplyr::mutate(!!rlang::sym(id_col) := !!rlang::sym(itsd_name_col)) %>% # Overwrite id_col
                        dplyr::select(-.data$avg_intensity) # Clean up temp col
                }

                # Final assignment after processing ITSDs
                processed_itsd_rows <- processed_itsd_rows_temp
                message(sprintf("Finished processing ITSD rows. Resulting ITSD rows: %d", nrow(processed_itsd_rows)))
            }
            # --------------------------------- #

            # --- Process Non-ITSDs --- #
            processed_non_itsd_rows <- NULL
            rows_removed_non_itsd <- 0
            if (!is.null(non_itsd_rows) && nrow(non_itsd_rows) > 0) {
                message("Processing non-ITSD rows...")
                # *** Use the correct ID column (id_col) for non-ITSD duplicate checks ***
                non_itsd_id_counts <- non_itsd_rows %>% dplyr::count(!!rlang::sym(id_col), name = "feature_count")
                duplicates_exist_non_itsd <- any(non_itsd_id_counts$feature_count > 1)

                if (!duplicates_exist_non_itsd) {
                    # *** Refer to the correct ID column in the message ***
                    message(sprintf("No duplicates found in non-ITSD ID column '%s'.", id_col))
                    processed_non_itsd_rows <- non_itsd_rows # Already has .original_row_id
                } else {
                    # *** Refer to the correct ID column in the message ***
                    message(sprintf("Resolving duplicates in non-ITSD ID column '%s': keeping the most completely measured row, then the highest average of its measured values...", id_col))
                    # Resolve duplicates on id_col: the most measured row, then the highest mean, then the first (KIT-258)
                    processed_non_itsd_rows <- non_itsd_rows %>%
                        dplyr::rowwise() %>%
                        dplyr::mutate(
                            avg_intensity = mean(dplyr::c_across(dplyr::any_of(sample_cols)), na.rm = TRUE)
                        ) %>%
                        # KIT-258 (VAL-284): the count and the mean of the measured values, neither missing nor zero
                        dplyr::mutate(
                            n_measured = length(duplicateResolutionMeasured(dplyr::c_across(dplyr::any_of(sample_cols)))),
                            avg_measured = duplicateResolutionMeasuredMean(dplyr::c_across(dplyr::any_of(sample_cols)))
                        ) %>%
                        dplyr::ungroup() %>%
                        dplyr::mutate(avg_intensity = ifelse(is.nan(.data$avg_intensity), -Inf, .data$avg_intensity)) %>%
                        # *** Group by the correct ID column ***
                        dplyr::group_by(!!rlang::sym(id_col)) %>%
                        # KIT-258: the most measured row, then the highest mean, then the first
                        keepDuplicateResolutionRow() %>%
                        dplyr::ungroup() %>%
                        dplyr::select(-.data$avg_intensity, -"n_measured", -"avg_measured") %>%
                        omicsArrangeById(id_col, c(non_itsd_rows[[id_col]], itsd_rows[[id_col]]))

                    rows_removed_non_itsd <- nrow(non_itsd_rows) - nrow(processed_non_itsd_rows)
                    if (rows_removed_non_itsd > 0) {
                        message(sprintf("Removed %d duplicate non-ITSD feature row(s).", rows_removed_non_itsd))
                    }
                }
                message(sprintf("Finished processing non-ITSD rows. Resulting non-ITSD rows: %d", nrow(processed_non_itsd_rows)))
            }
            # -------------------------- #

            # --- Combine Results and remove helper column --- #
            final_resolved_tibble <- dplyr::bind_rows(processed_itsd_rows, processed_non_itsd_rows) %>%
                dplyr::select(-.original_row_id)
            message(sprintf("Total rows after combining ITSD and non-ITSD: %d", nrow(final_resolved_tibble)))
            message("-----------------------------")
            return(final_resolved_tibble)
        }) %>% purrr::set_names(assay_names)

        # Update the slot in the object
        methods::slot(theObject, "metabolite_data") <- resolved_assay_list

        return(theObject)
    }
)

#' @title Filter Samples by Metabolite Correlation Threshold
#' @name filterSamplesByMetaboliteCorrelationThreshold,MetaboliteAssayData-method
#' @description Removes samples from a MetaboliteAssayData object based on
#'   Pearson correlation thresholds. Samples that do not have at least one
#'   replicate pair with correlation above the threshold are removed.
#'   With several assays, a sample below the threshold in one assay has its values set to missing in that assay only and is kept in the others; it leaves the design when no assay keeps a value for it.
#' @param theObject A MetaboliteAssayData object
#' @param pearson_correlation_per_pair A list of data frames (one per assay)
#'   containing pair-wise correlation results from \code{pearsonCorForSamplePairs}.
#' @param min_pearson_correlation_threshold A numeric value (0-1). Samples with
#'   correlation below this threshold in their replicate group are removed.
#' @return An updated MetaboliteAssayData object with poorly correlated samples removed (with several assays: set to missing in the assay where they fail, removed when no assay keeps a value; the samples set missing are recorded in `@args$correlation_exclusions`).
#' @importFrom dplyr filter select distinct pull
#' @importFrom tidyr pivot_longer
#' @importFrom rlang sym
#' @export
setMethod(
    f = "filterSamplesByMetaboliteCorrelationThreshold",
    signature = "MetaboliteAssayData",
    definition = function(theObject, pearson_correlation_per_pair = NULL, min_pearson_correlation_threshold = 0.5) {
        message("+===========================================================================+")
        message("|        Metabolite Sample Filtering by Correlation Threshold (S4)          |")
        message("+===========================================================================+")

        if (is.null(pearson_correlation_per_pair) || !is.list(pearson_correlation_per_pair)) {
            stop("`pearson_correlation_per_pair` must be a list of correlation data frames (one per assay).")
        }

        if (is.null(min_pearson_correlation_threshold) || !is.numeric(min_pearson_correlation_threshold)) {
            stop("`min_pearson_correlation_threshold` must be a numeric value.")
        }

        design_matrix <- theObject@design_matrix
        sample_id_col_name <- theObject@sample_id
        assay_list <- theObject@metabolite_data

        if (length(assay_list) == 0) {
            warning("No assays found in MetaboliteAssayData object.")
            return(theObject)
        }

        # KIT-255 (VAL-283): each sample is judged within each assay; a replay of a record made before keeps the body below.
        marker <- workflowReplayRuleMarkers$correlation_exclusion
        if (!identical(getOption(marker$option), marker$earlier)) {
            return(omicsCorrelationFilterWithinAssay(theObject, "metabolite_data", pearson_correlation_per_pair, min_pearson_correlation_threshold))
        }

        samples_to_remove_total <- character()

        filtered_assay_list <- purrr::map2(assay_list, pearson_correlation_per_pair, function(current_assay_data, correlation_results) {
            if (is.null(correlation_results) || nrow(correlation_results) == 0) {
                warning("No correlation results provided for assay. Skipping filtering.")
                return(current_assay_data)
            }

            run_id_col_x <- paste0(sample_id_col_name, ".x")
            run_id_col_y <- paste0(sample_id_col_name, ".y")

            if (!all(c(run_id_col_x, run_id_col_y, "pearson_correlation") %in% colnames(correlation_results))) {
                warning("Correlation results table missing expected columns. Skipping filtering.")
                return(current_assay_data)
            }

            all_samples_in_analysis <- correlation_results |>
                tidyr::pivot_longer(cols = c(!!rlang::sym(run_id_col_x), !!rlang::sym(run_id_col_y)), values_to = "sample_id") |>
                dplyr::distinct(sample_id) |>
                dplyr::pull(sample_id)

            passing_pairs <- correlation_results |>
                dplyr::filter(pearson_correlation >= min_pearson_correlation_threshold)

            samples_to_keep <- passing_pairs |>
                tidyr::pivot_longer(cols = c(!!rlang::sym(run_id_col_x), !!rlang::sym(run_id_col_y)), values_to = "sample_id") |>
                dplyr::distinct(sample_id) |>
                dplyr::pull(sample_id)

            samples_to_remove <- setdiff(all_samples_in_analysis, samples_to_keep)
            samples_to_remove_total <<- c(samples_to_remove_total, samples_to_remove)

            if (length(samples_to_remove) > 0) {
                message(sprintf(
                    "  Removing %d samples below correlation threshold: %s",
                    length(samples_to_remove), paste(samples_to_remove, collapse = ", ")
                ))
                cols_to_keep <- setdiff(colnames(current_assay_data), samples_to_remove)
                current_assay_data <- current_assay_data[, cols_to_keep, drop = FALSE]
            } else {
                message("  No samples below correlation threshold.")
            }

            return(current_assay_data)
        })

        names(filtered_assay_list) <- names(assay_list)
        theObject@metabolite_data <- filtered_assay_list

        if (length(samples_to_remove_total) > 0) {
            samples_to_remove_unique <- unique(samples_to_remove_total)
            theObject@design_matrix <- design_matrix |>
                dplyr::filter(!(!!rlang::sym(sample_id_col_name) %in% samples_to_remove_unique))
            message(sprintf("Total samples removed across all assays: %d", length(samples_to_remove_unique)))
        }

        message("+===========================================================================+")

        return(theObject)
    }
)

#' @title Calculate Pearson Correlation for Sample Pairs
#' @name pearsonCorForSamplePairs,MetaboliteAssayData-method
#' @importFrom purrr map set_names map_df
#' @importFrom tidyr pivot_longer
#' @importFrom dplyr left_join select mutate filter distinct arrange group_by summarise ungroup pull if_else case_when row_number n rename relocate
#' @importFrom tibble add_column
#' @importFrom stringr str_detect
#' @importFrom rlang sym !! :=
#' @export
#' @export
#' @param theObject,tech_rep_remove_regex,correlation_group Runtime inputs used by this function; see the usage section for accepted values.
setMethod(
    f = "pearsonCorForSamplePairs",
    signature = "MetaboliteAssayData",
    definition = function(theObject, tech_rep_remove_regex = NULL, correlation_group = NA) {

        # --- Input Validation ---
        # tech_rep_remove_regex can be NULL, checked inside helper/later use
        # correlation_group can be NA, checked below

        design_matrix <- theObject@design_matrix
        sample_id_col_name <- theObject@sample_id
        metabolite_id_col_name <- theObject@metabolite_id_column
        tech_rep_col_name <- theObject@technical_replicate_id # Default grouping if correlation_group is NA
        assay_list <- theObject@metabolite_data


        if (length(assay_list) == 0) {
            warning("No assays found in `metabolite_data` slot. Returning empty list.")
            return(list())
        }

        # Ensure list is named
        if (is.null(names(assay_list))) {
            names(assay_list) <- paste0("Assay_", seq_along(assay_list))
            warning("Assay list was unnamed. Using default names (Assay_1, Assay_2, ...).")
        }

        # Determine the actual grouping column to use for pairing samples
        replicate_group_column_name <- correlation_group
        if (is.na(correlation_group)) {
            if (is.na(tech_rep_col_name) || !tech_rep_col_name %in% colnames(design_matrix)) {
                stop("`correlation_group` is NA and `technical_replicate_id` ('", tech_rep_col_name, "') is NA or not found in design_matrix. Cannot determine sample pairing.")
            }
            replicate_group_column_name <- tech_rep_col_name
        } else {
            if (!correlation_group %in% colnames(design_matrix)) {
                stop(sprintf("Specified `correlation_group` ('%s') not found in design_matrix.", correlation_group))
            }
        }

        # Resolve tech_rep_remove_regex from config if needed (or use default)
        # Assuming the helper function or subsequent filtering handles NULL regex gracefully (meaning no filtering)
        tech_rep_remove_regex_final <- checkParamsObjectFunctionSimplifyAcceptNull(theObject, "tech_rep_remove_regex", tech_rep_remove_regex) # Allow override
        # theObject <- updateParamInObject(theObject, "tech_rep_remove_regex") # Update object if needed


        # --- Correlation Logic per Assay ---
        correlation_results_list <- purrr::map(seq_along(assay_list), function(i) {
            assay_name <- names(assay_list)[i]
            current_assay_data <- assay_list[[i]]

            # --- Correctly identify sample columns based on design matrix ---
            design_samples <- as.character(design_matrix[[sample_id_col_name]]) # Get sample IDs from design matrix
            all_assay_cols <- colnames(current_assay_data)
            sample_cols <- intersect(all_assay_cols, design_samples) # Find which design samples are columns in the assay
            metadata_cols <- setdiff(all_assay_cols, sample_cols) # All other columns are metadata/ID

            # Ensure the primary metabolite ID column is considered metadata
            if (metabolite_id_col_name %in% sample_cols) {
                warning(sprintf("Assay '%s': Metabolite ID column '%s' is also listed as a sample ID. Check configuration.", assay_name, metabolite_id_col_name))
            }
            metadata_cols <- union(metadata_cols, metabolite_id_col_name) # Ensure metabolite ID is not treated as a sample column
            sample_cols <- setdiff(all_assay_cols, metadata_cols) # Final list of sample columns

            if (length(sample_cols) < 2) { # Need at least 2 samples for correlation
                warning(sprintf("Assay '%s': Fewer than 2 sample columns found matching design matrix sample IDs. Skipping Pearson correlation.", assay_name))
                return(NULL)
            }
            # --- End Correction ---


            # Check sample consistency (now based on correctly identified sample_cols)
            design_samples_check <- design_matrix[[sample_id_col_name]] # Use original type for check
            missing_samples_in_design <- setdiff(sample_cols, as.character(design_samples_check)) # Compare character versions
            if (length(missing_samples_in_design) > 0) {
                # This condition should theoretically not be met if sample_cols were derived from design_samples,
                # but keeping as a safeguard against type issues or unexpected data.
                warning(sprintf("Assay '%s': Identified sample columns missing in design_matrix (check for type mismatches?): %s. Skipping Pearson correlation.", assay_name, paste(missing_samples_in_design, collapse = ", ")))
                return(NULL)
            }


            # Filter design matrix to match assay samples
            design_matrix_filtered <- design_matrix[design_matrix[[sample_id_col_name]] %in% sample_cols, ]

            # Ensure metabolite ID column exists
            if (!metabolite_id_col_name %in% colnames(current_assay_data)) {
                warning(sprintf("Assay '%s': Metabolite ID column '%s' not found. Skipping Pearson correlation.", assay_name, metabolite_id_col_name))
                return(NULL)
            }




            # Prepare the design matrix subset for the helper
            design_subset <- design_matrix_filtered |>
                dplyr::select(!!rlang::sym(sample_id_col_name), !!rlang::sym(replicate_group_column_name))


            # --- Ensure consistent Sample ID type (character) --- #
            # Convert the sample ID column in the design subset to character
            # to match the type expected from pivot_longer names_to
            design_subset <- design_subset |>
                dplyr::mutate(!!rlang::sym(sample_id_col_name) := as.character(!!rlang::sym(sample_id_col_name)))

            # ---------------------------------------------------- #


            # --- Calculate Correlations Directly --- #

            # 1. Get pairs of samples to compare based on the replicate grouping column
            pairs_for_comparison <- tryCatch(
                {
                    getPairsOfSamplesTable(design_subset, # Contains sample_id and replicate_group_column
                        run_id_column = sample_id_col_name,
                        replicate_group_column = replicate_group_column_name
                    )
                },
                error = function(e) {
                    warning(sprintf("Assay '%s': Error getting sample pairs: %s. Skipping correlation.", assay_name, e$message))
                    return(NULL)
                }
            )

            if (is.null(pairs_for_comparison) || nrow(pairs_for_comparison) == 0) {
                warning(sprintf("Assay '%s': No valid sample pairs found for correlation. Skipping.", assay_name))
                return(NULL)
            }

            # Get the names of the columns containing paired sample IDs (e.g., "Run.x", "Run.y")
            run_id_col_x <- paste0(sample_id_col_name, ".x")
            run_id_col_y <- paste0(sample_id_col_name, ".y")

            # Check if these columns exist in the pairs table
            if (!all(c(run_id_col_x, run_id_col_y) %in% colnames(pairs_for_comparison))) {
                warning(sprintf("Assay '%s': Expected paired sample columns ('%s', '%s') not found in pairs table. Skipping correlation.", assay_name, run_id_col_x, run_id_col_y))
                return(NULL)
            }

            # Calculate correlations as a separate vector first
            calculated_correlations <- tryCatch(
                {
                    calculateSamplePairCorrelations(
                        current_assay_data,
                        metabolite_id_col_name,
                        sample_cols,
                        as.character(pairs_for_comparison[[run_id_col_x]]),
                        as.character(pairs_for_comparison[[run_id_col_y]])
                    )
                },
                error = function(e) {
                    warning(sprintf("Assay '%s': Error during correlation calculation: %s. Returning NULL results.", assay_name, e$message))
                    return(NULL) # Return NULL if the calculation fails
                }
            )

            # Check if calculation succeeded and add the column
            if (is.null(calculated_correlations)) {
                correlation_results_raw <- NULL # Propagate failure
            } else if (length(calculated_correlations) != nrow(pairs_for_comparison)) {
                warning(sprintf("Assay '%s': Number of calculated correlations (%d) does not match number of pairs (%d). Skipping.", assay_name, length(calculated_correlations), nrow(pairs_for_comparison)))
                correlation_results_raw <- NULL
            } else {
                correlation_results_raw <- pairs_for_comparison |>
                    dplyr::mutate(pearson_correlation = calculated_correlations)
            }
            # ---------------------------------------------------------- #

            # Initialize correlation_results_filtered with raw results (will be filtered if regex provided)
            correlation_results_filtered <- correlation_results_raw

            if (is.null(correlation_results_raw)) {
                # If calculation failed earlier, correlation_results_raw is NULL
                return(NULL)
            } else if (omicsDesignDeclaresRoles(theObject@design_matrix)) {
                # VAL-1253: the marks say which samples are pooled or QC; no group name is read.
                marked <- omicsExcludedRuns(theObject@design_matrix, sample_id_col_name)
                correlation_results_filtered <- correlation_results_raw[
                    !correlation_results_raw[[run_id_col_x]] %in% marked &
                    !correlation_results_raw[[run_id_col_y]] %in% marked, ]
            } else if (!is.null(tech_rep_remove_regex_final) && tech_rep_remove_regex_final != "") {
                # Ensure the replicate group column exists in the result before filtering
                if (replicate_group_column_name %in% colnames(correlation_results_raw)) {
                    correlation_results_filtered <- correlation_results_raw |>
                        dplyr::filter(!stringr::str_detect(!!rlang::sym(replicate_group_column_name), tech_rep_remove_regex_final))
                } else {
                    warning(sprintf("Assay '%s': Replicate group column '%s' not found in correlation results. Cannot apply `tech_rep_remove_regex`. Returning unfiltered results.", assay_name, replicate_group_column_name))
                    correlation_results_filtered <- correlation_results_raw
                }
            }
            # If no regex, correlation_results_filtered already holds correlation_results_raw

            return(correlation_results_filtered)
        })

        # Set names for the list of results
        names(correlation_results_list) <- names(assay_list)

        # Remove NULL elements (skipped assays)
        non_null_count_before <- sum(!sapply(correlation_results_list, is.null))
        correlation_results_list <- correlation_results_list[!sapply(correlation_results_list, is.null)]


        return(correlation_results_list)
    }
)

#' @title Plot Pearson Correlation
#' @name plotPearson,MetaboliteAssayData-method
#' @importFrom purrr map set_names
#' @importFrom ggplot2 ggplot aes geom_histogram scale_y_continuous xlab ylab theme element_blank
#' @export
#' @param theObject,tech_rep_remove_regex,correlation_group Runtime inputs used by this function; see the usage section for accepted values.
setMethod(
    f = "plotPearson",
    signature = "MetaboliteAssayData",
    definition = function(theObject, tech_rep_remove_regex = "pool", correlation_group = NA) {
        # Get the list of correlation tibbles (one per assay)
        # tech_rep_remove_regex and correlation_group are passed down
        correlation_list <- pearsonCorForSamplePairs(theObject,
            tech_rep_remove_regex = tech_rep_remove_regex,
            correlation_group = correlation_group
        )

        if (length(correlation_list) == 0) {
            warning("No correlation results generated (likely no valid assays). Returning empty list.")
            return(list())
        }

        # Ensure list is named (pearsonCorForSamplePairs should have handled this, but double-check)
        if (is.null(names(correlation_list))) {
            names(correlation_list) <- paste0("Assay_", seq_along(correlation_list))
        }


        # --- Plotting Logic per Assay's Correlation Results ---
        pearson_plots_list <- purrr::map(seq_along(correlation_list), function(i) {
            assay_name <- names(correlation_list)[i]
            correlation_vec <- correlation_list[[i]]

            # Check if the correlation data is valid
            if (is.null(correlation_vec) || nrow(correlation_vec) == 0 || !"pearson_correlation" %in% colnames(correlation_vec)) {
                warning(sprintf("Assay '%s': Invalid or empty correlation data provided. Skipping Pearson plot.", assay_name))
                return(NULL)
            }

            # Check for all NA values
            if (all(is.na(correlation_vec$pearson_correlation))) {
                warning(sprintf("Assay '%s': All Pearson correlation values are NA. Skipping plot.", assay_name))
                return(NULL)
            }

            # Calculate breaks carefully, handling potential NAs and edge cases
            min_cor <- min(correlation_vec$pearson_correlation, na.rm = TRUE)
            # Ensure min_cor is finite; default if not
            if (!is.finite(min_cor)) min_cor <- 0

            # Use finer breaks than the protein version's 0.001 step, for visibility.
            # G3-27 (KIT-259 A3 kept: a negative correlation is shown): the axis and the 100 bins start at the lowest
            # correlation, which the figure also states.
            lower <- min(floor(min_cor * 100) / 100, 0.99)
            hist_breaks <- seq(lower, 1, length.out = 101)
            # KIT-259 (A3): the pairs with no correlation are counted in a subtitle (none: no subtitle, as before).
            missing_pairs <- sum(is.na(correlation_vec$pearson_correlation))

            # --- Create Plot ---
            tryCatch(
                {
                    pearson_plot <- correlation_vec |>
                        ggplot(aes(pearson_correlation)) +
                        geom_histogram(breaks = hist_breaks, na.rm = TRUE) +
                        # Set x-axis limits and breaks
                        # KIT-259 second correction (VAL-287; AUDIT-KIT-259-impl I02): rounded below 0, so that the tick at 0
                        # is 0 (seq() gives 5.6e-17 from -0.3, -0.6 or -0.7, and every label then printed in scientific form).
                        scale_x_continuous(limits = c(lower, 1), expand = c(0, 0)) +
                        # # Set fixed y-axis scale, similar to protein version
                        # scale_y_continuous(breaks = seq(0, 4, 1), limits = c(0, 4), expand = c(0, 0)) +
                        xlab("Pearson Correlation") +
                        ylab("Counts") +
                        ggplot2::labs(caption = sprintf("Lowest correlation: %.3f.", min_cor)) +
                        # ggtitle(paste(assay_name)) +
                        theme_bw() +
                        theme(
                            panel.grid.major = element_blank(),
                            panel.grid.minor = element_blank()
                        )
                    if (missing_pairs > 0L) {
                        pearson_plot <- pearson_plot + ggplot2::labs(subtitle = sprintf(paste(
                            "%d sample pairs shown; %d have no correlation (too few shared values, or a sample with",
                            "no variation) and are not shown."), sum(!is.na(correlation_vec$pearson_correlation)),
                            missing_pairs))
                    }

                    return(pearson_plot)
                },
                error = function(e) {
                    warning(sprintf("Assay '%s': Error creating Pearson histogram: %s. Skipping.", assay_name, e$message))
                    return(NULL)
                }
            )
        })

        # Set names for the list of plots
        names(pearson_plots_list) <- names(correlation_list)

        # Remove NULL elements (skipped assays)
        pearson_plots_list <- pearson_plots_list[!sapply(pearson_plots_list, is.null)]

        return(pearson_plots_list)
    }
)



#' Find Duplicate Metabolite Feature Identifiers
#'
#' Reports duplicated feature identifiers independently for each metabolite assay.
#'
#' @param theObject A `MetaboliteAssayData` object.
#' @return A named list of per-assay duplicate identifier tables.
#' @importFrom dplyr count filter pull %>%
#' @importFrom purrr map set_names
#' @importFrom methods slot
#'
#' @examples
#' \dontrun{
#' # Assuming 'met_assay_obj' is your MetaboliteAssayData object
#' duplicate_ids_list <- findDuplicateFeatureIDs(met_assay_obj)
#' print(duplicate_ids_list)
#'
#' # To get duplicates from the first assay (if any)
#' duplicates_assay1 <- duplicate_ids_list[[1]]
#' print(duplicates_assay1)
#' }
#' @export
findMetabDuplicateFeatureIDs <- function(theObject) {
    if (!inherits(theObject, "MetaboliteAssayData")) {
        stop("Input must be a MetaboliteAssayData object.")
    }

    assay_list <- methods::slot(theObject, "metabolite_data")
    feature_id_col <- methods::slot(theObject, "metabolite_id_column")

    if (length(assay_list) == 0) {
        warning("No assays found in `metabolite_data` slot.")
        return(list())
    }

    # Ensure list is named
    assay_names <- names(assay_list)
    if (is.null(assay_names)) {
        assay_names <- paste0("Assay_", seq_along(assay_list))
        names(assay_list) <- assay_names
        warning("Assay list was unnamed. Using default names (Assay_1, Assay_2, ...).")
    } else if (any(assay_names == "")) {
        needs_name <- which(assay_names == "")
        assay_names[needs_name] <- paste0("Assay_", needs_name)
        names(assay_list) <- assay_names
        warning("Some assays were unnamed. Using default names for them.")
    }


    duplicate_list <- purrr::map(assay_names, function(assay_name) {
        current_assay_data <- assay_list[[assay_name]]

        # Check if the feature ID column exists
        if (!feature_id_col %in% colnames(current_assay_data)) {
            warning(sprintf(
                "Assay '%s': Feature ID column '%s' not found. Skipping duplicate check.",
                assay_name, feature_id_col
            ))
            return(NULL)
        }

        # Find duplicates
        id_counts <- current_assay_data %>%
            dplyr::count(!!rlang::sym(feature_id_col), name = "count")

        duplicates_found <- id_counts %>%
            dplyr::filter(.data$count > 1)

        if (nrow(duplicates_found) > 0) {
            message(sprintf("Duplicates found in Assay: '%s' (Column: '%s')", assay_name, feature_id_col))
            return(duplicates_found)
        } else {
            # message(sprintf("No duplicates found in Assay: '%s' (Column: '%s')", assay_name, feature_id_col))
            return(NULL) # Return NULL if no duplicates
        }
    }) %>%
        purrr::set_names(assay_names) # Set names for the final list

    # Filter out assays with no duplicates for a cleaner output,
    # or keep them as NULL to indicate they were checked.
    # For clarity, let's keep the NULLs
    # duplicate_list <- duplicate_list[!sapply(duplicate_list, is.null)]

    if (all(sapply(duplicate_list, is.null))) {
        message("No duplicate feature IDs found in any assay.")
    }

    return(duplicate_list)
}

# KIT-104 W2 (back-reference #9): the duplicate resolution per assay that `metabolomicsDeclarationBinding$resolve_duplicates`
# runs, moved unchanged with its name from R/mod_metab_qc_duplicates_server_helpers.R (:1-51 at b423b764; the file was
# deleted by KIT-104 W6). KIT-214 (VAL-173 (1)): with `designSamples` (the design's sample ids) a row's mean is over the
# design's samples less the id column (`omicsDuplicateResolutionInput`); NULL keeps every numeric column, as before.
resolveMetabDuplicateAssayData <- function(
    assayList
    , metaboliteIdCol
    , assayNames = names(assayList)
    , resolveDuplicateFeaturesByIntensityFn = resolveDuplicateFeaturesByIntensity
    , logWarnFn = logger::log_warn
    , designSamples = NULL
    , annotationCol = NULL
) {
    statsList <- list()

    resolvedAssayList <- lapply(seq_along(assayList), function(i) {
        assayData <- assayList[[i]]
        assayName <- if (!is.null(assayNames)) assayNames[i] else paste0("Assay_", i)

        originalRows <- nrow(assayData)

        sampleCols <- names(assayData)[vapply(assayData, is.numeric, logical(1))]

        if (length(sampleCols) == 0) {
            logWarnFn(paste("No numeric columns found in assay:", assayName))
            statsList[[assayName]] <<- list(
                original = originalRows
                , resolved = originalRows
                , removed = 0
            )
            return(assayData)
        }

        if (!is.null(designSamples)) {
            input <- omicsDuplicateResolutionInput(assayData, sampleCols, designSamples, metaboliteIdCol, assayName, annotationCol)
            assayData <- input$table
            sampleCols <- input$columns
        }

        resolvedAssay <- resolveDuplicateFeaturesByIntensityFn(
            assay_tibble = assayData
            , id_col = metaboliteIdCol
            , sample_cols = sampleCols
        )

        resolvedRows <- nrow(resolvedAssay)

        statsList[[assayName]] <<- list(
            original = originalRows
            , resolved = resolvedRows
            , removed = originalRows - resolvedRows
        )

        resolvedAssay
    })

    names(resolvedAssayList) <- assayNames

    list(
        resolvedAssayList = resolvedAssayList
        , statsList = statsList
    )
}
