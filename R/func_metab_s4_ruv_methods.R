#' @title RUV Canonical Correlation for MetaboliteAssayData
#' @name ruvCancor,MetaboliteAssayData-method
#' @importFrom methods slot
#' @importFrom purrr map set_names map_lgl
#' @importFrom tibble column_to_rownames is_tibble as_tibble
#' @importFrom dplyr pull select filter all_of any_of mutate across
#' @importFrom rlang sym !!
#' @importFrom logger log_info log_warn log_error
#' @export
#' @export
#' @param theObject,ctrl,num_components_to_impute,ruv_grouping_variable Runtime inputs used by this function; see the usage section for accepted values.
setMethod(
    f = "ruvCancor",
    signature = "MetaboliteAssayData",
    definition = function(theObject, ctrl = NULL, num_components_to_impute = NULL, ruv_grouping_variable = NULL) {

        assay_list <- methods::slot(theObject, "metabolite_data")
        metabolite_id_col_name <- methods::slot(theObject, "metabolite_id_column")
        design_matrix <- methods::slot(theObject, "design_matrix")
        sample_id <- methods::slot(theObject, "sample_id")
        # group_id is not directly used here but good practice to extract if needed later


        # --- Resolve Global Parameters ---
        # Use generic keys as per handover doc
        # Default ctrl=NULL means it MUST be provided in args or function call
        ctrl_final <- checkParamsObjectFunctionSimplify(theObject, "ctrl", default_value = NULL)
        num_components_to_impute_final <- checkParamsObjectFunctionSimplify(theObject, "num_components_to_impute", default_value = 2)
        # Default ruv_grouping_variable = NULL, MUST be provided
        ruv_grouping_variable_final <- checkParamsObjectFunctionSimplify(theObject, "ruv_grouping_variable", default_value = NULL)


        # Update object args (using generic keys)
        theObject <- updateParamInObject(theObject, "ctrl")
        theObject <- updateParamInObject(theObject, "num_components_to_impute")
        theObject <- updateParamInObject(theObject, "ruv_grouping_variable")

        log_info("Starting RUV Canonical Correlation plot generation for metabolites.")
        log_info("Parameters (Resolved):")
        log_info("  - Control Features Key: 'ctrl' (Value type depends on input/config)")
        log_info(sprintf("  - Num Imputation Components: %s", num_components_to_impute_final))
        log_info(sprintf("  - RUV Grouping Variable: %s", ruv_grouping_variable_final))

        # --- Input Validation ---
        if (is.null(ctrl_final)) {
            log_error("Negative control features ('ctrl') must be provided either via function argument or object configuration ('args$ctrl').")
            stop("Missing required 'ctrl' parameter for ruvCancor.")
        }
        if (is.null(ruv_grouping_variable_final)) {
            log_error("RUV grouping variable ('ruv_grouping_variable') must be provided either via function argument or object configuration.")
            stop("Missing required 'ruv_grouping_variable' parameter for ruvCancor.")
        }
        if (!ruv_grouping_variable_final %in% colnames(design_matrix)) {
            log_error(sprintf("The 'ruv_grouping_variable' ('%s') is not a column in the design matrix.", ruv_grouping_variable_final))
            stop(paste0("The 'ruv_grouping_variable = ", ruv_grouping_variable_final, "' is not a column in the design matrix."))
        }
        if (!is.numeric(num_components_to_impute_final) || is.na(num_components_to_impute_final) || num_components_to_impute_final < 1) {
            log_error(sprintf("Invalid 'num_components_to_impute': %s. Must be a positive integer.", num_components_to_impute_final))
            stop(paste0("The num_components_to_impute = ", num_components_to_impute_final, " value is invalid."))
        }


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

        # --- Process Each Assay ---
        cancor_plots_list <- lapply(seq_along(assay_list), function(i) {
            assay_name <- assay_names[i]
            assay_tibble <- assay_list[[i]]
            message(sprintf("-- Processing assay for RUV Cancor Plot: %s", assay_name))

            # --- Basic Checks ---
            if (!tibble::is_tibble(assay_tibble)) {
                log_warn(sprintf("Assay '%s' is not a tibble. Attempting coercion.", assay_name), .logr = TRUE)
                assay_tibble <- tryCatch(tibble::as_tibble(assay_tibble), error = function(e) {
                    log_warn(sprintf("Failed to coerce assay '%s' to tibble: %s. Skipping.", assay_name, e$message), .logr = TRUE)
                    return(NULL)
                })
                if (is.null(assay_tibble)) {
                    return(NULL)
                } # Skip assay
            }
            if (!metabolite_id_col_name %in% colnames(assay_tibble)) {
                log_warn(sprintf("Assay '%s': Metabolite ID column '%s' not found. Skipping.", assay_name, metabolite_id_col_name), .logr = TRUE)
                return(NULL)
            }
            if (nrow(assay_tibble) == 0) {
                log_warn(sprintf("Assay '%s': Contains zero rows (features). Skipping.", assay_name), .logr = TRUE)
                return(NULL)
            }

            # --- Identify Sample Columns ---
            design_samples <- tryCatch(as.character(design_matrix[[sample_id]]), error = function(e) {
                character(0)
            })
            if (length(design_samples) == 0) {
                log_warn(sprintf("Assay '%s': Could not extract valid sample IDs from design matrix column '%s'. Skipping.", assay_name, sample_id), .logr = TRUE)
                return(NULL)
            }
            all_assay_cols <- colnames(assay_tibble)
            sample_cols <- intersect(all_assay_cols, design_samples)
            if (length(sample_cols) < 2) {
                log_warn(sprintf("Assay '%s': Fewer than 2 sample columns identified matching design matrix. Skipping RUV cancor plot.", assay_name), .logr = TRUE)
                return(NULL)
            }
            # Ensure sample columns are numeric
            non_numeric_samples <- sample_cols[!purrr::map_lgl(assay_tibble[sample_cols], is.numeric)]
            if (length(non_numeric_samples) > 0) {
                log_warn(sprintf("Assay '%s': Non-numeric sample columns found: %s. Attempting coercion.", assay_name, paste(non_numeric_samples, collapse=', ')), .logr = TRUE)
                assay_tibble <- assay_tibble |>
                    dplyr::mutate(dplyr::across(dplyr::all_of(non_numeric_samples), as.numeric))
            }

            # --- Prepare Matrix (Features x Samples) ---
            assay_matrix <- tryCatch(
                {
                    assay_tibble |>
                        dplyr::select(dplyr::all_of(c(metabolite_id_col_name, sample_cols))) |>
                        tibble::column_to_rownames(var = metabolite_id_col_name) |>
                        as.matrix()
                },
                error = function(e) {
                    log_warn(sprintf("Assay '%s': Error converting tibble to matrix: %s. Skipping.", assay_name, e$message), .logr = TRUE)
                    return(NULL)
                }
            )
            if (is.null(assay_matrix)) {
                return(NULL)
            }

            assay_matrix[!is.finite(assay_matrix)] <- NA # Handle Inf/-Inf first

            # --- Filter Design Matrix ---
            # Ensure design matrix matches the actual columns used in the assay_matrix
            design_matrix_filtered <- design_matrix |>
                dplyr::filter(!!rlang::sym(sample_id) %in% colnames(assay_matrix)) |>
                as.data.frame() # Ensure it's a data.frame if needed

            # --- Prepare Y (Samples x Features) ---
            Y_matrix <- t(assay_matrix[, as.character(design_matrix_filtered[[sample_id]]), drop = FALSE]) # Ensure column order matches filtered design

            # --- Imputation (NIPALS: imputeNipalsMatrix, KIT-087) ---
            if (anyNA(Y_matrix)) {
                log_info(sprintf("   Assay '%s': Missing values detected. Performing NIPALS imputation with %s components.", assay_name, num_components_to_impute_final), .logr = TRUE)
                Y_imputed <- tryCatch(
                    {
                        imputeNipalsMatrix(Y_matrix, ncomp = num_components_to_impute_final)
                    },
                    error = function(e) {
                        log_warn(sprintf("Assay '%s': Error during NIPALS imputation: %s. Skipping.", assay_name, e$message), .logr = TRUE)
                        return(NULL)
                    }
                )
                if (is.null(Y_imputed)) {
                    return(NULL)
                }
                Y_final <- Y_imputed
            } else {
                Y_final <- Y_matrix
            }

            # --- Prepare X (Grouping Variable) ---
            if (!ruv_grouping_variable_final %in% colnames(design_matrix_filtered)) {
                # This check should be redundant due to the initial check, but safe
                log_error(sprintf("Assay '%s': Grouping variable '%s' lost after filtering design matrix. This shouldn't happen.", assay_name, ruv_grouping_variable_final), .logr = TRUE)
                return(NULL)
            }
            X_vector <- design_matrix_filtered[[ruv_grouping_variable_final]]

            # --- Prepare ctl (Control Features Indices/Logical) ---
            # Resolve control features specific to this assay
            ctrl_assay <- NULL
            if (is.list(ctrl_final)) {
                if (assay_name %in% names(ctrl_final)) {
                    ctrl_assay <- ctrl_final[[assay_name]]
                    log_info(sprintf("   Assay '%s': Found assay-specific controls in 'ctrl' list.", assay_name), .logr = TRUE)
                } else {
                    log_warn(sprintf("Assay '%s': 'ctrl' is a list, but does not contain an element named '%s'. Skipping.", assay_name, assay_name), .logr = TRUE)
                    return(NULL)
                }
            } else {
                # If ctrl_final is not a list, assume it's a global vector (numeric, logical, character)
                # This maintains backwards compatibility if a global ctrl vector is provided
                ctrl_assay <- ctrl_final
                log_info(sprintf("   Assay '%s': Using the globally provided 'ctrl' vector.", assay_name), .logr = TRUE)
            }

            if (is.null(ctrl_assay)) {
                # This case should ideally be caught by the list check above, but as a safeguard:
                log_warn(sprintf("Assay '%s': Failed to resolve control features for this assay. Skipping.", assay_name), .logr = TRUE)
                return(NULL)
            }

            # `ruv_cancorplot` expects `ctl` relative to the *columns* of Y_final (features)
            feature_names_in_assay <- colnames(Y_final)
            control_indices_assay <- NULL # Initialize

            if (is.numeric(ctrl_assay)) {
                # If numeric indices are provided, check bounds
                if (any(ctrl_assay < 1) || any(ctrl_assay > length(feature_names_in_assay))) {
                    log_warn(sprintf("Assay '%s': Numeric 'ctrl' indices are out of bounds for the features in this assay (%s). Skipping.", assay_name, length(feature_names_in_assay)), .logr = TRUE)
                    return(NULL)
                }
                control_indices_assay <- ctrl_assay
            } else if (is.logical(ctrl_assay)) {
                # If logical, check length relative to the features *in this specific assay*
                if (length(ctrl_assay) != length(feature_names_in_assay)) {
                    # We need to align the logical vector with the current assay's features if names are present
                    if (!is.null(names(ctrl_assay))) {
                        feature_match <- match(feature_names_in_assay, names(ctrl_assay))
                        # KIT-242 (VAL-242 Q6.1): under the current rule a feature the control vector does not name is
                        # not a control; the earlier rule skipped the assay.
                        if (anyNA(feature_match) && !omicsRuvFallbackCurrent()) {
                            log_warn(sprintf("Assay '%s': Some assay features not found in named logical 'ctrl' vector. Skipping.", assay_name), .logr = TRUE)
                            return(NULL)
                        }
                        control_indices_assay <- if (anyNA(feature_match)) ctrl_assay[feature_match] %in% TRUE else ctrl_assay[feature_match]
                        if (length(control_indices_assay) != length(feature_names_in_assay)) {
                            log_warn(sprintf("Assay '%s': Length mismatch after aligning named logical 'ctrl' vector (%s) with assay features (%s). Skipping.", assay_name, length(control_indices_assay), length(feature_names_in_assay)), .logr = TRUE)
                            return(NULL)
                        }
                        log_info(sprintf("   Assay '%s': Aligned named logical 'ctrl' vector to assay features.", assay_name), .logr = TRUE)
                    } else {
                        log_warn(sprintf("Assay '%s': Unnamed logical 'ctrl' vector length (%s) does not match number of features (%s). Skipping.", assay_name, length(ctrl_assay), length(feature_names_in_assay)), .logr = TRUE)
                        return(NULL)
                    }
                } else {
                    # Length matches, assume order is correct
                    control_indices_assay <- ctrl_assay
                }
            } else if (is.character(ctrl_assay)) {
                # If character IDs, find which ones are in the current assay
                control_indices_assay <- feature_names_in_assay %in% ctrl_assay
                if (sum(control_indices_assay) == 0) {
                    log_warn(sprintf("Assay '%s': None of the provided character 'ctrl' IDs were found in the features of this assay. Skipping.", assay_name), .logr = TRUE)
                    return(NULL)
                }
                # ruv_cancorplot expects logical or numeric indices, convert the logical vector derived from character IDs
                # control_indices_assay remains logical here, which is valid for ruv_cancorplot ctl
            } else {
                log_warn(sprintf("Assay '%s': Invalid type for resolved 'ctrl_assay' parameter. Expected numeric, logical, or character. Skipping.", assay_name), .logr = TRUE)
                return(NULL)
            }

            # Final check on number of controls (use sum for logical, length for numeric)
            # Need to ensure control_indices_assay is not NULL before checking
            if (is.null(control_indices_assay)) {
                log_warn(sprintf("Assay '%s': Control indices could not be determined. Skipping.", assay_name), .logr = TRUE)
                return(NULL)
            }
            num_controls_found <- if (is.logical(control_indices_assay)) sum(control_indices_assay, na.rm = TRUE) else length(control_indices_assay)
            if (num_controls_found < 5) {
                log_warn(sprintf("Assay '%s': Fewer than 5 negative control features found/specified for this assay (%s). RUV results may be unreliable. Skipping cancor plot.", assay_name, num_controls_found), .logr = TRUE)
                # Proceeding might still work but is discouraged by the original protein code's check
                return(NULL) # Skip plot generation as per original check
            }
            log_info(sprintf("   Assay '%s': Using %s control features for cancor plot.", assay_name, num_controls_found), .logr = TRUE)

            # --- Call ruv_cancorplot ---
            cancor_plot_assay <- tryCatch(
                {
                    # Ensure ruv_cancorplot is loaded/available in the environment
                    # Requires Y = samples x features matrix
                    # Requires X = grouping vector (same length as nrow(Y))
                    # Requires ctl = logical/numeric vector identifying control columns in Y
                    ruv_cancorplot(
                        Y = Y_final,
                        X = X_vector,
                        ctl = control_indices_assay
                    )
                },
                error = function(e) {
                    log_warn(sprintf("Assay '%s': Error calling ruv_cancorplot: %s. Check if the function exists and is loaded correctly. Skipping.", assay_name, e$message), .logr = TRUE)
                    return(NULL) # Return NULL for this assay on error
                }
            )

            return(cancor_plot_assay)
        })

        # Set names for the list of plots
        names(cancor_plots_list) <- assay_names

        # Remove NULL elements (skipped assays)
        final_plots_list <- cancor_plots_list[!sapply(cancor_plots_list, is.null)]

        log_info(sprintf("Finished RUV Canonical Correlation plot generation for %s assay(s).", length(final_plots_list)))
        return(final_plots_list)
    }
)

#' Apply RUV-III Correction with Varying K
#'
#' Applies the RUV-III correction method to each assay within a
#' `MetaboliteAssayData` object. This method accounts for unwanted variation
#' using control features and a replicate structure matrix. It allows for
#' potentially different numbers of factors (`k`) to be removed for each assay.
#'
#' @param theObject A `MetaboliteAssayData` object.
#' @param ruv_grouping_variable Character string. The column name in the
#'   `design_matrix` that defines the replicate structure for RUV-III (e.g.,
#'   biological groups where variation *within* the group is considered noise).
#'   Defaults are looked up via `checkParamsObjectFunctionSimplify` using the
#'   key `"ruv_grouping_variable"`. Must be provided.
#' @param ruv_number_k An integer or a named list/vector.
#'   - If an integer, this number of factors (`k`) is removed from all assays.
#'   - If a named list/vector, the names must correspond to the assay names
#'     in `metabolite_data`. The value associated with each name specifies the
#'     `k` for that assay. Assays not named will use a default `k`.
#'   Defaults are looked up via `checkParamsObjectFunctionSimplify` using the key
#'   `"ruv_number_k"`.
#' @param ctrl A logical vector, numeric vector, character vector, or a named list.
#'   - If a vector, it specifies the control features used for all assays.
#'     Can be logical (matching features), numeric indices, or character IDs.
#'   - If a named list, the names must correspond to assay names. Each element
#'     should be a vector specifying controls for that specific assay.
#'   Defaults are looked up via `checkParamsObjectFunctionSimplify` using the key
#'   `"ctrl"`. Must be provided.
#' @return A modified `MetaboliteAssayData` object where the `metabolite_data`
#'   slot contains the RUV-corrected assay data. Features or samples with only
#'   NA/NaN values after correction are removed. The `design_matrix` is updated
#'   via `cleanDesignMatrix`.
#'
#' @importFrom methods slot slot<-
#' @importFrom purrr map map_lgl map_chr set_names
#' @importFrom tibble column_to_rownames rownames_to_column as_tibble is_tibble
#' @importFrom dplyr pull select filter all_of any_of mutate across left_join relocate distinct
#' @importFrom rlang sym !! :=
#' @importFrom logger log_info log_warn log_error
#' @importFrom stringr str_split
#' @describeIn ruvIII_C_Varying Method for MetaboliteAssayData
#' @export
setMethod(
    f = "ruvIII_C_Varying",
    signature = "MetaboliteAssayData",
    definition = function(theObject,
                          ruv_grouping_variable = NULL,
                          ruv_number_k = NULL,
                          ctrl = NULL) {

        # KIT-242 Part B (VAL-242 OD-1 (c), Q6.1, Q6.2 (c)): under the current rule the correction runs by cause
        # (`omicsRuvCorrectByCause`), which calls this method under the earlier rule for the assays it corrects.
        if (omicsRuvFallbackCurrent()) return(omicsRuvCorrectByCause(theObject, ruv_grouping_variable, ruv_number_k, ctrl))

        assay_list <- methods::slot(theObject, "metabolite_data")
        metabolite_id_col_name <- methods::slot(theObject, "metabolite_id_column")
        design_matrix <- methods::slot(theObject, "design_matrix")
        sample_id <- methods::slot(theObject, "sample_id")
        group_id <- methods::slot(theObject, "group_id") # Extract for context, though not directly used below
        technical_replicate_id <- methods::slot(theObject, "technical_replicate_id") # Extract for context


        # --- Resolve Parameters (Prioritize function args, then object args) ---

        # 1. RUV Grouping Variable
        if (!is.null(ruv_grouping_variable)) {
            ruv_grouping_variable_final <- ruv_grouping_variable
            log_info(sprintf("Using 'ruv_grouping_variable' from function argument: %s", ruv_grouping_variable_final))
        } else {
            ruv_grouping_variable_final <- checkParamsObjectFunctionSimplify(theObject, "ruv_grouping_variable", default_value = NULL)
            log_info(sprintf("Using 'ruv_grouping_variable' from object args or default: %s", ruv_grouping_variable_final))
        }

        # 2. RUV Number K (k)
        if (!is.null(ruv_number_k)) {
            ruv_number_k_resolved <- ruv_number_k
            log_info("Using 'ruv_number_k' from function argument.")
        } else {
            ruv_number_k_resolved <- checkParamsObjectFunctionSimplify(theObject, "ruv_number_k", default_value = NULL)
            log_info("Using 'ruv_number_k' from object args or default.")
        }

        # 3. Control Features (ctrl)
        if (!is.null(ctrl)) {
            ctrl_resolved <- ctrl
            log_info("Using 'ctrl' from function argument.")
        } else {
            ctrl_resolved <- checkParamsObjectFunctionSimplify(theObject, "ctrl", default_value = NULL)
            log_info("Using 'ctrl' from object args or default.")
        }

        # Debug detailed ctrl info
        if (is.list(ctrl_resolved) && !is.null(ctrl_resolved)) {
            for (nm in names(ctrl_resolved)) {
                ctrl_item <- ctrl_resolved[[nm]]
                num_ctrl <- if (is.logical(ctrl_item)) sum(ctrl_item, na.rm = TRUE) else length(ctrl_item)
            }
        }

        # --- Update Object Args (Store the resolved values) ---
        # We store the *final* value used, regardless of source
        # Using direct slot assignment as updateParamInObject seemed problematic
        theObject@args$ruv_grouping_variable <- ruv_grouping_variable_final
        theObject@args$ruv_number_k <- ruv_number_k_resolved
        theObject@args$ctrl <- ctrl_resolved

        # --- Validation (Using the final resolved values) ---
        if (is.null(ruv_grouping_variable_final)) {
            log_error("Missing required parameter 'ruv_grouping_variable'. Must be provided in function call or object args.")
            stop("Missing required 'ruv_grouping_variable'")
        }
        if (!ruv_grouping_variable_final %in% colnames(design_matrix)) {
            log_error(sprintf("Resolved 'ruv_grouping_variable' ('%s') not found as a column in the design matrix.", ruv_grouping_variable_final), .logr = TRUE)
            stop("'ruv_grouping_variable' not in design matrix")
        }
        if (is.null(ruv_number_k_resolved)) {
            log_error("Missing required parameter 'ruv_number_k' (K value). Must be provided in function call or object args.")
            stop("Missing required 'ruv_number_k'")
        }
        if (is.null(ctrl_resolved)) {
            log_error("Missing required parameter 'ctrl' (control features). Must be provided in function call or object args.")
            stop("Missing required 'ctrl'")
        }

        log_info("Starting RUV-III C Varying correction for metabolites.")
        log_info("Parameters (Resolved):")
        log_info(sprintf("  - RUV Grouping Variable: %s", ruv_grouping_variable_final))
        log_info(sprintf("  - RUV Number K (k): Type '%s' (Value(s) resolved per assay)", paste(class(ruv_number_k_resolved), collapse = ", ")))
        log_info(sprintf("  - Control Features (ctrl): Type '%s' (Value(s) resolved per assay)", paste(class(ctrl_resolved), collapse = ", ")))

        if (!is.list(assay_list)) {
            assay_list <- list(assay_list)
        }

        if (length(assay_list) == 0) {
            log_warn("No assays found in `metabolite_data` slot. Returning object unchanged.")
            return(theObject)
        }
        # Ensure list is named
        assay_names <- names(assay_list)
        if (is.null(assay_names) || any(assay_names == "")) {
            needs_name <- which(is.null(assay_names) | assay_names == "")
            new_names <- paste0("Assay_", seq_along(assay_list))
            assay_names[needs_name] <- new_names[needs_name]
            names(assay_list) <- assay_names
            log_warn("Assay list contained unnamed or empty elements. Using default names (Assay_...).", immediate. = TRUE)
        }

        # --- Validate structure of k and ctrl if they are lists ---
        is_k_list <- is.list(ruv_number_k_resolved)
        # Check if ctrl is a list, but NOT a data.frame (which could be passed accidentally)
        is_ctrl_list <- is.list(ctrl_resolved) && !is.data.frame(ctrl_resolved)

        # Validate names if k is a list
        if (is_k_list && !all(assay_names %in% names(ruv_number_k_resolved))) {
            missing_k <- setdiff(assay_names, names(ruv_number_k_resolved))
            log_error(sprintf("If 'ruv_number_k' is a list, its names must match assay names. Missing K for: %s", paste(missing_k, collapse=', ')), .logr = TRUE)
            stop("Names in 'ruv_number_k' list do not match assay names.")
        }
        # Validate names if ctrl is a list
        if (is_ctrl_list && !all(assay_names %in% names(ctrl_resolved))) {
            missing_ctrl <- setdiff(assay_names, names(ctrl_resolved))
            log_error(sprintf("If 'ctrl' is a list, its names must match assay names. Missing ctrl for: %s", paste(missing_ctrl, collapse=', ')), .logr = TRUE)
            stop("Names in 'ctrl' list do not match assay names.")
        }
        # Validate type if k is NOT a list (must be single numeric for multiple assays)
        if (!is_k_list && length(assay_list) > 1 && !(is.numeric(ruv_number_k_resolved) && length(ruv_number_k_resolved) == 1 && !is.na(ruv_number_k_resolved))) {
            log_error("If multiple assays exist, 'ruv_number_k' must be a single non-NA numeric value or a named list.", .logr = TRUE)
            stop("Invalid format for 'ruv_number_k' for multiple assays.")
        }
        # Validate type if ctrl is NOT a list (must be vector for multiple assays)
        if (!is_ctrl_list && length(assay_list) > 1 && !(is.logical(ctrl_resolved) || is.numeric(ctrl_resolved) || is.character(ctrl_resolved))) {
            log_error("If multiple assays exist and 'ctrl' is not a list, it must be a logical, numeric, or character vector (applied globally).", .logr = TRUE)
            stop("Invalid format for 'ctrl' for multiple assays.")
        }


        # --- Process Each Assay ---
        # KIT-308 (VAL-525): per assay, the features RUV-III-C could not correct and this step removes
        uncorrected_by_assay <- list()
        corrected_assay_list <- lapply(seq_along(assay_list), function(i) {
            assay_name <- assay_names[i]
            assay_tibble <- assay_list[[i]]
            message(sprintf("-- Processing assay for RUVIII: %s", assay_name))

            # --- Get Assay-Specific k and ctrl ---
            k_assay <- if (is_k_list) ruv_number_k_resolved[[assay_name]] else ruv_number_k_resolved
            ctrl_assay_input <- if (is_ctrl_list) ctrl_resolved[[assay_name]] else ctrl_resolved

            # Validate k_assay
            if (!is.numeric(k_assay) || length(k_assay) != 1 || is.na(k_assay) || k_assay < 0) {
                log_warn(sprintf("Assay '%s': Invalid K value resolved (%s). Must be a non-negative integer. Skipping.", assay_name, paste(k_assay, collapse = ", ")), .logr = TRUE)
                return(NULL)
            }
            k_assay <- as.integer(k_assay) # Ensure integer

            # --- Basic Checks & Data Prep ---
            if (!tibble::is_tibble(assay_tibble)) {
                log_warn(sprintf("Assay '%s' is not a tibble. Skipping.", assay_name), .logr = TRUE)
                return(NULL)
            }
            if (!metabolite_id_col_name %in% colnames(assay_tibble)) {
                log_warn(sprintf("Assay '%s': ID column '%s' not found. Skipping.", assay_name, metabolite_id_col_name), .logr = TRUE)
                return(NULL)
            }
            if (nrow(assay_tibble) < 1) {
                log_warn(sprintf("Assay '%s' has no features. Skipping.", assay_name), .logr = TRUE)
                return(NULL)
            }

            # Identify sample columns based on design matrix
            design_samples <- tryCatch(as.character(design_matrix[[sample_id]]), error = function(e) {
                character(0)
            })
            if (length(design_samples) == 0) {
                log_warn(sprintf("Assay '%s': No valid sample IDs in design matrix. Skipping.", assay_name), .logr = TRUE)
                return(NULL)
            }
            all_assay_cols <- colnames(assay_tibble)
            sample_cols <- intersect(all_assay_cols, design_samples)
            if (length(sample_cols) < 2) {
                log_warn(sprintf("Assay '%s': Fewer than 2 sample columns found. Skipping.", assay_name), .logr = TRUE)
                return(NULL)
            }

            # Ensure sample columns are numeric
            non_numeric_samples <- sample_cols[!purrr::map_lgl(assay_tibble[sample_cols], is.numeric)]
            if (length(non_numeric_samples) > 0) {
                log_warn(sprintf("Assay '%s': Coercing non-numeric sample columns to numeric: %s", assay_name, paste(non_numeric_samples, collapse=', ')), .logr = TRUE)
                assay_tibble <- assay_tibble |> dplyr::mutate(dplyr::across(dplyr::all_of(non_numeric_samples), as.numeric))
            }

            # Convert to matrix (features x samples)
            # Handle potential duplicate feature IDs before converting to rownames
            assay_matrix <- tryCatch(
                {
                    n_initial <- nrow(assay_tibble)
                    assay_tibble_unique <- assay_tibble |>
                        dplyr::group_by(!!rlang::sym(metabolite_id_col_name)) |>
                        dplyr::filter(dplyr::row_number() == 1) |> # Keep only first instance
                        dplyr::ungroup()
                    n_final <- nrow(assay_tibble_unique)
                    if (n_final < n_initial) {
                        log_warn(sprintf("Assay '%s': Duplicate feature IDs detected in '%s'. Keeping first instance only (%s/%s features).", assay_name, metabolite_id_col_name, n_final, n_initial), .logr = TRUE)
                    }
                    assay_tibble_unique |>
                        tibble::column_to_rownames(var = metabolite_id_col_name) |>
                        dplyr::select(dplyr::all_of(sample_cols)) |> # Select only sample columns
                        as.matrix()
                },
                error = function(e) {
                    log_warn(sprintf("Assay '%s': Error converting to matrix: %s. Skipping.", assay_name, e$message), .logr = TRUE)
                    return(NULL)
                }
            )
            if (is.null(assay_matrix)) {
                return(NULL)
            }
            assay_matrix[!is.finite(assay_matrix)] <- NA # Handle Inf/-Inf AFTER conversion

            # Filter design matrix to match actual samples in matrix
            design_matrix_filtered <- design_matrix |>
                dplyr::filter(!!rlang::sym(sample_id) %in% colnames(assay_matrix)) |>
                as.data.frame() # Ensure data.frame

            if (nrow(design_matrix_filtered) < 2) {
                log_warn(sprintf("Assay '%s': Fewer than 2 samples remain after filtering design matrix. Skipping.", assay_name), .logr = TRUE)
                return(NULL)
            }
            if (nrow(assay_matrix) < 1) {
                log_warn(sprintf("Assay '%s': Fewer than 1 feature remains. Skipping.", assay_name), .logr = TRUE)
                return(NULL)
            }


            # --- Prepare Y (Samples x Features) --- NO IMPUTATION ---
            # Ensure column order matches filtered design matrix sample order
            Y_final <- t(assay_matrix[, as.character(design_matrix_filtered[[sample_id]]), drop = FALSE])

            # Check for NAs *before* RUV-III, as the helper might not handle them
            if (anyNA(Y_final)) {
                log_warn(sprintf("   Assay '%s': Some values are missing in this data set. The correction fills each missing value with a prediction from the other measurements only to work out the unwanted variation; the corrected table keeps these values missing.", assay_name), .logr = TRUE)
            }

            # Check dimensions after transpose
            if (nrow(Y_final) < 2 || ncol(Y_final) < 1) {
                log_warn(sprintf("Assay '%s': Insufficient dimensions after preparing Y matrix. Skipping.", assay_name), .logr = TRUE)
                return(NULL)
            }


            # --- Prepare M Matrix (using filtered design matrix) ---
            M <- tryCatch(
                {
                    getRuvIIIReplicateMatrixHelper(
                        design_matrix_filtered,
                        !!rlang::sym(sample_id),
                        !!rlang::sym(ruv_grouping_variable_final)
                    )
                },
                error = function(e) {
                    log_warn(sprintf("Assay '%s': Error getting RUV III Replicate Matrix: %s. Skipping.", assay_name, e$message), .logr = TRUE)
                    return(NULL)
                }
            )
            if (is.null(M)) {
                return(NULL)
            } # Skip if M fails

            # Ensure M matrix dimensions match Y_final rows (samples)
            if (nrow(M) != nrow(Y_final) || !identical(rownames(M), rownames(Y_final))) {
                log_warn(sprintf("Assay '%s': M matrix rownames do not match Y matrix rownames after filtering. Attempting to reorder.", assay_name), .logr = TRUE)
                # Attempt to reorder M based on Y_final rownames if possible
                matched_m_rows <- match(rownames(Y_final), rownames(M))
                if (anyNA(matched_m_rows)) {
                    log_error("   Cannot reorder M matrix - rownames mismatch. Skipping.")
                    return(NULL)
                }
                M <- M[matched_m_rows, , drop = FALSE]
                log_info("   Reordered M matrix rows to match Y matrix.")
                if (nrow(M) != nrow(Y_final)) { # Double check after reorder
                    log_error("   M matrix row count still mismatch after reorder. Skipping.")
                    return(NULL)
                }
            }


            # --- Prepare potentialControls for RUVIII_C_Varying ---
            feature_names_in_assay <- colnames(Y_final) # Features present in Y_final

            # Resolve ctrl_assay_input into a logical vector aligned with feature_names_in_assay
            ctrl_logical_assay <- NULL
            if (is.null(ctrl_assay_input)) {
                log_warn(sprintf("Assay '%s': Resolved control features ('ctrl') is NULL. Skipping.", assay_name), .logr = TRUE)
                return(NULL)
            } else if (is.numeric(ctrl_assay_input)) {
                if (any(ctrl_assay_input < 1) || any(ctrl_assay_input > length(feature_names_in_assay))) {
                    log_warn(sprintf("Assay '%s': Numeric 'ctrl' indices are out of bounds (%s features). Skipping.", assay_name, length(feature_names_in_assay)), .logr = TRUE)
                    return(NULL)
                }
                ctrl_logical_assay <- seq_along(feature_names_in_assay) %in% ctrl_assay_input
            } else if (is.logical(ctrl_assay_input)) {
                if (length(ctrl_assay_input) != length(feature_names_in_assay)) {
                    if (!is.null(names(ctrl_assay_input))) {
                        # Try to align based on names
                        feature_match <- match(feature_names_in_assay, names(ctrl_assay_input))
                        if (anyNA(feature_match)) {
                            log_warn(sprintf("Assay '%s': Some assay features not found in named logical 'ctrl' vector. Skipping.", assay_name), .logr = TRUE)
                            return(NULL)
                        }
                        ctrl_logical_assay <- ctrl_assay_input[feature_match]
                        if (length(ctrl_logical_assay) != length(feature_names_in_assay)) {
                            log_warn(sprintf("Assay '%s': Length mismatch after aligning named logical 'ctrl' vector. Skipping.", assay_name), .logr = TRUE)
                            return(NULL)
                        }
                        log_info(sprintf("   Assay '%s': Aligned named logical 'ctrl' vector to assay features.", assay_name), .logr = TRUE)
                    } else {
                        log_warn(sprintf("Assay '%s': Unnamed logical 'ctrl' vector length (%s) does not match features (%s). Skipping.", assay_name, length(ctrl_assay_input), length(feature_names_in_assay)), .logr = TRUE)
                        return(NULL)
                    }
                } else {
                    ctrl_logical_assay <- ctrl_assay_input # Assume correct order
                }
            } else if (is.character(ctrl_assay_input)) {
                ctrl_logical_assay <- feature_names_in_assay %in% ctrl_assay_input
            } else {
                log_warn(sprintf("Assay '%s': Invalid type for resolved 'ctrl' parameter. Expected numeric, logical, or character. Skipping.", assay_name), .logr = TRUE)
                return(NULL)
            }

            if (is.null(ctrl_logical_assay)) {
                log_warn(sprintf("Assay '%s': Failed to resolve control features to logical vector. Skipping.", assay_name), .logr = TRUE)
                return(NULL)
            }
            num_controls_found <- sum(ctrl_logical_assay, na.rm = TRUE)
            if (num_controls_found < 1) {
                log_warn(sprintf("Assay '%s': No control features identified after resolution. Skipping.", assay_name), .logr = TRUE)
                return(NULL)
            }
            log_info(sprintf("   Assay '%s': Using %s control features.", assay_name, num_controls_found), .logr = TRUE)

            # Get the names of the control features
            potential_controls_names <- feature_names_in_assay[ctrl_logical_assay]


            # RUV-III cannot estimate more factors than it has controls observed in every sample; with fewer it
            # returns no finite values (KIT-005's rule for proteomics).
            complete_controls <- sum(colSums(!is.finite(Y_final[, which(ctrl_logical_assay), drop = FALSE])) == 0L)
            if (k_assay > complete_controls) {
                cli::cli_abort(c("RUV-III cannot estimate {k_assay} factor{?s} from {complete_controls} control{?s} observed in every sample of assay {.val {assay_name}}.",
                    i = "choose a smaller k or a larger control set, filter for completeness first, or run normalisation without RUV"), class = "omics_ruv_insufficient_controls")
            }

            # --- Call RUVIII_C_Varying ---
            cln_mat <- tryCatch(
                {
                    # Check if RUVIII_C_Varying exists
                    if (!exists("RUVIII_C_Varying", mode = "function")) {
                        stop("Function 'RUVIII_C_Varying' not found. Ensure it is loaded from its package or source file.")
                    }
                    # KIT-301 (VAL-484): with missing values, the directions come from the NIPALS-filled matrix; the fill
                    # uses the components `ruvCancor` uses (the stored argument, else 2).
                    if (ruvIIICNeedsFill(Y_final, k_assay)) {
                        ruvIIICCorrect(
                            k = k_assay,
                            Y = Y_final,
                            M = M,
                            toCorrect = colnames(Y_final),
                            potentialControls = potential_controls_names,
                            ncomp = theObject@args[["ruvCancor"]][["num_components_to_impute"]] %||% 2
                        )
                    } else {
                    RUVIII_C_Varying(
                        k = k_assay,
                        Y = Y_final, # Use data potentially containing NAs
                        M = M,
                        toCorrect = colnames(Y_final), # Correct all features
                        potentialControls = potential_controls_names
                    )
                    }
                },
                error = function(e) {
                    log_warn(sprintf("Assay '%s': Error calling RUVIII_C_Varying: %s. Skipping.", assay_name, e$message), .logr = TRUE)
                    return(NULL)
                }
            )
            if (is.null(cln_mat) || !is.matrix(cln_mat)) {
                log_warn(sprintf("Assay '%s': RUVIII_C_Varying did not return a valid matrix. Skipping.", assay_name), .logr = TRUE)
                return(NULL) # Skip assay if RUV fails
            }

            # --- Clean Corrected Matrix ---
            # Transpose result back to Features x Samples for cleaning
            corrected_matrix <- t(cln_mat)
            # KIT-224 (decision M8): each feature keeps its level, as in proteomics (`restoreRuvFeatureLevels`). The
            # earlier rule (the replay of a record made before) keeps RUVIII_C_Varying's values as they are.
            levels_marker <- workflowReplayRuleMarkers$ruv_feature_levels
            if (!identical(getOption(levels_marker$option), levels_marker$earlier)) {
                corrected_matrix <- restoreRuvFeatureLevels(corrected_matrix,
                    t(Y_final)[rownames(corrected_matrix), colnames(corrected_matrix), drop = FALSE])
            }

            # Remove features (rows) with no finite values
            valid_features <- rowSums(is.finite(corrected_matrix), na.rm = TRUE) > 0
            uncorrected_by_assay[[assay_name]] <<- rownames(corrected_matrix)[!valid_features]
            corrected_matrix_filt_f <- corrected_matrix[valid_features, , drop = FALSE]
            if (nrow(corrected_matrix_filt_f) == 0) {
                log_warn(sprintf("Assay '%s': No features remained after removing non-finite rows post-RUV. Skipping.", assay_name), .logr = TRUE)
                return(NULL)
            }

            # Remove samples (columns) with no finite values
            valid_samples <- colSums(is.finite(corrected_matrix_filt_f), na.rm = TRUE) > 0
            corrected_matrix_filt_fs <- corrected_matrix_filt_f[, valid_samples, drop = FALSE]
            if (ncol(corrected_matrix_filt_fs) == 0) {
                log_warn(sprintf("Assay '%s': No samples remained after removing non-finite columns post-RUV. Skipping.", assay_name), .logr = TRUE)
                return(NULL)
            }

            log_info(sprintf("   Assay '%s': RUV correction applied. Dimensions before cleaning: %sx%s, After: %sx%s", assay_name, nrow(corrected_matrix), ncol(corrected_matrix), nrow(corrected_matrix_filt_fs), ncol(corrected_matrix_filt_fs)), .logr = TRUE)

            # --- Reconstruct Tibble ---
            # Get original metadata columns relevant to the remaining features
            metadata_cols <- setdiff(colnames(assay_tibble), sample_cols) # All original non-sample columns
            # Filter the *original* tibble to get metadata for rows that remain
            original_metadata_tibble <- assay_tibble |>
                dplyr::filter(!!rlang::sym(metabolite_id_col_name) %in% rownames(corrected_matrix_filt_fs)) |>
                dplyr::select(dplyr::all_of(c(metabolite_id_col_name, metadata_cols))) # Ensure ID column is selected

            # Ensure metadata IDs are unique before join (should be due to earlier handling, but safe)
            original_metadata_tibble <- original_metadata_tibble |>
                dplyr::distinct(!!rlang::sym(metabolite_id_col_name), .keep_all = TRUE)


            reconstructed_tibble <- tryCatch(
                {
                    corrected_data_tibble <- corrected_matrix_filt_fs |>
                        as.data.frame() |>
                        tibble::rownames_to_column(var = metabolite_id_col_name) |>
                        tibble::as_tibble()

                    # Join corrected data with filtered original metadata
                    # Ensure join column types match (rownames_to_column is character)
                    original_metadata_tibble_char <- original_metadata_tibble |>
                        dplyr::mutate(!!rlang::sym(metabolite_id_col_name) := as.character(!!rlang::sym(metabolite_id_col_name)))
                    corrected_data_tibble_char <- corrected_data_tibble |>
                        dplyr::mutate(!!rlang::sym(metabolite_id_col_name) := as.character(!!rlang::sym(metabolite_id_col_name)))

                    final_tibble <- dplyr::left_join(original_metadata_tibble_char, corrected_data_tibble_char, by = metabolite_id_col_name) |>
                        # Ensure original column order (metadata first, then remaining samples)
                        dplyr::relocate(
                            dplyr::all_of(colnames(original_metadata_tibble)), # All metadata cols
                            dplyr::all_of(colnames(corrected_matrix_filt_fs))
                        ) # Remaining sample cols

                    # Check if join resulted in expected columns
                    if (!identical(sort(colnames(final_tibble)), sort(c(colnames(original_metadata_tibble), colnames(corrected_matrix_filt_fs))))) {
                        log_warn(sprintf("Assay '%s': Column mismatch after joining corrected data and metadata.", assay_name), .logr = TRUE)
                        # Potentially return NULL or the corrected_data_tibble only
                    }
                    final_tibble
                },
                error = function(e) {
                    log_warn(sprintf("Assay '%s': Error reconstructing tibble after RUV correction: %s. Skipping.", assay_name, e$message), .logr = TRUE)
                    return(NULL) # Return NULL on error
                }
            )

            message(sprintf("   Assay '%s' RUV-III correction complete.", assay_name))
            return(reconstructed_tibble)
        })

        # Set names and remove NULLs
        names(corrected_assay_list) <- assay_names
        final_corrected_list <- corrected_assay_list[!sapply(corrected_assay_list, is.null)]

        if (length(final_corrected_list) == 0) {
            log_warn("No assays were successfully processed by RUV-III. Returning original object.")
            return(theObject)
        }

        # Update the slot in the object
        methods::slot(theObject, "metabolite_data") <- final_corrected_list

        # KIT-303 (K303I-01): the correction applied, by assay (an assay left uncorrected is absent), under a fixed key
        # written by assignment: the configuration's section and the caller-named keys do not say what was applied
        theObject@args$ruv_correction_applied <- list(
            k = stats::setNames(lapply(names(final_corrected_list), function(a) {
                as.integer(if (is_k_list) ruv_number_k_resolved[[a]] else ruv_number_k_resolved)
            }), names(final_corrected_list)),
            grouping = ruv_grouping_variable_final, replicate_structure = NA_character_,
            uncorrected_features = uncorrected_by_assay[names(final_corrected_list)])

        # --- Clean Design Matrix ---
        theObject <- tryCatch(
            {
                log_info("Cleaning design matrix to match remaining samples after RUV...")
                cleanDesignMatrix(theObject)
            },
            error = function(e) {
                log_warn(sprintf("Error running cleanDesignMatrix after RUV correction: %s. Design matrix might not be fully synchronized.", e$message), .logr = TRUE)
                return(theObject)
            }
        )

        log_info(sprintf("RUV-III correction process finished for %s assay(s).", length(final_corrected_list)))
        return(theObject)
    }
)
