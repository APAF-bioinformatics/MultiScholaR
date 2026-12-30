
#' @keywords internal
#' @noRd
.differentialAbundanceAnalysisHelperProteomicsLegacy <- function(
    theObject,
    contrasts_tbl = NULL,
    formula_string = NULL,
    group_id = NULL,
    da_q_val_thresh = NULL,
    treat_lfc_cutoff = NULL,
    eBayes_trend = NULL,
    eBayes_robust = NULL,
    args_group_pattern = NULL,
    args_row_id = NULL,
    qvalue_column = NULL,
    raw_pvalue_column = "raw_pvalue"
  ) {
    # KIT-126 audit F-02: this entry point tests the object's own table; a factors-in-the-model object is refused.
    refuseProtRuvModelObject(theObject, ".differentialAbundanceAnalysisHelperProteomicsLegacy")

    # IMMEDIATE PARAMETER VALIDATION TO CATCH INDEX ERROR
    message(sprintf("      theObject is NULL: %s", is.null(theObject)))
    message(sprintf("      contrasts_tbl is NULL: %s", is.null(contrasts_tbl)))
    if (!is.null(contrasts_tbl)) {
      message(sprintf("      contrasts_tbl class: %s", class(contrasts_tbl)))
      message(sprintf("      contrasts_tbl type: %s", typeof(contrasts_tbl)))
      message("      contrasts_tbl print:")
      print(contrasts_tbl)
      message("      Trying to access contrasts_tbl[[1]]...")
      tryCatch(
        {
          first_col <- contrasts_tbl[[1]]
          message(sprintf("      SUCCESS: contrasts_tbl[[1]] class: %s", class(first_col)))
          message(sprintf("      SUCCESS: contrasts_tbl[[1]] length: %d", length(first_col)))
          message(sprintf("      SUCCESS: contrasts_tbl[[1]] content: %s", paste(first_col, collapse = ", ")))
        },
        error = function(e) {
          message(sprintf("      ERROR accessing contrasts_tbl[[1]]: %s", e$message))
        }
      )
    }

    # Extract parameters from S4 object with fallbacks
    contrasts_tbl <- checkParamsObjectFunctionSimplify(theObject, "contrasts_tbl", contrasts_tbl)
    formula_string <- checkParamsObjectFunctionSimplify(theObject, "formula_string", "~ 0 + group")
    group_id <- checkParamsObjectFunctionSimplify(theObject, "group_id", "group")
    da_q_val_thresh <- checkParamsObjectFunctionSimplify(theObject, "da_q_val_thresh", 0.05)
    treat_lfc_cutoff <- checkParamsObjectFunctionSimplify(theObject, "treat_lfc_cutoff", 0)
    eBayes_trend <- checkParamsObjectFunctionSimplify(theObject, "eBayes_trend", TRUE)
    eBayes_robust <- checkParamsObjectFunctionSimplify(theObject, "eBayes_robust", TRUE)
    args_group_pattern <- checkParamsObjectFunctionSimplify(theObject, "args_group_pattern", "(\\d+)")
    args_row_id <- checkParamsObjectFunctionSimplify(theObject, "args_row_id", "uniprot_acc")
    # KIT-325 (VAL-714): the column that decides significance (the caller's own, else the object's setting, else BH)
    qvalue_column <- qvalue_column %||%
      daSignificanceColumn(theObject@args[["deAnalysisParameters"]][["da_significance_method"]])

    message(sprintf("   differentialAbundanceAnalysisHelper: formula_string = %s", formula_string))
    message(sprintf("   differentialAbundanceAnalysisHelper: group_id = %s", group_id))
    message(sprintf("   differentialAbundanceAnalysisHelper: da_q_val_thresh = %f", da_q_val_thresh))

    # Handle group names that start with numbers (same pattern as original wrapper)
    design_matrix <- theObject@design_matrix
    group_col <- design_matrix[[group_id]]
    message(sprintf("   differentialAbundanceAnalysisHelper: group_col length = %d", length(group_col)))
    message(sprintf("   differentialAbundanceAnalysisHelper: group_col content = %s", paste(head(group_col, 10), collapse = ", ")))

    # Check if any group names start with numbers and create mapping
    starts_with_number <- grepl("^[0-9]", group_col)
    message(sprintf("   differentialAbundanceAnalysisHelper: any start with number? %s", any(starts_with_number)))

    if (any(starts_with_number)) {

      original_groups <- unique(group_col)
      message(sprintf("   differentialAbundanceAnalysisHelper: original_groups = %s", paste(original_groups, collapse = ", ")))
      message(sprintf("   differentialAbundanceAnalysisHelper: About to process %d original groups with purrr::map_chr", length(original_groups)))

      tryCatch(
        {
          safe_groups <- daSafeGroupNames(original_groups)
          message("   differentialAbundanceAnalysisHelper: safe_groups processing SUCCESS")
        },
        error = function(e) {
          message(sprintf("   differentialAbundanceAnalysisHelper ERROR in safe_groups purrr::map_chr: %s", e$message))
          stop(e)
        }
      )

      group_mapping <- setNames(original_groups, safe_groups)
      original_contrasts <- safe_contrasts <- character() # filled when a comparisons table is renamed
      message("   differentialAbundanceAnalysisHelper: group_mapping created")

      # Update design matrix with safe names
      message("   differentialAbundanceAnalysisHelper: About to update design matrix with purrr::map_chr")
      tryCatch(
        {
          design_matrix[[group_id]] <- safe_groups[match(group_col, original_groups)]
          daAssertSameGroups(group_col, design_matrix[[group_id]])
          message("   differentialAbundanceAnalysisHelper: design matrix update SUCCESS")
        },
        error = function(e) {
          message(sprintf("   differentialAbundanceAnalysisHelper ERROR in design matrix purrr::map_chr: %s", e$message))
          stop(e)
        }
      )

      # Update contrasts table if it exists
      if (!is.null(contrasts_tbl)) {
        message("   differentialAbundanceAnalysisHelper: About to update contrasts table with purrr::map_chr")
        message(sprintf("   differentialAbundanceAnalysisHelper: contrasts_tbl[[1]] = %s", paste(contrasts_tbl[[1]], collapse = ", ")))

        tryCatch(
          {
            original_contrasts <- daContrastStrings(contrasts_tbl)
            contrasts_tbl <- daSafeContrastTable(contrasts_tbl, group_mapping)
            safe_contrasts <- daContrastStrings(contrasts_tbl)
            message("   differentialAbundanceAnalysisHelper: contrasts table update SUCCESS")
          },
          error = function(e) {
            message(sprintf("   differentialAbundanceAnalysisHelper ERROR in contrasts table purrr::map_chr: %s", e$message))
            stop(e)
          }
        )
      }

      theObject@design_matrix <- design_matrix
    }

    # Update object with validated parameters
    theObject <- updateParamInObject(theObject, "contrasts_tbl")
    theObject <- updateParamInObject(theObject, "formula_string")
    theObject <- updateParamInObject(theObject, "group_id")
    theObject <- updateParamInObject(theObject, "da_q_val_thresh")
    theObject <- updateParamInObject(theObject, "treat_lfc_cutoff")
    theObject <- updateParamInObject(theObject, "eBayes_trend")
    theObject <- updateParamInObject(theObject, "eBayes_robust")
    theObject <- updateParamInObject(theObject, "args_group_pattern")
    theObject <- updateParamInObject(theObject, "args_row_id")

    return_list <- list()
    return_list$theObject <- theObject


    # Generate QC plots (RLE, PCA, density)
    # the figures carry the user's group names, not the fit's
    named_object <- if (exists("group_mapping")) {
      daRestoreObjectNames(theObject, group_mapping, safe_contrasts, original_contrasts)
    } else theObject
    rle_plot <- plotRle(theObject = named_object, theObject@group_id) +
      theme(axis.text.x = element_text(size = 13)) +
      theme(axis.text.y = element_text(size = 13)) +
      theme(axis.title.x = element_text(size = 12)) +
      theme(axis.title.y = element_text(size = 12)) +
      theme(plot.title = element_text(size = 12)) +
      theme(legend.text = element_text(size = 12)) +
      theme(legend.title = element_text(size = 12)) +
      xlab("Samples")

    return_list$rle_plot <- rle_plot

    pca_plot <- plotPca(named_object,
      grouping_variable = theObject@group_id,
      label_column = "",
      title = "",
      font_size = 8
    ) +
      theme_bw() +
      theme(axis.text.x = element_text(size = 12)) +
      theme(axis.text.y = element_text(size = 12)) +
      theme(axis.title.x = element_text(size = 12)) +
      theme(axis.title.y = element_text(size = 12)) +
      theme(plot.title = element_text(size = 12)) +
      theme(legend.text = element_text(size = 12)) +
      theme(legend.title = element_text(size = 12))

    return_list$pca_plot <- pca_plot

    pca_plot_with_labels <- plotPca(named_object,
      grouping_variable = theObject@group_id,
      label_column = theObject@sample_id,
      title = "",
      font_size = 8
    ) +
      theme_bw() +
      theme(axis.text.x = element_text(size = 12)) +
      theme(axis.text.y = element_text(size = 12)) +
      theme(axis.title.x = element_text(size = 12)) +
      theme(axis.title.y = element_text(size = 12)) +
      theme(plot.title = element_text(size = 12)) +
      theme(legend.text = element_text(size = 12)) +
      theme(legend.title = element_text(size = 12))

    return_list$pca_plot_with_labels <- pca_plot_with_labels

    # Count the number of values
    return_list$plot_num_of_values <- plotNumOfValuesNoLog(theObject@protein_quant_table)


    # Prepare design matrix for limma
    theObject <- omicsModelObject(theObject) # VAL-1253

    rownames(theObject@design_matrix) <- theObject@design_matrix |> dplyr::pull(one_of(theObject@sample_id))


    # Run the core limma analysis using existing function
    protein_quant_matrix <- as.matrix(column_to_rownames(theObject@protein_quant_table, theObject@protein_id_column))
    contrast_strings_to_use <- contrasts_tbl[, 1]
    message(paste("   differentialAbundanceAnalysisHelper: About to call runTestsContrasts with", length(contrast_strings_to_use), "contrasts"))
    message(paste("   differentialAbundanceAnalysisHelper: protein_quant_matrix dims =", nrow(protein_quant_matrix), "x", ncol(protein_quant_matrix)))

    contrasts_results <- runTestsContrasts(protein_quant_matrix,
      contrast_strings = contrast_strings_to_use,
      design_matrix = theObject@design_matrix,
      group_id = theObject@group_id, technical_replicate_id = theObject@technical_replicate_id, # KIT-035
      formula_string = formula_string,
      weights = NA,
      treat_lfc_cutoff = as.double(treat_lfc_cutoff),
      eBayes_trend = as.logical(eBayes_trend),
      eBayes_robust = as.logical(eBayes_robust)
    )


    # The result from runTestsContrasts is a LIST with a 'results'
    # element, which ITSELF is a list of tables. For a single contrast run, we
    # need to extract the first table from the nested list.

    # Check if the expected structure exists
    if (is.null(contrasts_results) || is.null(contrasts_results$results) || length(contrasts_results$results) == 0) {
      stop("Error: differential abundance analysis function did not return results in the expected format.")
    }

    # Extract the results table (it's the first element in the nested list)
    # the fit used names R can read for groups that start with a digit: everything after it carries the user's own
    if (exists("group_mapping")) {
      contrasts_results <- daRestoreFitNames(contrasts_results, safe_contrasts, original_contrasts)
      theObject <- daRestoreObjectNames(theObject, group_mapping, safe_contrasts, original_contrasts)
      return_list$theObject <- daRestoreObjectNames(return_list$theObject, group_mapping, safe_contrasts, original_contrasts)
    }
    da_results_table <- contrasts_results$results[[1]]

    # Get the name of the contrast from the list element name
    contrast_name <- names(contrasts_results$results)[1]

    # Ensure it's a data frame before proceeding
    if (!is.data.frame(da_results_table)) {
      stop("Error: differential abundance results are not in the expected data frame format.")
    }

    # CRITICAL FIX 3.0: The 'topTreat' table needs a 'comparison' column added to it,
    # containing the name of the contrast. It also needs the protein IDs from rownames.
    da_results_table <- da_results_table |>
      tibble::rownames_to_column(var = args_row_id) |>
      dplyr::mutate(comparison = contrast_name)

    contrasts_results_table <- da_results_table

    return_list$contrasts_results <- contrasts_results
    return_list$contrasts_results_table <- contrasts_results_table

    # Extract qvalue warnings if present
    if (!is.null(contrasts_results$qvalue_warnings) && length(contrasts_results$qvalue_warnings) > 0) {
      return_list$qvalue_warnings <- contrasts_results$qvalue_warnings
    }


    # Prepare data for volcano plots
    # CRITICAL FIX: getSignificantData expects list_of_de_tables to be a list where each element
    # is itself a list of data.frames. Since we're processing one contrast at a time, we need to
    # wrap the single data.frame in an additional list layer.
    # CRITICAL FIX 2: The list element name MUST contain "=" delimiter because countStatDeGenesHelper
    # expects to split on "=" to separate comparison name from expression. Use contrast_name which
    # contains the full format like "H4_vs_WT=groupH4-groupWT"
    nested_list <- list(contrasts_results_table)
    names(nested_list) <- contrast_name # Use actual contrast name with "=" delimiter
    significant_rows <- getSignificantData(
      list_of_da_tables = list(nested_list),
      list_of_descriptions = list("RUV applied"),
      row_id = !!sym(args_row_id),
      p_value_column = !!sym(raw_pvalue_column),
      q_value_column = !!sym(qvalue_column),
      fdr_value_column = fdr_value_bh_adjustment,
      log_q_value_column = lqm,
      log_fc_column = logFC,
      comparison_column = "comparison",
      expression_column = "log_intensity",
      facet_column = analysis_type,
      q_val_thresh = da_q_val_thresh
    ) |>
      dplyr::rename(log2FC = "logFC")

    return_list$significant_rows <- significant_rows

    # Generate volcano plots
    volplot_plot <- plotVolcano(significant_rows,
      log_q_value_column = lqm,
      log_fc_column = log2FC,
      q_val_thresh = as.double(da_q_val_thresh),
      formula_string = "analysis_type ~ comparison",
      y_label = daVolcanoYLabel(qvalue_column),
      raw_p_column = raw_pvalue_column, adjusted_column = qvalue_column
    )

    return_list$volplot_plot <- volplot_plot

    # Count significant molecules
    # CRITICAL FIX: Same as above - wrap in additional list layer and use contrast_name
    nested_list_for_count <- list(contrasts_results_table)
    names(nested_list_for_count) <- contrast_name # Use actual contrast name with "=" delimiter
    num_sig_de_molecules <- printCountDaGenesTable(
      list_of_da_tables = list(nested_list_for_count),
      list_of_descriptions = list("RUV applied"),
      formula_string = "analysis_type ~ comparison",
      q_value_column = !!rlang::sym(qvalue_column)
    )

    return_list$num_sig_de_molecules_first_go <- num_sig_de_molecules

    # P-values distribution plot
    pvalhist <- printPValuesDistribution(significant_rows,
      p_value_column = !!sym(raw_pvalue_column),
      formula_string = "analysis_type ~ comparison"
    )

    return_list$pvalhist <- pvalhist


    # Create wide format output
    counts_table_to_use <- theObject@protein_quant_table

    norm_counts <- counts_table_to_use |>
      as.data.frame() |>
      column_to_rownames(args_row_id) |>
      set_colnames(paste0(colnames(counts_table_to_use[-1]), ".log2norm")) |>
      rownames_to_column(args_row_id)

    return_list$norm_counts <- norm_counts

    da_proteins_wide <- significant_rows |>
      dplyr::filter(analysis_type == "RUV applied") |>
      dplyr::select(-lqm, -colour, -analysis_type) |>
      pivot_wider(
        id_cols = c(!!sym(args_row_id)),
        names_from = c(comparison),
        names_sep = ":",
        values_from = c(log2FC, dplyr::any_of(unique(c("fdr_qvalue", qvalue_column, "fdr_value_bh_adjustment"))),
          !!sym(raw_pvalue_column))
      ) |>
      left_join(counts_table_to_use, by = join_by(!!sym(args_row_id) == !!sym(theObject@protein_id_column))) |>
      left_join(theObject@protein_id_table, by = join_by(!!sym(args_row_id) == !!sym(theObject@protein_id_column))) |>
      dplyr::arrange(across(matches(paste0("!!sym(", qvalue_column, ")")))) |>
      distinct()

    return_list$da_proteins_wide <- da_proteins_wide

    # Create long format output
    da_proteins_long <- createDaResultsLongFormat(
      lfc_qval_tbl = significant_rows |>
        dplyr::filter(analysis_type == "RUV applied"),
      norm_counts_input_tbl = as.matrix(column_to_rownames(theObject@protein_quant_table, theObject@protein_id_column)),
      raw_counts_input_tbl = as.matrix(column_to_rownames(theObject@protein_quant_table, theObject@protein_id_column)),
      row_id = args_row_id,
      sample_id = theObject@sample_id,
      group_id = group_id,
      group_pattern = args_group_pattern,
      design_matrix_norm = theObject@design_matrix,
      design_matrix_raw = theObject@design_matrix,
      protein_id_table = theObject@protein_id_table
    )

    return_list$da_proteins_long <- da_proteins_long

    # Static volcano plots with gene names
    static_volcano_plot_data <- da_proteins_long |>
      mutate(lqm = -log10(!!sym(qvalue_column))) |>
      dplyr::mutate(label = case_when(
        !!sym(qvalue_column) < da_q_val_thresh ~ "Significant",
        TRUE ~ "Not sig."
      )) |>
      dplyr::mutate(colour = case_when(
        !!sym(qvalue_column) < da_q_val_thresh ~ "purple",
        TRUE ~ "black"
      )) |>
      dplyr::mutate(colour = factor(colour, levels = c("black", "purple")))

    list_of_volcano_plots <- static_volcano_plot_data %>%
      group_by(comparison) %>%
      nest() %>%
      ungroup() %>%
      mutate(title = paste(comparison)) %>%
      mutate(plot = purrr::map2(data, title, \(x, y) {
        # KIT-333 (VAL-820): the height is -log10 of the raw p-value; colours and the line come from the adjusted column
        if (raw_pvalue_column %in% names(x)) {
          plotProtVolcanoAtPValue(x, daComparisonTitle(y, daComparisonExpression(x, y)),
            log_fc_column = "log2FC", fdr_column = qvalue_column,
            raw_pvalue_column = raw_pvalue_column, q_val_thresh = da_q_val_thresh
          )
        } else {
          plotOneVolcanoNoVerticalLines(x, daComparisonTitle(y, daComparisonExpression(x, y)),
            log_q_value_column = lqm,
            log_fc_column = log2FC
          )
        }
      }))

    return_list$list_of_volcano_plots <- list_of_volcano_plots

    # Additional summary statistics
    num_sig_de_molecules <- significant_rows %>%
      dplyr::mutate(status = case_when(
        !!sym(qvalue_column) >= da_q_val_thresh ~ "Not significant",
        log2FC >= 0 & !!sym(qvalue_column) < da_q_val_thresh ~ "Significant and Up",
        log2FC < 0 & !!sym(qvalue_column) < da_q_val_thresh ~ "Significant and Down",
        TRUE ~ "Not significant"
      )) %>%
      group_by(comparison, status) %>%
      summarise(counts = n()) %>%
      ungroup()

    return_list$num_sig_de_molecules <- num_sig_de_molecules

    # Create barplots if significant results exist
    if (num_sig_de_molecules %>%
      dplyr::filter(status != "Not significant") |>
      nrow() > 0) {
      num_sig_da_genes_barplot_only_significant <- num_sig_de_molecules %>%
        dplyr::filter(status != "Not significant") %>%
        ggplot(aes(x = status, y = counts)) +
        geom_bar(stat = "identity") +
        geom_text(stat = "identity", aes(label = counts), vjust = -0.5) +
        theme(axis.text.x = element_text(angle = 90)) +
        facet_wrap(~comparison, labeller = ggplot2::as_labeller(daComparisonLabeller(da_proteins_long)))

      return_list$num_sig_da_genes_barplot_only_significant <- num_sig_da_genes_barplot_only_significant

      num_sig_da_genes_barplot_with_not_significant <- num_sig_de_molecules %>%
        ggplot(aes(x = status, y = counts)) +
        geom_bar(stat = "identity") +
        geom_text(stat = "identity", aes(label = counts), vjust = -0.5) +
        theme(axis.text.x = element_text(angle = 90)) +
        facet_wrap(~comparison, labeller = ggplot2::as_labeller(daComparisonLabeller(da_proteins_long)))

      return_list$num_sig_da_genes_barplot_with_not_significant <- num_sig_da_genes_barplot_with_not_significant
    }

    return(return_list)
  }
