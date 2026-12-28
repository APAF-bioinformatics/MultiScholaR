# ----------------------------------------------------------------------------
# daAnalysisWrapperFunction
# ----------------------------------------------------------------------------
#' @export
daAnalysisWrapperFunction <- function(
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
  refuseProtRuvModelObject(theObject, "daAnalysisWrapperFunction")
  contrasts_tbl <- checkParamsObjectFunctionSimplify(theObject, "contrasts_tbl", NULL)
  # KIT-218 (H1): the comparisons are read as text from a data frame; anything else is refused.
  if (!is.data.frame(contrasts_tbl)) {
    cli::cli_abort(c("{.arg contrasts_tbl} must be a data frame with one comparison per row in its first column",
      x = "it is {.obj_type_friendly {contrasts_tbl}}"), class = "prot_da_contrasts_invalid", call = NULL)
  }
  formula_string <- checkParamsObjectFunctionSimplify(theObject, "formula_string", " ~ 0 + group")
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

  # Add preprocessing for group names that start with numbers
  design_matrix <- theObject@design_matrix
  group_col <- design_matrix[[theObject@group_id]]

  # Check if any group names start with numbers and create mapping
  starts_with_number <- grepl("^[0-9]", group_col)
  if (any(starts_with_number)) {
    original_groups <- unique(group_col)
    safe_groups <- daSafeGroupNames(original_groups)
    group_mapping <- setNames(original_groups, safe_groups)
    original_contrasts <- safe_contrasts <- character() # filled when a comparisons table is renamed

    # Update design matrix with safe names
    design_matrix[[theObject@group_id]] <- safe_groups[match(group_col, original_groups)]
    daAssertSameGroups(group_col, design_matrix[[theObject@group_id]])

    # Update contrasts table if it exists
    if (!is.null(contrasts_tbl)) {
      original_contrasts <- daContrastStrings(contrasts_tbl)
      contrasts_tbl <- daSafeContrastTable(contrasts_tbl, group_mapping)
      safe_contrasts <- daContrastStrings(contrasts_tbl)
    }

    theObject@design_matrix <- design_matrix
  }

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
  return_list$da_significance_method <- daSignificanceMethodOfColumn(qvalue_column) # KIT-325

  ## plot RLE plot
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

  ## plot PCA plot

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

  ## Count the number of values
  if (inherits(theObject, "MetaboliteAssayData")) {
    # Convert metabolite data to matrix format
    metabolite_matrix <- getDataMatrix(theObject)
    return_list$plot_num_of_values <- plotNumOfValuesNoLog(metabolite_matrix)
  } else if (inherits(theObject, "ProteinQuantitativeData")) {
    return_list$plot_num_of_values <- plotNumOfValuesNoLog(theObject@protein_quant_table)
  }

  ## Compare the different experimental groups and obtain lists of differentially expressed proteins.")

  rownames(theObject@design_matrix) <- theObject@design_matrix |> dplyr::pull(one_of(theObject@sample_id))

  # Check if object contains DPC-Quant results and use limpa dpc if available
  use_dpc_de <- FALSE
  dpc_quant_results <- NULL

  if (!is.null(theObject@args$limpa_dpc_quant_results)) {
    dpc_quant_results <- theObject@args$limpa_dpc_quant_results
    use_dpc_de <- TRUE
  }

  # CRITICAL FIX: Use the correct column for contrast strings
  # The downstream functions expect "comparison=expression" format (from full_format column)
  # NOT just the raw contrast expression (from contrasts column)
  if ("full_format" %in% names(contrasts_tbl)) {
    contrast_strings_to_use <- as.character(contrasts_tbl$full_format) # Use full_format column, as text
  } else {
    # Auto-generate full_format column from raw contrasts
    raw_contrasts <- as.character(contrasts_tbl[[1]]) # KIT-218: every row, as text

    # Generate friendly names and full format
    full_format_strings <- sapply(raw_contrasts, function(contrast_string) {
      if (grepl("=", contrast_string)) {
        return(contrast_string)
      }
      # Remove "group" prefixes if present for friendly name
      clean_string <- gsub("^group", "", contrast_string)
      clean_string <- gsub("-group", "-", clean_string)

      # Create friendly name by replacing - with _vs_
      friendly_name <- gsub("-", "_vs_", clean_string)

      # Create full format: friendly_name=original_contrast_string
      paste0(friendly_name, "=", contrast_string)
    })

    contrast_strings_to_use <- full_format_strings
  }

  # Run differential expression analysis
  if (use_dpc_de && requireNamespace("limpa", quietly = TRUE)) {

    # The EList is now pre-filtered and stored, so we can use it directly
    y_elist_filtered <- dpc_quant_results$quantified_elist

    if (is.null(y_elist_filtered)) {
      stop("FATAL: The quantified_elist is missing from the object's args. It should have been created by proteinMissingValueImputationLimpa.")
    }

    # VAL-1253: pooled and QC samples are not in the model.
    theObject <- omicsModelObject(theObject)
    modelled <- as.character(theObject@design_matrix[[theObject@sample_id]])
    if (ncol(y_elist_filtered) != length(modelled)) y_elist_filtered <- y_elist_filtered[, modelled]
    assertOmicsDaDesignValues(theObject@design_matrix, formula_string, colnames(y_elist_filtered$E), theObject@sample_id)

    # Create design matrix for dpcDA
    design_matrix_for_dpcde <- model.matrix(as.formula(formula_string), asOmicsDesignLabels(theObject@design_matrix))


    # Run dpcDE using the synchronized EList
    dpc_fit <- limpa::dpcDE(y_elist_filtered, design_matrix_for_dpcde, plot = FALSE)

    # KIT-303 (VAL-508, VAL-501): limpa's correction mode takes the removed factors from the residual degrees of freedom here too
    limpa_adjustment <- ruvEntryPointAdjustment(theObject, formula_string, "limpa", limpa = TRUE)
    if (limpa_adjustment$k_apply > 0L) dpc_fit <- ruvAdjustFitForRemovedFactors(dpc_fit, limpa_adjustment$k_apply, drop = TRUE)

    # Convert dpcDE results to format compatible with runTestsContrasts
    contrasts_results <- convertDpcDAToStandardFormat(
      dpc_fit = dpc_fit,
      contrast_strings = contrast_strings_to_use,
      design_matrix = design_matrix_for_dpcde,
      eBayes_trend = as.logical(eBayes_trend),
      eBayes_robust = as.logical(eBayes_robust)
    )

  } else {
    # Standard limma analysis (existing code)

    data_matrix <- getDataMatrix(theObject)

    # KIT-303 (VAL-508, VAL-499): the exported entry point takes the factors RUV-III-C removed from the test's degrees of freedom
    ruv_adjustment <- ruvEntryPointAdjustment(theObject, formula_string, "proteomics")
    data_matrix <- ruvAddUncorrectedRows(data_matrix, ruv_adjustment$uncorrected) # KIT-308 (VAL-525): not tested, listed

    run_da <- function(...) runTestsContrasts(data_matrix,
      contrast_strings = contrast_strings_to_use,
      design_matrix = theObject@design_matrix,
      group_id = theObject@group_id, technical_replicate_id = theObject@technical_replicate_id, # KIT-035
      formula_string = formula_string,
      weights = NA,
      treat_lfc_cutoff = as.double(treat_lfc_cutoff),
      eBayes_trend = as.logical(eBayes_trend),
      eBayes_robust = as.logical(eBayes_robust),
      ...
    )
    # only a recorded RUV step adds the argument: the call is otherwise exactly as before
    contrasts_results <- if (ruv_adjustment$k_apply > 0L) run_da(ruv_removed_k = ruv_adjustment$k_apply) else run_da()
  }

  # the fit used names R can read for groups that start with a digit: everything after it carries the user's own
  if (exists("group_mapping")) {
    contrasts_results <- daRestoreFitNames(contrasts_results, safe_contrasts, original_contrasts)
    theObject <- daRestoreObjectNames(theObject, group_mapping, safe_contrasts, original_contrasts)
    return_list$theObject <- daRestoreObjectNames(return_list$theObject, group_mapping, safe_contrasts, original_contrasts)
  }
  contrasts_results_table <- contrasts_results$results

  return_list$contrasts_results <- contrasts_results
  return_list$contrasts_results_table <- contrasts_results_table

  # --- NEW: Generate P-value distribution plots for diagnostics ---
  raw_pval_hist_list <- purrr::imap(contrasts_results_table, \(da_tbl, contrast_name) {
    # Check if raw_pvalue column exists
    if (!"raw_pvalue" %in% colnames(da_tbl)) {
      warning(paste("raw_pvalue column not found for contrast:", contrast_name))
      return(NULL)
    }

    # Create the histogram
    p <- ggplot(da_tbl, aes(x = raw_pvalue)) +
      geom_histogram(aes(y = after_stat(density)), bins = 30, boundary = 0, color = "black", fill = "lightblue") +
      labs(
        title = paste("Raw P-value Distribution for:", daComparisonTitle(contrast_name)),
        subtitle = "A uniform distribution (red line) is expected under the null hypothesis.",
        x = "Raw P-value",
        y = "Density"
      ) +
      theme_bw() +
      geom_hline(yintercept = 1, linetype = "dashed", color = "red")

    return(p)
  })

  # Remove any NULLs from list if a plot failed and add to the main return list
  return_list$raw_pval_histograms <- purrr::compact(raw_pval_hist_list)
  # --- END NEW ---

  ## Prepare data for drawing the volcano plots

  # KIT-218: contrasts_results_table is already a list of tables named "<name>=<expression>", one per
  # contrast; it is passed once, as protein_deAnalysisWrapperFunction does.
  significant_rows <- getSignificantData(
    list_of_da_tables = list(contrasts_results_table),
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

  # Print the volcano plots
  volplot_plot <- plotVolcano(significant_rows,
    log_q_value_column = lqm,
    log_fc_column = log2FC,
    q_val_thresh = as.double(da_q_val_thresh),
    formula_string = "analysis_type ~ comparison",
    y_label = daVolcanoYLabel(qvalue_column),
    raw_p_column = raw_pvalue_column, adjusted_column = qvalue_column
  )


  return_list$volplot_plot <- volplot_plot

  ## Count the number of up or down significant differentially expressed proteins.
  num_sig_da_molecules_first_go <- printCountDaGenesTable(
    list_of_da_tables = list(contrasts_results_table),
    list_of_descriptions = list("RUV applied"),
    formula_string = "analysis_type ~ comparison",
    q_value_column = !!rlang::sym(qvalue_column)
  )

  return_list$num_sig_da_molecules_first_go <- num_sig_da_molecules_first_go

  ## Print p-values distribution figure
  pvalhist <- printPValuesDistribution(significant_rows,
    p_value_column = !!sym(raw_pvalue_column),
    formula_string = "analysis_type ~ comparison"
  )

  return_list$pvalhist <- pvalhist

  ## Create wide format output file
  norm_counts <- NA

  message("--- Checking object type and data access ---")
  message(sprintf("   Object class: %s", class(theObject)))

  counts_table_to_use <- getCountsTable(theObject)

  norm_counts <- counts_table_to_use |>
    as.data.frame() |>
    column_to_rownames(args_row_id) |>
    set_colnames(paste0(colnames(counts_table_to_use[-1]), ".log2norm")) |>
    rownames_to_column(args_row_id)


  return_list$norm_counts <- norm_counts

  # Helper to handle protein ID joining based on object type
  dealWithProteinIdJoining <- function(df) {
    if (inherits(theObject, "MetaboliteAssayData")) {
      # For metabolites, we don't need to join with protein_id_table
      df
    } else if (inherits(theObject, "ProteinQuantitativeData")) {
      # For proteins, join with protein_id_table
      df |>
        left_join(theObject@protein_id_table,
          by = join_by(!!sym(args_row_id) == !!sym(theObject@protein_id_column))
        )
    } else {
      stop(sprintf("Unsupported object type: %s", class(theObject)))
    }
  }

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
    left_join(counts_table_to_use, by = join_by(!!sym(args_row_id) == !!sym(args_row_id))) |>
    dealWithProteinIdJoining() |>
    dplyr::arrange(across(matches("!!sym(qvalue_column)"))) |>
    distinct()


  return_list$da_proteins_wide <- da_proteins_wide


  ## Create long format output file

  # Create appropriate ID table based on object type
  id_table <- if (inherits(theObject, "MetaboliteAssayData")) {
    message("   Using metabolite data as ID table for MetaboliteAssayData")
    # For metabolites, create a simple ID table from the metabolite data
    theObject@metabolite_data |>
      dplyr::select(!!sym(args_row_id)) |>
      dplyr::distinct()
  } else if (inherits(theObject, "ProteinQuantitativeData")) {
    message("   Using protein_id_table for ProteinQuantitativeData")
    theObject@protein_id_table
  } else {
    stop(sprintf("Unsupported object type: %s", class(theObject)))
  }

  da_proteins_long <- createDaResultsLongFormat(
    lfc_qval_tbl = significant_rows |>
      dplyr::filter(analysis_type == "RUV applied"),
    norm_counts_input_tbl = getDataMatrix(theObject),
    raw_counts_input_tbl = getDataMatrix(theObject),
    row_id = args_row_id,
    sample_id = theObject@sample_id,
    group_id = group_id,
    group_pattern = args_group_pattern,
    design_matrix_norm = theObject@design_matrix,
    design_matrix_raw = theObject@design_matrix,
    protein_id_table = id_table
  )

  return_list$da_proteins_long <- da_proteins_long


  ## Plot static volcano plot
  # KIT-329: the height is -log10 of the raw p-value (see `differentialAbundanceAnalysis`); colours and the
  # significant call still come from the adjusted column.
  static_volcano_plot_data <- da_proteins_long |>
    mutate(lqm = -log10(pmax(!!sym(raw_pvalue_column), .Machine$double.xmin))) |>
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
      # KIT-329: the largest raw p-value called significant, on the height's scale
      significant_p <- x[[raw_pvalue_column]][!is.na(x[[qvalue_column]]) & x[[qvalue_column]] < da_q_val_thresh]
      p_threshold <- if (length(significant_p)) max(significant_p) else min(x[[raw_pvalue_column]], na.rm = TRUE) / 10
      plotOneVolcanoNoVerticalLines(x, daComparisonTitle(y, daComparisonExpression(x, y)),
        log_q_value_column = lqm,
        log_fc_column = log2FC,
        q_val_thresh = p_threshold,
        y_label = expression(-log[10](italic(p)))
      )
    }))

  return_list$list_of_volcano_plots <- list_of_volcano_plots


  # Generate volcano plots with gene names

  list_of_volcano_plots_with_gene_names <- tryCatch(
    {

      # Step 1: Group by comparison
      grouped_data <- static_volcano_plot_data %>%
        group_by(comparison)

      # Step 2: Nest
      nested_data <- grouped_data %>%
        nest()

      # Step 3: Ungroup
      ungrouped_data <- nested_data %>%
        ungroup()

      # Step 4: Add title
      with_title <- ungrouped_data %>%
        mutate(title = paste(comparison))

      # Step 5: Add plots with detailed error handling
      with_plots <- with_title %>%
        mutate(plot = purrr::map(data, \(x) {

          # Check uniprot_tbl structure

          # Check if gene_names column exists
          if (!"gene_names" %in% colnames(uniprot_tbl)) {
            stop("gene_names column missing from uniprot_tbl")
          }

          # Process gene names with detailed debugging
          uniprot_with_gene_names <- tryCatch(
            {
              uniprot_tbl |>
                mutate(gene_name = purrr::map_chr(gene_names, \(x) {
                  tryCatch(
                    {
                      if (is.na(x) || is.null(x) || x == "") {
                        ""
                      } else {
                        split_result <- str_split(x, "; ")[[1]]
                        if (length(split_result) > 0) split_result[1] else ""
                      }
                    },
                    error = function(e) {
                      cat(sprintf("DEBUG_66: Error processing gene name: %s\n", e$message))
                      ""
                    }
                  )
                }))
            },
            error = function(e) {
              stop(e)
            }
          )


          # Call plot function
          printOneVolcanoPlotWithProteinLabel(
            input_table = x,
            uniprot_table = uniprot_with_gene_names,
            protein_id_column = protein_id_column,
            input_title = "",
            fdr_threshold = da_q_val_thresh,
            fdr_column = !!sym(qvalue_column),
            number_of_genes = 10
          )
        }))

      with_plots
    },
    error = function(e) {
      cat(sprintf("DEBUG_66: CRITICAL ERROR in volcano plot generation: %s\n", e$message))
      cat("DEBUG_66: Full error object:\n")
      print(e)
      cat("DEBUG_66: Traceback:\n")
      print(traceback())
      NULL
    }
  )

  return_list$list_of_volcano_plots_with_gene_names <- list_of_volcano_plots_with_gene_names


  ## Return the number of significant molecules
  num_sig_da_molecules <- significant_rows %>%
    dplyr::mutate(status = case_when(
      !!sym(qvalue_column) >= da_q_val_thresh ~ "Not significant",
      log2FC >= 0 & !!sym(qvalue_column) < da_q_val_thresh ~ "Significant and Up",
      log2FC < 0 & !!sym(qvalue_column) < da_q_val_thresh ~ "Significant and Down",
      TRUE ~ "Not significant"
    )) %>%
    group_by(comparison, status) %>% # expression, analysis_type,
    summarise(counts = n()) %>%
    ungroup()

  formula_string <- ". ~ comparison"

  return_list$num_sig_da_molecules <- num_sig_da_molecules

  if (num_sig_da_molecules %>%
    dplyr::filter(status != "Not significant") |>
    nrow() > 0) {
    num_sig_da_genes_barplot_only_significant <- num_sig_da_molecules %>%
      dplyr::filter(status != "Not significant") %>%
      ggplot(aes(x = status, y = counts)) +
      geom_bar(stat = "identity") +
      geom_text(stat = "identity", aes(label = counts), vjust = -0.5) +
      theme(axis.text.x = element_text(angle = 90)) +
      facet_wrap(as.formula(formula_string))

    num_of_comparison_only_significant <- num_sig_da_molecules |>
      distinct(comparison) |>
      nrow()

    return_list$num_sig_da_genes_barplot_only_significant <- num_sig_da_genes_barplot_only_significant
    return_list$num_of_comparison_only_significant <- num_of_comparison_only_significant
  }

  if (num_sig_da_molecules %>%
    dplyr::filter(status != "Not significant") |>
    nrow() > 0) {
    num_sig_da_genes_barplot_with_not_significant <- num_sig_da_molecules %>%
      ggplot(aes(x = status, y = counts)) +
      geom_bar(stat = "identity") +
      geom_text(stat = "identity", aes(label = counts), vjust = -0.5) +
      theme(axis.text.x = element_text(angle = 90)) +
      facet_wrap(as.formula(formula_string))

    num_of_comparison_with_not_significant <- num_sig_da_molecules |>
      distinct(comparison) |>
      nrow()

    return_list$num_sig_da_genes_barplot_with_not_significant <- num_sig_da_genes_barplot_with_not_significant
    return_list$num_of_comparison_with_not_significant <- num_of_comparison_with_not_significant
  }

  return_list
}
