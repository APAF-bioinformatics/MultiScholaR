# ----------------------------------------------------------------------------
# generateProtDAVolcanoPlotGlimma
# ----------------------------------------------------------------------------
## ----------------------------------------------------------------------------------------------------------------------------------------------------------------------
#' Generate Interactive Volcano Plot using Glimma
#'
#' @importFrom purrr map map2 walk walk2 compact imap
#' @importFrom stringr str_extract str_detect
#' @importFrom dplyr filter select mutate bind_rows arrange distinct relocate
#' @importFrom tibble rownames_to_column
#' @importFrom ggplot2 ggplot aes geom_bar geom_text theme_bw element_text labs facet_wrap ggsave
#' @importFrom viridis viridis plasma inferno
#' @importFrom writexl write_xlsx
#' @importFrom vroom vroom_write
#' @export
#' @param da_results_list,selected_contrast,uniprot_tbl,args_row_id,fdr_column,raw_p_value_column,log2fc_column,da_q_val_thresh,uniprot_id_column,gene_names_column,display_columns,output_dir,... Runtime inputs used by this function; see the usage section for accepted values.
#' @param lfc_thresh The absolute log2 fold-change cutoff a highlighted protein reaches (KIT-220, VAL-191 (6): the
#'   analysis's cutoff; a protein is highlighted when its FDR is below `da_q_val_thresh` and its absolute log2 fold
#'   change is at least this). The default 1 keeps other callers as before.
generateProtDAVolcanoPlotGlimma <- function(
  da_results_list,
  selected_contrast = NULL,
  uniprot_tbl = NULL,
  args_row_id = "uniprot_acc",
  fdr_column = NULL,
  raw_p_value_column = "raw_pvalue",
  log2fc_column = "log2FC",
  da_q_val_thresh = 0.05,
  uniprot_id_column = "Entry",
  gene_names_column = "gene_names",
  display_columns = c("best_uniprot_acc"),
  output_dir = NULL,
  lfc_thresh = 1,
  ...
) {
  # KIT-325 (VAL-714): the column that decided the run's significance (results that record none were decided by Storey's q-value)
  fdr_column <- fdr_column %||% daSignificanceColumn(daResultsSignificanceMethod(da_results_list))
  if (isDIAResultManifest(da_results_list) && !is.null(selected_contrast)) {
    # KIT-016: the page published at DA time is a saved rendered asset; the module shows it without rebuilding
    # the widget and without loading Glimma in the application process (the fallback below rebuilds it for a
    # result published before the asset existed or at another threshold).
    page <- resolveDIAInteractiveVolcanoAsset(da_results_list, selected_contrast, da_q_val_thresh)
    if (!is.null(page)) return(shiny::tags$iframe(srcdoc = daVolcanoPageDocument(page), style = "width:100%;height:820px;border:0;",
      title = paste("Interactive volcano", selected_contrast)))
  }
  requireOptionalPackage("Glimma", "interactive volcano plots")
  logger::log_info("--- Entering generateProtDAVolcanoPlotGlimma (glimmaXY refactor) ---")

  # --- Semi-automated Test Capture Logic ---
  if (getOption("multischolar.capture_glimma_data", FALSE)) {
    # tryCatch({
    #   # Use provided output_dir or fallback to a temp directory
    #   base_dir <- if (!is.null(output_dir)) output_dir else tempdir()
    #   capture_dir <- file.path(base_dir, "glimma_fixtures")
    #
    #   if (!dir.exists(capture_dir)) dir.create(capture_dir, recursive = TRUE)
    #
    #   timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
    #   filename <- file.path(capture_dir, paste0("glimma_snapshot_", timestamp, ".rds"))
    #
    #   logger::log_info(sprintf("   Capturing test data to: %s", filename))
    #   saveRDS(list(
    #     da_results_list = da_results_list,
    #     selected_contrast = selected_contrast,
    #     uniprot_tbl = uniprot_tbl,
    #     args_row_id = args_row_id,
    #     fdr_column = fdr_column,
    #     raw_p_value_column = raw_p_value_column,
    #     log2fc_column = log2fc_column,
    #     da_q_val_thresh = da_q_val_thresh,
    #     uniprot_id_column = uniprot_id_column,
    #     gene_names_column = gene_names_column,
    #     display_columns = display_columns
    #   ), file = filename)
    # }, error = function(e) {
    #   logger::log_warn(sprintf("   Failed to capture test data: %s", conditionMessage(e)))
    # })
  }
  # ------------------------------------------

  logger::log_info(sprintf("   selected_contrast = %s", as.character(selected_contrast)[1]))

  if (isDIAResultManifest(da_results_list)) {
    da_results_list <- readDIAResultDisplay(da_results_list, selected_contrast, expression = TRUE)
  }
  if (is.null(da_results_list) || is.null(da_results_list$da_proteins_long)) {
    logger::log_warn("   No DA results available")
    return(NULL)
  }

  if (is.null(selected_contrast)) {
    logger::log_info("   No contrast selected")
    return(NULL)
  }

  da_proteins_long <- da_results_list$da_proteins_long
  comparison_to_search <- selected_contrast

  # Robust contrast matching
  # First, log available contrasts for debugging
  available_contrasts <- unique(da_proteins_long$comparison)
  logger::log_info(sprintf("   Glimma: Available contrasts in data: %s", paste(available_contrasts, collapse = ", ")))
  logger::log_info(sprintf("   Glimma: Target contrast: %s", as.character(selected_contrast)[1]))

  contrast_data <- da_proteins_long |>
    dplyr::filter(comparison == selected_contrast)

  if (nrow(contrast_data) == 0) {
    # Try fuzzy match if exact match fails
    # 1. Try removing characters like '=', '-', ' '
    clean_target <- gsub("[^A-Za-z0-9]", "", selected_contrast)

    match_idx <- which(vapply(available_contrasts, function(x) { # KIT-064 (roar BUG-23): type-stable on an empty list
      gsub("[^A-Za-z0-9]", "", x) == clean_target
    }, logical(1)))

    if (length(match_idx) > 0) {
      comparison_to_search <- available_contrasts[match_idx[1]]
      logger::log_info(sprintf("   Glimma: Found fuzzy match: %s", comparison_to_search))
      contrast_data <- da_proteins_long |> dplyr::filter(comparison == comparison_to_search)
    }
  }

  if (nrow(contrast_data) == 0) {
    # Try prefix match
    potential_prefix <- stringr::str_extract(selected_contrast, "^[^=]+")
    if (is.na(potential_prefix)) potential_prefix <- stringr::str_extract(selected_contrast, "^[^-]+")

    if (!is.na(potential_prefix)) {
       match_idx <- grepl(potential_prefix, da_proteins_long$comparison, fixed = TRUE)
       if (any(match_idx)) {
         comparison_to_search <- da_proteins_long$comparison[which(match_idx)[1]]
         contrast_data <- da_proteins_long |> dplyr::filter(comparison == comparison_to_search)
         logger::log_info(sprintf("   Glimma: Found prefix match: %s", comparison_to_search))
       }
    }
  }

  if (nrow(contrast_data) == 0 && length(available_contrasts) > 0) {
    # Final fallback: just use the first available contrast
    first_contrast <- available_contrasts[1]
    logger::log_warn(sprintf("   Glimma: No data found for contrast %s. Falling back to first available: %s", selected_contrast, first_contrast))
    contrast_data <- da_proteins_long |> dplyr::filter(comparison == first_contrast)
    comparison_to_search <- first_contrast
  }

  if (nrow(contrast_data) == 0) {
    logger::log_warn(sprintf("   No data found for contrast %s or any matching variants", selected_contrast))
    return(NULL)
  }

  # Dynamically identify ID column if not already found
  if (!(args_row_id %in% names(da_proteins_long))) {
    potential_ids <- c("Protein.Ids", "Protein.ID", "Entry", "uniprot_acc", "sites_id")
    found_id <- names(da_proteins_long)[names(da_proteins_long) %in% potential_ids][1]

    if (!is.na(found_id)) {
      args_row_id <- found_id
    } else {
      args_row_id <- names(da_proteins_long)[1]
    }
  }

  # Prepare annotation data
  plot_data <- contrast_data |>
    dplyr::mutate(
      best_uniprot_acc = purrr::map_chr(as.character(.data[[args_row_id]]), \(x) {
        # Robustly handle FASTA/UniProt/NCBI headers
        # Remove common prefix like '>'
        x_cln <- gsub("^>", "", x)

        # Support both | and : as delimiters
        parts <- unlist(strsplit(x_cln, "\\||:"))

        if (length(parts) > 1) {
          # Handle sp|acc|name, tr|acc|name, lcl|acc
          if (trimws(parts[1]) %in% c("sp", "tr", "lcl")) {
             return(trimws(parts[2]))
          }
          # Handle common case where ID is just the first part
          return(trimws(parts[1]))
        }
        return(trimws(x_cln))
      }),
      best_uniprot_acc_base = gsub("-\\d+$", "", best_uniprot_acc)
    )


  # Merge UniProt annotations if available
  if (!is.null(uniprot_tbl)) {
    id_col_uniprot <- intersect(c("Entry", "UNIPROTKB", "Protein.Ids"), names(uniprot_tbl))[1]
    gene_col_uniprot <- intersect(c("gene_names", "GENENAME", "Gene.Name", "GeneName"), names(uniprot_tbl))[1]

    if (!is.na(id_col_uniprot) && !is.na(gene_col_uniprot)) {
      mapping_df <- uniprot_tbl |>
        dplyr::select(all_of(c(id_col_uniprot, gene_col_uniprot))) |>
        dplyr::rename(Entry = !!sym(id_col_uniprot), GeneSymbol = !!sym(gene_col_uniprot)) |>
        dplyr::mutate(GeneSymbol = stringr::str_extract(GeneSymbol, "^[^ ;:]+")) |>
        dplyr::distinct(Entry, .keep_all = TRUE)

      plot_data <- plot_data |>
        dplyr::left_join(mapping_df, by = c("best_uniprot_acc_base" = "Entry")) |>
        dplyr::mutate(
          gene_name = dplyr::coalesce(GeneSymbol, best_uniprot_acc)
        )
    } else {
      plot_data$gene_name <- plot_data$best_uniprot_acc
    }
  } else {
    plot_data$gene_name <- plot_data$best_uniprot_acc
  }

  # Prepare plotting metrics
  # Handle zero FDR to avoid Inf values in -log10
  plot_data <- plot_data |>
    dplyr::mutate(
      FDR = as.numeric(!!sym(fdr_column)),
      # Avoid having zero FDR which leads to Inf in -log10
      FDR = ifelse(FDR == 0, min(FDR[FDR > 0], na.rm = TRUE) * 0.1, FDR),
      # KIT-333 (VAL-820): the height is -log10 of the raw p-value; Status below stays with the adjusted value
      negLog10FDR = if (raw_p_value_column %in% names(plot_data)) {
        volcanoRawPHeight(as.numeric(!!sym(raw_p_value_column)))
      } else {
        -log10(FDR)
      },
      logFC = as.numeric(!!sym(log2fc_column)),
      # KIT-220 (VAL-191 (6)): the user's q and fold-change cutoff, the lipidomics and metabolomics rule (it was
      # |log2FC| >= 1 whatever cutoff was set).
      Status = dplyr::case_when(
        FDR < as.double(da_q_val_thresh) & abs(logFC) >= as.double(lfc_thresh) & logFC > 0 ~ 1,
        FDR < as.double(da_q_val_thresh) & abs(logFC) >= as.double(lfc_thresh) & logFC < 0 ~ -1,
        TRUE ~ 0
      )
    )

  # Quantitative identity is the declared key; accessions remain annotations.
  plot_data <- plot_data |>
    dplyr::filter(!is.infinite(negLog10FDR), !is.na(negLog10FDR), !is.na(FDR), !is.na(logFC)) |>
    dplyr::filter(!is.na(.data[[args_row_id]]), .data[[args_row_id]] != "") |>
    dplyr::distinct(.data[[args_row_id]], .keep_all = TRUE)


  if (nrow(plot_data) == 0) {
    logger::log_warn("   Skipping glimmaXY - no valid rows after removing Inf/NA and duplicates")
    return(NULL)
  }

  # Prepare Counts Matrix with GUID rownames (to avoid tibble rownames crash and duplicates)
  counts_mat <- NULL
  groups_vec <- NULL
  sample_colours <- NULL
  if (!is.null(da_results_list$theObject)) {
    # CRITICAL FIX: Use check.names = FALSE to prevent sample name mangling (e.g. replacing spaces with dots)
    counts_df <- as.data.frame(da_results_list$theObject@protein_quant_table, check.names = FALSE)

    if (args_row_id %in% names(counts_df)) {
      # 1. Ensure exact match between plot_data and counts_df
      common_prots <- intersect(plot_data[[args_row_id]], counts_df[[args_row_id]])
      plot_data <- plot_data |> dplyr::filter(.data[[args_row_id]] %in% common_prots)

      counts_df <- counts_df |> dplyr::filter(!!sym(args_row_id) %in% common_prots)

      # 2. Ensure exact row order mapped to plot_data
      match_idx <- match(plot_data[[args_row_id]], counts_df[[args_row_id]])
      counts_df <- counts_df[match_idx, , drop = FALSE]

      # 3. Avoid tibble rownames crash by ensuring it's a data.frame and reset rownames first
      counts_df <- as.data.frame(counts_df, check.names = FALSE)
      rownames(counts_df) <- NULL
      counts_mat <- counts_df |> tibble::column_to_rownames(args_row_id) |> as.matrix()
      rm(counts_df)

      this_design <- omicsFigureDesign(da_results_list$theObject)
      sample_id_col <- da_results_list$theObject@sample_id
      group_id_col <- da_results_list$theObject@group_id

      # MATCHING SAMPLES FOR GROUPING
      if (group_id_col %in% names(this_design)) {
        common_samples <- intersect(trimws(tolower(colnames(counts_mat))),
                                    trimws(tolower(as.character(this_design[[sample_id_col]]))))

        if (length(common_samples) > 0) {
          # Use original case for the continuous mapping definition
          design_mapping <- data.frame(
            orig_name = as.character(this_design[[sample_id_col]]),
            norm_name = trimws(tolower(as.character(this_design[[sample_id_col]]))),
            group = as.character(this_design[[group_id_col]]),
            stringsAsFactors = FALSE
          ) |>
          dplyr::filter(norm_name %in% common_samples)

          # Match matrix columns to design exactly to prevent ordering issues
          mat_cols_norm <- trimws(tolower(colnames(counts_mat)))
          cols_to_keep <- colnames(counts_mat)[mat_cols_norm %in% design_mapping$norm_name]

          # Subset matrix to only those samples
          counts_mat <- counts_mat[, cols_to_keep, drop = FALSE]

          # Re-evaluate samples in matrix after subsetting
          samples_in_mat <- colnames(counts_mat)
          groups_vec <- sapply(samples_in_mat, function(s) {
            match_idx <- match(trimws(tolower(s)), design_mapping$norm_name)
            if (!is.na(match_idx)) return(design_mapping$group[match_idx])
            return("Unknown")
          })

          # CRITICAL: Glimma often expects a factor for groups to correctly partition the expression plot
          groups_vec <- factor(groups_vec)
          # each sample in its group's colour of every other figure, over the design's full list of groups
          full <- levels(this_design[[group_id_col]])
          sample_colours <- omicsSampleColours(if (length(full)) factor(as.character(groups_vec), levels = full) else groups_vec)

          logger::log_info(sprintf("   Glimma: Grouping expression plot by '%s' with %d samples", group_id_col, length(groups_vec)))
          logger::log_info(sprintf("   Glimma: Unique groups detected: %s", paste(unique(groups_vec), collapse = ", ")))
        } else {
          logger::log_warn("   Glimma: No common samples found (case-insensitive check failed)")
        }
      } else {
        logger::log_warn(sprintf("   Glimma: Group column '%s' not found in design matrix", group_id_col))
      }

      # Sync plot_data to available proteins in counts (defensive)
      # Coerce both to character for matching
      available_ids <- intersect(as.character(plot_data[[args_row_id]]), as.character(rownames(counts_mat)))
      plot_data <- plot_data |> dplyr::filter(as.character(.data[[args_row_id]]) %in% available_ids)
      counts_mat <- counts_mat[as.character(plot_data[[args_row_id]]), , drop = FALSE]

      logger::log_info(sprintf("   Glimma: Synchronized %d proteins with expression data", nrow(counts_mat)))
    }
  }

  # Build Clean Annotation Dataframe
  # Build only the annotation table actually passed to Glimma below.

  # 4. Prepare Final Data for Glimma
  # EXACT Pattern from PDI Working Workflow

  # Sanitize the annotation dataframe to prevent D3.js / DataTables crashing
  # 1. Drop math columns, keeping all possible identifier/annotation columns
  # 2. Rename columns to replace dots with underscores (DataTables interprets dots as nested JSON)
  # 3. Convert to character to drop unexpected factors/complex types
  # 4. Replace NAs with empty strings which JSON serializers handle safely
  clean_anno <- plot_data |>
    dplyr::select(-any_of(c("logFC", "FDR", "PValue", "negLog10FDR", "left_group", "right_group", "Status", "log2FC", "fdr_qvalue", "raw_pvalue"))) |>
    dplyr::rename_with(~ gsub("[\\. ]", "_", .)) |>
    dplyr::mutate(dplyr::across(everything(), as.character)) |>
    dplyr::mutate(dplyr::across(everything(), ~ ifelse(is.na(.), "", .))) |>
    as.data.frame()

  # Ensure Protein_Ids is first
  if ("Protein_Ids" %in% names(clean_anno)) {
    clean_anno <- clean_anno |> dplyr::relocate(Protein_Ids)
  }

  # KIT-345 (P17): each identifier appears once; the accession's helper copy goes, and a gene_name that only repeats the
  # accession (no gene name known) is left out. Display only: the plotted values are untouched.
  clean_anno <- clean_anno[, setdiff(names(clean_anno), "best_uniprot_acc_base"), drop = FALSE]
  clean_anno <- clean_anno[, !duplicated(as.list(clean_anno)), drop = FALSE]

  # Sync counts_mat rows to plot_data exactly
  if (!is.null(counts_mat)) {
    counts_mat <- counts_mat[as.character(plot_data[[args_row_id]]), , drop = FALSE]
  }

  logger::log_info(sprintf("   Glimma: Calling glimmaXY with %d proteins and %d samples",
                           nrow(plot_data), if (is.null(counts_mat)) 0 else ncol(counts_mat)))

  # 5. Call Glimma publicly (standardized pattern)
  # CRITICAL: status must be explicitly passed to highlight significant genes
  # 1 = Up, -1 = Down, 0 = Not Sig
  status_vec <- as.integer(plot_data$Status)

  logger::log_info(sprintf("   Glimma: Highlighting %d significant genes (%d up, %d down)",
                           sum(status_vec != 0), sum(status_vec == 1), sum(status_vec == -1)))

  widget <- Glimma::glimmaXY(
    x = plot_data$logFC,
    y = plot_data$negLog10FDR,
    xlab = "logFC",
    ylab = if (raw_p_value_column %in% names(plot_data)) "negLog10PValue" else "negLog10FDR",
    status = status_vec,
    counts = counts_mat,
    groups = groups_vec,
    sample.cols = sample_colours,
    transform.counts = "none",
    anno = clean_anno,
    status.cols = omicsGlimmaStatusColours(),
    main = paste("Interactive Volcano Plot:", daComparisonTitle(comparison_to_search,
      daComparisonExpression(da_results_list$contrasts, comparison_to_search) %||%
        daComparisonExpression(contrast_data, comparison_to_search)))
  )

  # CRITICAL: Inject CSS fix to re-unify the split DataTables layout
  # This ensures column widths are synchronized under a single scrollbar
  # Using htmlwidgets::prependContent allows this to work in Shiny and standalone
  css_fix <- "<style> .dataTables_wrapper { overflow-x: auto !important; } .dataTables_scroll { display: table !important; width: auto !important; min-width: 100% !important; } .dataTables_scrollHead, .dataTables_scrollBody, .dataTables_scrollHeadInner, .dataTables_scrollHeadInner > table, .dataTables_scrollBody > table { display: contents !important; } .dataTables_scrollBody thead { display: none !important; } .dataTable th, .dataTable td { white-space: nowrap !important; } </style>"
  widget <- htmlwidgets::prependContent(widget, htmltools::HTML(css_fix))
  widget <- deferProtGlimmaTableRows(widget)

  logger::log_info("--- Exiting generateProtDAVolcanoPlotGlimma ---")
  return(widget)
}

#' Defer creation of off-page Glimma table rows without changing its data.
#' @param widget Existing Glimma widget, including its complete counts and annotations.
#' @return Widget with a per-table rendering option; global defaults are unchanged.
#' @noRd
deferProtGlimmaTableRows <- function(widget) {
  # Glimma appends the table synchronously, then initializes DataTables in jQuery
  # ready. This hook runs between those operations; DataTables reads the attribute.
  htmlwidgets::onRender(widget, "function(el) {
    var tables = el.querySelectorAll('.controlContainer table');
    for (var i = 0; i < tables.length; i++) {
      tables[i].setAttribute('data-defer-render', 'true');
    }
  }")
}
