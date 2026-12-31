# outputDaResultsAllContrasts
# ----------------------------------------------------------------------------
#' @export
setMethod(
  f = "outputDaResultsAllContrasts",
  signature = "ProteinQuantitativeData",
  definition = function(theObject,
                        da_results_list_all_contrasts = NULL,
                        uniprot_tbl = NULL,
                        da_output_dir = NULL,
                        publication_graphs_dir = NULL,
                        file_prefix = "da_proteins",
                        args_row_id = NULL,
                        gene_names_column = "gene_names",
                        uniprot_id_column = "Entry") {
    message(sprintf("   outputDaResultsAllContrasts: da_output_dir = %s", da_output_dir))
    message(sprintf("   outputDaResultsAllContrasts: file_prefix = %s", file_prefix))

    # Extract parameters from S4 object with fallbacks
    uniprot_tbl <- checkParamsObjectFunctionSimplify(theObject, "uniprot_tbl", uniprot_tbl)
    da_output_dir <- checkParamsObjectFunctionSimplify(theObject, "da_output_dir", da_output_dir)
    publication_graphs_dir <- checkParamsObjectFunctionSimplify(theObject, "publication_graphs_dir", publication_graphs_dir)
    args_row_id <- checkParamsObjectFunctionSimplify(theObject, "args_row_id", args_row_id)
    gene_names_column <- checkParamsObjectFunctionSimplify(theObject, "gene_names_column", gene_names_column)
    uniprot_id_column <- checkParamsObjectFunctionSimplify(theObject, "uniprot_id_column", uniprot_id_column)
 
    # CRITICAL FIX: Normalize paths for Windows (fixes C:// double slash issue)
    # Only normalize if the path is not NULL and doesn't already exist
    if (!is.null(da_output_dir)) {
      # Use normalizePath with mustWork=FALSE to handle non-existent dirs
      da_output_dir <- gsub("//+", "/", da_output_dir) # Remove double slashes first
      da_output_dir <- normalizePath(da_output_dir, winslash = "/", mustWork = FALSE)
      message(sprintf("   outputDaResultsAllContrasts: Normalized da_output_dir = %s", da_output_dir))
    }

    if (!is.null(publication_graphs_dir)) {
      publication_graphs_dir <- gsub("//+", "/", publication_graphs_dir) # Remove double slashes first
      publication_graphs_dir <- normalizePath(publication_graphs_dir, winslash = "/", mustWork = FALSE)
      message(sprintf("   outputDaResultsAllContrasts: Normalized publication_graphs_dir = %s", publication_graphs_dir))
    }

    # Ensure output directory exists (CRITICAL FIX!)
    if (!dir.exists(da_output_dir)) {
      dir.create(da_output_dir, recursive = TRUE, showWarnings = FALSE)
      message(sprintf("   outputDaResultsAllContrasts: Created output directory: %s", da_output_dir))
    }

    message(sprintf("   outputDaResultsAllContrasts: Processing %d contrasts", length(da_results_list_all_contrasts)))

    # KIT-325 (VAL-714): the default deciding column comes from the results (as for the scripted output pair); results that
    # record no method were decided by Storey's q-value. The app passes the column explicitly.
    results_default_column <- daSignificanceColumn(daResultsSignificanceMethod(
      if (length(da_results_list_all_contrasts)) da_results_list_all_contrasts[[1L]] else NULL))

    # Write results for each contrast with UNIQUE filenames
    for (contrast_name in names(da_results_list_all_contrasts)) {
      message(sprintf("   outputDaResultsAllContrasts: Writing files for contrast: %s", contrast_name))

      contrast_result <- da_results_list_all_contrasts[[contrast_name]]
      contrast_result <- readDIAContrastOutput(contrast_result)

      if (!is.null(contrast_result$da_proteins_long)) {
        # G1-14: the values before normalisation, under their own name (the app passes them; a script gets no columns)
        labelled <- labelProtDaBeforeColumns(contrast_result$da_proteins_long,
          theObject@args$outputDaResultsAllContrasts$before_normalisation, args_row_id)
        contrast_result$da_proteins_long <- labelled$table
        if (!is.null(labelled$reason)) message(paste("   outputDaResultsAllContrasts:", labelled$reason))
        # G1-26: said beside the q-value column when Storey's q-value could not be calculated
        if (length(contrast_result$qvalue_warnings))
          contrast_result$da_proteins_long <- daPlaceQvalueNote(contrast_result$da_proteins_long, DA_QVALUE_NOTE)

        # Clean contrast name for safe filename
        safe_contrast_name <- gsub("[^A-Za-z0-9_-]", "_", contrast_name)

        # Create annotated version (FIXED: proper conditional logic)
        da_proteins_long_annot <- contrast_result$da_proteins_long |>
          mutate(uniprot_acc_cleaned = str_split(!!sym(args_row_id), "-") |>
            purrr::map_chr(1))

        # Add UniProt annotations if available
        if (!is.null(uniprot_tbl) && nrow(uniprot_tbl) > 0) {
          # KIT-208 (VAL-147 (2)): a column both tables carry keeps the annotation's bare name and the DA table's
          # copy is suffixed `.input` (with dplyr's default suffixes neither was `gene_names`, so every gene name was
          # blank). `gene_names` takes the annotation's value, and the identifier table's where the annotation has none.
          da_proteins_long_annot <- da_proteins_long_annot |>
            left_join(uniprot_tbl, by = join_by(uniprot_acc_cleaned == !!sym(uniprot_id_column)),
              suffix = c(".input", "")) |>
            dplyr::select(-uniprot_acc_cleaned)
          if (all(c("gene_names", "gene_names.input") %in% names(da_proteins_long_annot))) {
            da_proteins_long_annot <- da_proteins_long_annot |>
              mutate(gene_names = dplyr::if_else(is.na(.data$gene_names) | .data$gene_names == "",
                as.character(.data$gene_names.input), as.character(.data$gene_names))) |>
              dplyr::select(-"gene_names.input")
          }
        } else {
          da_proteins_long_annot <- da_proteins_long_annot |>
            dplyr::select(-uniprot_acc_cleaned)
        }

        # Add gene_name column with proper conditional logic
        if ("gene_names" %in% names(da_proteins_long_annot)) {
          da_proteins_long_annot <- da_proteins_long_annot |>
            mutate(gene_name = purrr::map_chr(gene_names, \(x){
              tryCatch(
                {
                  if (is.na(x) || is.null(x) || x == "") {
                    ""
                  } else {
                    split_result <- str_split(x, " |:")[[1]]
                    if (length(split_result) > 0) split_result[1] else ""
                  }
                },
                error = function(e) ""
              )
            }))
        } else if (gene_names_column %in% names(da_proteins_long_annot)) {
          da_proteins_long_annot <- da_proteins_long_annot |>
            mutate(gene_name = purrr::map_chr(.data[[gene_names_column]], \(x){
              tryCatch(
                {
                  if (is.na(x) || is.null(x) || x == "") {
                    ""
                  } else {
                    split_result <- str_split(x, " |:")[[1]]
                    if (length(split_result) > 0) split_result[1] else ""
                  }
                },
                error = function(e) ""
              )
            }))
        } else {
          da_proteins_long_annot <- da_proteins_long_annot |>
            mutate(gene_name = "")
        }

        # Relocate gene_name column
        da_proteins_long_annot <- da_proteins_long_annot |>
          relocate(gene_name, .after = !!sym(args_row_id))

        # CRITICAL FIX: Use contrast-specific filename!
        contrast_filename <- paste0(file_prefix, "_", safe_contrast_name, "_long_annot.tsv")
        output_path <- file.path(da_output_dir, contrast_filename)

        message(sprintf("   outputDaResultsAllContrasts: Writing %s", output_path))

        # Write the file
        vroom::vroom_write(da_proteins_long_annot, output_path)

        # Verify file was written
        if (file.exists(output_path)) {
          file_size <- file.size(output_path)
          message(sprintf(
            "   outputDaResultsAllContrasts: SUCCESS - File written: %s (%d bytes)",
            contrast_filename, file_size
          ))
        } else {
          message(sprintf("   outputDaResultsAllContrasts: ERROR - File NOT written: %s", output_path))
        }

        # Also write Excel version
        excel_filename <- paste0(file_prefix, "_", safe_contrast_name, "_long_annot.xlsx")
        excel_path <- file.path(da_output_dir, excel_filename)
        writexl::write_xlsx(da_proteins_long_annot, excel_path)

        message(sprintf("   outputDaResultsAllContrasts: Also wrote Excel: %s", excel_filename))

        # [OK] NEW: Generate volcano plot for this contrast
        message(sprintf("   outputDaResultsAllContrasts: Generating volcano plot for contrast: %s", contrast_name))

        # Extract parameters - try direct access first, then use checkParams
        da_q_val_thresh <- if (!is.null(theObject@args$outputDaResultsAllContrasts$da_q_val_thresh)) {
          theObject@args$outputDaResultsAllContrasts$da_q_val_thresh
        } else {
          checkParamsObjectFunctionSimplify(theObject, "da_q_val_thresh", 0.05)
        }

        fdr_column <- if (!is.null(theObject@args$outputDaResultsAllContrasts$fdr_column)) {
          theObject@args$outputDaResultsAllContrasts$fdr_column
        } else {
          checkParamsObjectFunctionSimplify(theObject, "fdr_column", results_default_column)
        }

        log2fc_column <- if (!is.null(theObject@args$outputDaResultsAllContrasts$log2fc_column)) {
          theObject@args$outputDaResultsAllContrasts$log2fc_column
        } else {
          checkParamsObjectFunctionSimplify(theObject, "log2fc_column", "log2FC")
        }

        # Prepare data for volcano plot (same logic as in differentialAbundanceAnalysisHelper)
        volcano_data <- contrast_result$da_proteins_long |>
          mutate(lqm = -log10(!!sym(fdr_column))) |>
          dplyr::mutate(label = case_when(
            !!sym(fdr_column) < da_q_val_thresh ~ "Significant",
            TRUE ~ "Not sig."
          )) |>
          dplyr::mutate(colour = case_when(
            !!sym(fdr_column) < da_q_val_thresh ~ "purple",
            TRUE ~ "black"
          )) |>
          dplyr::mutate(colour = factor(colour, levels = c("black", "purple")))

        # Generate the volcano plot
        volcano_plot <- plotProtVolcanoAtPValue(volcano_data, daComparisonTitle(contrast_name,
          daComparisonExpression(contrast_result$da_proteins_long, contrast_name)), log_fc_column = log2fc_column,
          fdr_column = fdr_column, q_val_thresh = da_q_val_thresh)
        volcano_plot <- omicsFitFigureTitle(volcano_plot, 7, 7)

        # Create Volcano_Plots directory if it doesn't exist
        volcano_dir <- file.path(publication_graphs_dir, "Volcano_Plots")
        if (!dir.exists(volcano_dir)) {
          dir.create(volcano_dir, recursive = TRUE, showWarnings = FALSE)
          message(sprintf("   outputDaResultsAllContrasts: Created volcano plots directory: %s", volcano_dir))
        }

        # Save volcano plot with contrast-specific filename
        volcano_png_path <- file.path(volcano_dir, paste0(safe_contrast_name, ".png"))
        volcano_pdf_path <- file.path(volcano_dir, paste0(safe_contrast_name, ".pdf"))

        # Save as PNG
        tryCatch(
          {
            saveFigureFile(volcano_png_path, volcano_plot, width = 7, height = 7, dpi = 300)
            message(sprintf("   outputDaResultsAllContrasts: Saved volcano plot PNG: %s", basename(volcano_png_path)))
          },
          error = function(e) {
            message(sprintf("   outputDaResultsAllContrasts: ERROR saving PNG: %s", e$message))
          }
        )

        # Save as PDF
        tryCatch(
          {
            saveFigureFile(volcano_pdf_path, volcano_plot, width = 7, height = 7)
            message(sprintf("   outputDaResultsAllContrasts: Saved volcano plot PDF: %s", basename(volcano_pdf_path)))
          },
          error = function(e) {
            message(sprintf("   outputDaResultsAllContrasts: ERROR saving PDF: %s", e$message))
          }
        )
      }
    }

    # [OK] NEW: Generate combined multi-page PDF with all volcano plots
    message("   outputDaResultsAllContrasts: Creating combined volcano plots PDF...")

    volcano_dir <- file.path(publication_graphs_dir, "Volcano_Plots")
    combined_pdf_path <- file.path(volcano_dir, "all_volcano_plots_combined.pdf")

    tryCatch(
      {
        # Re-extract parameters for combined PDF generation (in case they were modified)
        da_q_val_thresh <- if (!is.null(theObject@args$outputDaResultsAllContrasts$da_q_val_thresh)) {
          theObject@args$outputDaResultsAllContrasts$da_q_val_thresh
        } else {
          0.05
        }

        fdr_column <- if (!is.null(theObject@args$outputDaResultsAllContrasts$fdr_column)) {
          theObject@args$outputDaResultsAllContrasts$fdr_column
        } else {
          results_default_column
        }

        log2fc_column <- if (!is.null(theObject@args$outputDaResultsAllContrasts$log2fc_column)) {
          theObject@args$outputDaResultsAllContrasts$log2fc_column
        } else {
          "log2FC"
        }

        # Collect all volcano plots
        all_volcano_plots <- list()
        compared <- list() # each comparison's name and groups, for the count figure's labels

        for (contrast_name in names(da_results_list_all_contrasts)) {
          contrast_result <- da_results_list_all_contrasts[[contrast_name]]
          columns <- if (identical(contrast_result$schema, "dia.contrast_reference.v1"))
            intersect(unique(c("comparison", "log2FC", "fdr_qvalue", fdr_column, "raw_pvalue", "gene_names", "gene_name",
              "numerator", "denominator")), contrast_result$columns) else NULL
          contrast_result <- readDIAContrastOutput(contrast_result, "da_proteins_long", columns)

          if (!is.null(contrast_result$da_proteins_long)) {
            compared[[contrast_name]] <- unique(as.data.frame(contrast_result$da_proteins_long)[intersect(
              c("comparison", "numerator", "denominator"), names(contrast_result$da_proteins_long))])
            # Recreate the volcano plot
            volcano_data <- contrast_result$da_proteins_long |>
              mutate(lqm = -log10(!!sym(fdr_column))) |>
              dplyr::mutate(label = case_when(
                !!sym(fdr_column) < da_q_val_thresh ~ "Significant",
                TRUE ~ "Not sig."
              )) |>
              dplyr::mutate(colour = case_when(
                !!sym(fdr_column) < da_q_val_thresh ~ "purple",
                TRUE ~ "black"
              )) |>
              dplyr::mutate(colour = factor(colour, levels = c("black", "purple")))

            volcano_plot <- plotProtVolcanoAtPValue(volcano_data, daComparisonTitle(contrast_name,
          daComparisonExpression(contrast_result$da_proteins_long, contrast_name)), log_fc_column = log2fc_column,
          fdr_column = fdr_column, q_val_thresh = da_q_val_thresh)
            volcano_plot <- omicsFitFigureTitle(volcano_plot, 7, 7)

            all_volcano_plots[[contrast_name]] <- volcano_plot
          }
        }

        # Generate multi-page PDF
        if (length(all_volcano_plots) > 0) {
          openFigurePdf(combined_pdf_path, width = 7, height = 7, onefile = TRUE)
          tryCatch(purrr::walk(all_volcano_plots, print), finally = invisible(dev.off())) # KIT-064 (roar BUG-22)
          message(sprintf(
            "   outputDaResultsAllContrasts: Created combined PDF with %d volcano plots: %s",
            length(all_volcano_plots), basename(combined_pdf_path)
          ))
        }
      },
      error = function(e) {
        message(sprintf("   outputDaResultsAllContrasts: ERROR creating combined PDF: %s", e$message))
      }
    )

    # ============================================================================
    # NEW: Aggregate and save Num Sig DE Molecules from all contrasts
    # ============================================================================
    message("   outputDaResultsAllContrasts: Processing NumSigDaMolecules figures...")

    tryCatch(
      {
        # Create NumSigDaMolecules directory
        numsigde_dir <- file.path(publication_graphs_dir, "NumSigDaMolecules")
        if (!dir.exists(numsigde_dir)) {
          dir.create(numsigde_dir, recursive = TRUE, showWarnings = TRUE)
          if (!dir.exists(numsigde_dir)) {
            stop("Failed to create NumSigDaMolecules directory: ", numsigde_dir)
          }
          message(sprintf("   outputDaResultsAllContrasts: Created NumSigDaMolecules directory: %s", numsigde_dir))
        }

        # Collect num_sig_da_molecules tables from all contrasts
        all_numsig_tables <- list()

        for (contrast_name in names(da_results_list_all_contrasts)) {
          contrast_result <- da_results_list_all_contrasts[[contrast_name]]
          contrast_result <- readDIAContrastOutput(contrast_result, "num_sig_da_molecules_first_go")

          # Check for num_sig_da_molecules_first_go in the result
          if (!is.null(contrast_result$num_sig_da_molecules_first_go)) {
            numsig_data <- contrast_result$num_sig_da_molecules_first_go

            # Extract the table component
            if (!is.null(numsig_data$table)) {
              all_numsig_tables[[contrast_name]] <- numsig_data$table
              message(sprintf("   outputDaResultsAllContrasts: Found NumSigDE table for contrast: %s", contrast_name))
            }
          }
        }

        # If we have any tables, aggregate and save them
        if (length(all_numsig_tables) > 0) {
          # Combine all tables
          combined_numsig_table <- dplyr::bind_rows(all_numsig_tables)
          # KIT-220 (VAL-191 (2)): the table states the threshold it was counted at, as the lipidomics and
          # metabolomics tables do (the run's threshold, which the publication is given).
          combined_numsig_table$q_threshold <- as.double(if (!is.null(theObject@args$outputDaResultsAllContrasts$da_q_val_thresh)) {
            theObject@args$outputDaResultsAllContrasts$da_q_val_thresh
          } else {
            checkParamsObjectFunctionSimplify(theObject, "da_q_val_thresh", 0.05)
          })

          # KIT-325 (VAL-714): the table states which method decided (plain words; draft wording for the owner)
          combined_numsig_table$significance_method <- daSignificanceLabel(daSignificanceMethodOfColumn(
            theObject@args$outputDaResultsAllContrasts$fdr_column %||% results_default_column))

          # Write the combined table
          table_path <- file.path(numsigde_dir, paste0(file_prefix, "_num_sig_da_molecules.tab"))
          vroom::vroom_write(combined_numsig_table, table_path)
          message(sprintf("   outputDaResultsAllContrasts: Wrote NumSigDE table: %s", basename(table_path)))

          # Also write as Excel
          excel_path <- file.path(numsigde_dir, paste0(file_prefix, "_num_sig_da_molecules.xlsx"))
          writexl::write_xlsx(combined_numsig_table, excel_path)
          message(sprintf("   outputDaResultsAllContrasts: Wrote NumSigDE Excel: %s", basename(excel_path)))

          # Generate combined barplot from the aggregated data
          # Filter to only significant results (KIT-204: not "Not tested" either)
          sig_only <- combined_numsig_table |>
            dplyr::filter(!status %in% c("Not significant", "Not tested"))

          if (nrow(sig_only) > 0) {
            num_sig_de_barplot <- sig_only |>
              ggplot2::ggplot(ggplot2::aes(x = status, y = counts)) +
              ggplot2::geom_bar(stat = "identity", fill = "steelblue") +
              ggplot2::geom_text(stat = "identity", ggplot2::aes(label = counts), vjust = -0.5) +
              ggplot2::theme_bw() +
              ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
              ggplot2::labs(
                title = "Number of Significant Differentially Abundant Molecules",
                x = "Direction",
                y = "Count"
              )

            # Add faceting if we have comparison column
            if ("comparison" %in% names(sig_only)) {
              num_sig_de_barplot <- num_sig_de_barplot +
                ggplot2::facet_wrap(~comparison, scales = "free_x",
                  labeller = ggplot2::as_labeller(daComparisonLabeller(
                    if (exists("compared", inherits = FALSE)) dplyr::bind_rows(compared))))
            }

            # Calculate appropriate width based on number of comparisons
            num_comparisons <- length(unique(sig_only$comparison))
            plot_width <- max(7, (num_comparisons + 2) * 7 / 6)

            # Save as PNG
            png_path <- file.path(numsigde_dir, paste0(file_prefix, "_num_sig_da_molecules.png"))
            saveFigureFile(png_path, num_sig_de_barplot, width = plot_width, height = 6, dpi = 300)
            message(sprintf("   outputDaResultsAllContrasts: Saved NumSigDE barplot PNG: %s", basename(png_path)))

            # Save as PDF
            pdf_path <- file.path(numsigde_dir, paste0(file_prefix, "_num_sig_da_molecules.pdf"))
            saveFigureFile(pdf_path, num_sig_de_barplot, width = plot_width, height = 6)
            message(sprintf("   outputDaResultsAllContrasts: Saved NumSigDE barplot PDF: %s", basename(pdf_path)))
          } else {
            message("   outputDaResultsAllContrasts: No significant DE molecules found - skipping barplot")
          }
        } else {
          message("   outputDaResultsAllContrasts: No NumSigDE data found in contrast results - skipping")
        }
      },
      error = function(e) {
        message(sprintf("   outputDaResultsAllContrasts: ERROR processing NumSigDaMolecules: %s", e$message))
      }
    )

    return(TRUE)
  }
)
