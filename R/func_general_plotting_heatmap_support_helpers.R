# ----------------------------------------------------------------------------
# getSamplesCorrelationHeatMap
# ----------------------------------------------------------------------------
#' getSamplesCorrelationHeatMap
#' @description get the
#' @param correlation_matrix Output from the `getSamplesCorrelationMatrix` function
#' @param metadata_tbl This is the table containing sample ID and other columns containing clinical variables / metadata
#' @param is_HEK_column A logical column in the metadata table that indicates if the sample is a HEK sample
#' @param metadata_column_selected A list of column names in string selected from the metadata tbl
#' @param metadata_column_labels A list of column names in string to rename each of the columns selected in the param `metadata_column_selected`
#' @param sample_id_column A string describing the column name of the sample ID column
#' @export
#' @param colour_rules,columns_to_exclude,use_raster,raster_device,heatmap_legend_param,heatmap_width,heatmap_height Runtime inputs used by this function; see the usage section for accepted values.
getSamplesCorrelationHeatMap <- function(
  correlation_matrix,
  metadata_tbl,
  is_HEK_column = is_HEK,
  metadata_column_labels,
  metadata_column_selected,
  colour_rules,
  columns_to_exclude,
  sample_id_column = Run,
  use_raster = TRUE,
  raster_device = "CairoPDF",
  heatmap_legend_param = list(title = "Correlation"),
  heatmap_width = ncol(correlation_matrix) * unit(0.05, "cm"),
  heatmap_height = nrow(correlation_matrix) * unit(0.05, "cm")
) {
  requireOptionalPackage("ComplexHeatmap", "sample correlation heatmaps")
  names(metadata_column_labels) <- metadata_column_selected

  without_hek_samples <- metadata_tbl |>
    dplyr::filter({{ is_HEK_column }} == FALSE) |>
    pull({{ sample_id_column }})

  correlation_samples_to_use <- intersect(colnames(correlation_matrix), without_hek_samples) |> sort()

  cln_meatadata_orig_col_name <- metadata_tbl |>
    dplyr::filter({{ is_HEK_column }} == FALSE) |>
    dplyr::filter({{ sample_id_column }} %in% correlation_samples_to_use) |>
    arrange({{ sample_id_column }}) |>
    column_to_rownames(as_name(enquo(sample_id_column))) |>
    dplyr::select(all_of(setdiff(metadata_column_selected, columns_to_exclude)))

  columns_to_use <- setdiff(names(colour_rules), metadata_column_labels[columns_to_exclude])
  colour_rules_filt <- colour_rules[columns_to_use]

  print("Add column annotation")
  cln_meatadata_tbl <- cln_meatadata_orig_col_name
  colnames(cln_meatadata_tbl) <- metadata_column_labels[colnames(cln_meatadata_orig_col_name)]

  top_annotation <- ComplexHeatmap::HeatmapAnnotation(
    df = cln_meatadata_tbl |>
      dplyr::select(-any_of(metadata_column_labels[columns_to_exclude])),
    col = colour_rules_filt,
    show_legend = FALSE
  )

  print("Add row annotation")
  row_ha <- ComplexHeatmap::rowAnnotation(
    df = cln_meatadata_tbl |>
      dplyr::select(-any_of(metadata_column_labels[columns_to_exclude])),
    col = colour_rules_filt,
    show_legend = FALSE
  )

  output_heatmap <- ComplexHeatmap::Heatmap(correlation_matrix[correlation_samples_to_use, correlation_samples_to_use],
    name = "Correlation",
    left_annotation = row_ha,
    top_annotation = top_annotation,
    show_row_names = FALSE,
    show_column_names = FALSE,
    use_raster = use_raster,
    raster_device = raster_device,
    row_title_gp = gpar(fontsize = 13.2),
    column_title_gp = gpar(fontsize = 13.2),
    row_names_gp = gpar(fontsize = 12, fontfamily = "sans"),
    column_names_gp = gpar(fontsize = 12),
    heatmap_legend_param = heatmap_legend_param,
    heatmap_height = heatmap_height,
    heatmap_width = heatmap_width
  )

  output_legends <- purrr::map2(
    colour_rules_filt,
    names(colour_rules_filt),
    \(rule, title) {
      ComplexHeatmap::Legend(
        labels = names(rule), title = title,
        legend_gp = gpar(fill = rule)
      )
    }
  )

  # output_legends <- packLegend(list = list_of_legends)

  return(list(
    heatmap = output_heatmap,
    legend = output_legends
  ))
}

# ----------------------------------------------------------------------------
# getProteinsHeatMap
# ----------------------------------------------------------------------------
#' @title get protein intensity heatmap
#' @description Generates a heatmap of protein intensities
#' @export
#' @param protein_matrix,metadata_tbl,is_HEK_column,metadata_column_selected,metadata_column_labels,colour_rules,columns_to_exclude,core_utilisation_samples,sort_by_sample_id,sample_id_column,use_raster,raster_device,heatmap_legend_param Runtime inputs used by this function; see the usage section for accepted values.
getProteinsHeatMap <- function(
  protein_matrix,
  metadata_tbl,
  is_HEK_column = is_HEK,
  metadata_column_selected,
  metadata_column_labels
  # , categorical_columns
  # , continous_scale_columns
  # , ms_machine_column
  , colour_rules,
  columns_to_exclude,
  core_utilisation_samples = TRUE,
  sort_by_sample_id = TRUE,
  sample_id_column = Run,
  use_raster = TRUE,
  raster_device = "CairoTIFF",
  heatmap_legend_param = list(title = "Intensity")
) {
  requireOptionalPackage("ComplexHeatmap", "protein heatmaps")
  metadata_column_labels_copy <- metadata_column_labels
  names(metadata_column_labels_copy) <- metadata_column_selected

  print("Without HEK samples")
  without_hek_samples <- metadata_tbl |>
    dplyr::filter({{ is_HEK_column }} == FALSE) |>
    pull({{ sample_id_column }})

  samples_to_use <- intersect(colnames(protein_matrix), without_hek_samples)

  if (sort_by_sample_id == TRUE) {
    samples_to_use <- samples_to_use |>
      sort()
  }

  cln_meatadata_tbl_orig_col_names <- metadata_tbl |>
    dplyr::filter({{ is_HEK_column }} == FALSE) |>
    dplyr::filter({{ sample_id_column }} %in% samples_to_use) |>
    arrange({{ sample_id_column }}) |>
    dplyr::select({{ sample_id_column }}, all_of(setdiff(metadata_column_selected, columns_to_exclude))) |>
    distinct() |>
    column_to_rownames(as_label(enquo(sample_id_column)))

  print("Add column annotation")
  cln_meatadata_tbl <- cln_meatadata_tbl_orig_col_names[
    samples_to_use,
    setdiff(metadata_column_selected, columns_to_exclude)
  ]
  colnames(cln_meatadata_tbl) <- metadata_column_labels_copy[setdiff(metadata_column_selected, columns_to_exclude)]
  colour_rules_filt <- colour_rules[metadata_column_labels_copy[setdiff(metadata_column_selected, columns_to_exclude)]]

  # print(colour_rules)
  # print(metadata_column_labels_copy[setdiff(metadata_column_selected, columns_to_exclude)] )
  # print(colour_rules)
  # print(colour_rules_filt)

  # print(colour_rules_filt)

  print("Set top located annotation")
  top_annotation <- ComplexHeatmap::HeatmapAnnotation(
    df = cln_meatadata_tbl,
    col = colour_rules_filt,
    show_legend = FALSE,
    annotation_name_side = "left"
  )

  print("Print Heatmap")

  # Retained in the public signature for compatibility; ComplexHeatmap has no
  # equivalent per-call core-utilisation argument.
  heatmap <- ComplexHeatmap::Heatmap(protein_matrix[, samples_to_use],
    name = "Intensity",
    top_annotation = top_annotation,
    show_row_names = FALSE,
    show_column_names = FALSE,
    use_raster = use_raster,
    raster_device = raster_device,
    row_title_gp = gpar(fontsize = 13.2),
    column_title_gp = gpar(fontsize = 13.2),
    row_names_gp = gpar(fontsize = 12, fontfamily = "sans"),
    column_names_gp = gpar(fontsize = 12),
    heatmap_legend_param = heatmap_legend_param
  )

  output_legends <- purrr::map2(
    colour_rules_filt,
    names(colour_rules_filt),
    \(rule, title) {
      ComplexHeatmap::Legend(
        labels = names(rule), title = title,
        legend_gp = gpar(fill = rule)
      )
    }
  )

  return(list(
    heatmap = heatmap,
    legend = output_legends
  ))
}

#' Whether a saved file ends as a complete one of its kind does.
#' @noRd
savedFileEndsWith <- function(path, marker) {
  tail <- min(file.size(path), 32)
  if (!isTRUE(tail > 0)) return(FALSE)
  connection <- file(path, "rb")
  on.exit(close(connection))
  seek(connection, file.size(path) - tail)
  length(grepRaw(marker, readBin(connection, "raw", tail), fixed = TRUE)) > 0L
}

# ----------------------------------------------------------------------------
# save_heatmap_products
# ----------------------------------------------------------------------------
#' Save Heatmap Products
#'
#' @description Saves a heatmap plot to PNG and PDF, writes generation parameters to a Markdown file,
#' and saves cluster assignments to a CSV file.
#'
#' @param heatmap_obj A ComplexHeatmap object.
#' @param row_clusters A named vector of cluster assignments (names are molecule IDs, values are cluster IDs). Can be NULL.
#' @param params_list A list of parameters used to generate the heatmap (for documentation).
#' @param output_dir The directory where the "Heatmap" subdirectory will be created/used.
#' @param file_prefix A string to prefix the filenames with (e.g., "prot_contrast1").
#'
#' @return A list, invisibly: `folder`, `written` (the files this call wrote) and `failed` (the files it could not write).
#'
#' @importFrom grDevices png pdf dev.off
#' @importFrom utils write.csv
#' @export
save_heatmap_products <- function(heatmap_obj, row_clusters, params_list, output_dir, file_prefix) {
  requireOptionalPackage("ComplexHeatmap", "saving heatmap products")
  logger::log_info("--- Entering save_heatmap_products ---")

  # 1. Create directory
  target_dir <- file.path(output_dir, "Heatmap")
  if (!dir.exists(target_dir)) {
    dir.create(target_dir, recursive = TRUE, showWarnings = FALSE)
    logger::log_info(sprintf("   Created directory: %s", target_dir))
  }

  written <- character()
  failed <- character()
  # One file: listed as written only when its writer finished and left a file, so that a caller never reports a file of
  # an earlier save, or none, as saved.
  # A full disk can cut a file without any error: each file is also checked for its own end, and a cut one is removed.
  save_one <- function(suffix, write, whole) {
    path <- file.path(target_dir, paste0(file_prefix, suffix))
    before <- file.info(path)[, c("size", "mtime")]
    done <- tryCatch(
      {
        write(path)
        isTRUE(file.size(path) > 0) && isTRUE(whole(path))
      },
      error = function(e) {
        logger::log_error(logger::skip_formatter(sprintf("   Error saving %s: %s", basename(path), conditionMessage(e))))
        FALSE
      }
    )
    # What this attempt left unfinished goes; a file of an earlier save that it did not touch stays.
    if (!done && file.exists(path) && !identical(file.info(path)[, c("size", "mtime")], before)) unlink(path.expand(path), expand = FALSE)
    if (done) written <<- c(written, path) else failed <<- c(failed, path)
    logger::log_info(sprintf("   %s: %s", if (done) "Saved" else "Not saved", basename(path)))
  }

  # 2. Save Heatmap Images (PNG & PDF)
  # A title that would be cut off is wrapped; a title that fits gives the drawing ComplexHeatmap makes by itself.
  drawSaved <- function() {
    if (methods::is(heatmap_obj, "Heatmap")) omicsDrawHeatmap(heatmap_obj, list(), keep_if_fits = TRUE) else ComplexHeatmap::draw(heatmap_obj)
  }
  save_one("_heatmap.png", function(path) {
    grDevices::png(path, width = 10, height = 8, units = "in", res = 300)
    tryCatch(drawSaved(), finally = grDevices::dev.off()) # KIT-064 (roar BUG-22)
  }, function(path) savedFileEndsWith(path, "IEND"))
  save_one("_heatmap.pdf", function(path) {
    openFigurePdf(path, width = 10, height = 8)
    tryCatch(drawSaved(), finally = grDevices::dev.off()) # KIT-064 (roar BUG-22)
  }, function(path) savedFileEndsWith(path, "%%EOF"))

  # 3. Save Methods Markdown
  save_one("_heatmap_methods.md", function(path) {
    md_lines <- c(
      "# Heatmap Generation Parameters",
      "",
      "The following parameters were used to generate this heatmap:",
      "",
      "| Parameter | Value |",
      "| :--- | :--- |"
    )

    for (param_name in names(params_list)) {
      val <- params_list[[param_name]]
      # Convert logicals to text
      if (is.logical(val)) val <- ifelse(val, "TRUE", "FALSE")
      # Handle vectors (comma separated)
      if (length(val) > 1) val <- paste(val, collapse = ", ")
      # Escape pipes for markdown table
      val <- gsub("|", "\\|", as.character(val), fixed = TRUE)

      md_lines <- c(md_lines, sprintf("| %s | %s |", param_name, val))
    }

    writeLines(c(md_lines, "", sprintf("Generated on: %s", Sys.time())), path)
  }, function(path) grepl("^Generated on: ", utils::tail(readLines(path, warn = FALSE), 1L)) && savedFileEndsWith(path, "\n"))

  # 4. Save Cluster CSV
  if (!is.null(row_clusters)) {
    save_one("_clusters.csv", function(path) {
      cluster_df <- data.frame(
        molecule_id = names(row_clusters),
        cluster_id = as.vector(row_clusters),
        stringsAsFactors = FALSE
      )
      utils::write.csv(cluster_df, path, row.names = FALSE)
    }, function(path) length(readLines(path, warn = FALSE)) == length(row_clusters) + 1L && savedFileEndsWith(path, "\n"))
  } else {
    logger::log_info("   No cluster information to save.")
  }

  logger::log_info("--- Exiting save_heatmap_products ---")
  invisible(list(folder = target_dir, written = written, failed = failed))
}
