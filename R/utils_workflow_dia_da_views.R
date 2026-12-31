# MultiScholaR: Interactive Multi-Omics Analysis
# Copyright (C) 2024-2026 Ignatius Pang, William Klare, and APAF-bioinformatics
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

# KIT-106 W5 (D5): proteomics' DA views, moved unchanged from the render handlers (mod_prot_da_render_volcano.R,
# mod_prot_da_render_heatmap.R, mod_prot_da_render_table.R, deleted) and the init handler's two outputs
# (mod_prot_da_handlers_init.R:318-336) at fe97aac1. Each view is a render's body, given the inputs and the tab's
# values it read (as promises, so each is read where the body read it); the shared frame (mod_omic_da.R) registers
# them with their render kinds kept. Kernels are called by name, so a test's namespace mock reaches them.
# Recorded, not fixed here: the cluster summary prints "NULL" after its no-cluster text (F106-03) and the download
# writes a placeholder (F106-04, P-26).

#' The comparisons tested in the results on the tab, by the names the result views take, or NULL with no results. Result
#' views offer these, whatever the design says now.
#' @noRd
daTestedComparisons <- function(results) {
    tested <- if (isDIAResultManifest(results)) results$contrasts$friendly_names else {
        long <- results$da_proteins_long
        unique(long$friendly_name %||% long$comparison)
    }
    if (length(tested)) as.character(tested)
}

#' Stop a result view quietly when the chosen comparison is not one of the saved result's: the list is about to be
#' replaced.
#' @noRd
diaDaRequireTested <- function(results, contrast) {
    if (isDIAResultManifest(results)) {
        shiny::req(tryCatch(!is.null(selectDIAContrastReference(results, contrast)),
            saved_entity_invalid = function(error) FALSE))
    }
}

#' The contrasts text (mod_prot_da_handlers_init.R:319-326 at fe97aac1).
#' @param texts The group's `texts`.
#' @noRd
diaDaContrastsView <- function(contrastsAvailable, texts) {
    if (!is.null(contrastsAvailable)) {
        paste(contrastsAvailable, collapse = "\n")
    } else {
        texts[["contrasts_none"]]
    }
}

#' The status text (mod_prot_da_handlers_init.R:328-335 at fe97aac1). Before a run it says what is missing first (no data
#' loaded yet), else how many comparisons will be tested; `ready` is whether the filtered data is loaded; `blocker` the text of a step that still stops Run (RUV).
#' @noRd
diaDaStatusView <- function(analysisComplete, contrastsAvailable, texts, ready = TRUE, blocker = NULL) {
    # the panel's label already says "not ready". The blocker is said whenever there is one: beside finished results (Run
    # is grey after an Undo or a new normalisation), and instead of "no data" while the correlation filter is pending (the
    # table is there then).
    blocked <- if (length(blocker) == 1L && !is.null(texts[["status_not_ready"]])) {
        paste0("[NOT READY] ", sub("^Not ready yet: finish", "Finish", blocker))
    }
    if (isTRUE(analysisComplete)) {
        paste(c(diaDaStatusText(length(contrastsAvailable)), blocked), collapse = "\n")
    } else if (!is.null(blocked) && (isTRUE(ready) || identical(blocker, protDaCorrelationPendingText()) ||
        startsWith(blocker, "No samples are left"))) {
        # before the import a step's own blocker (a RUV design is selected) would hide that there is no data
        blocked
    } else if (!isTRUE(ready) && !is.null(texts[["status_not_ready"]])) {
        texts[["status_not_ready"]]
    } else if (length(contrastsAvailable) && !is.null(texts[["status_ready_n"]])) {
        sprintf(texts[["status_ready_n"]], if (length(contrastsAvailable) == 1L) "1 comparison" else paste(length(contrastsAvailable), "comparisons"))
    } else {
        texts[["status_waiting"]]
    }
}

#' The interactive volcano: the DA-time page, or why it is absent (mod_prot_da_render_volcano.R:17-28 at fe97aac1).
#' KIT-220 (VAL-191 (6)): coloured at the run's fold-change cutoff, as the published page (`lfcCutoff`, the box, only
#' for a result that records none).
#' @noRd
diaDaVolcanoGlimmaView <- function(daResultsList, selectedContrast, daQValThresh, s4Object, outputDir, lfcCutoff = NULL) {
    shiny::req(selectedContrast, daResultsList)
    diaDaRequireTested(daResultsList, selectedContrast)
    page <- generateProtDAVolcanoPlotGlimma(
        da_results_list = daResultsList,
        selected_contrast = selectedContrast,
        da_q_val_thresh = daQValThresh,
        args_row_id = diaGuiProteinKey(s4Object),
        output_dir = outputDir,
        lfc_thresh = diaRunLfcCutoff(daResultsList, lfcCutoff)
    ) %||% shiny::p(diaInteractiveVolcanoUnavailableText(selectedContrast)) # KIT-101 F-08: say why it is absent
    # "Save All" asked the browser's confirm(), which stops the whole application until it is answered. As in the other
    # omics the saved page goes into a frame that opens no dialog; a page built here has no frame, so it answers Glimma's
    # own question.
    if (inherits(page, "htmlwidget")) return(htmlwidgets::onRender(page, paste(
        "function() { if (window.glimmaSaveAnswered) return; window.glimmaSaveAnswered = true; var ask = window.confirm;",
        "window.confirm = function(text) { return /^This will save the table/.test(String(text)) || ask.call(window, text); }; }")))
    omicDaVolcanoPageFrame(page)
}

#' The static volcano with its label inputs (mod_prot_da_render_volcano.R:32-44 at fe97aac1).
#' @noRd
diaDaStaticVolcanoView <- function(daResultsList, selectedContrast, daQValThresh, lfcThreshold, showLabels, labelTopN) {
    shiny::req(selectedContrast, daResultsList)
    diaDaRequireTested(daResultsList, selectedContrast)
    generateProtDAVolcanoStatic(
        da_results_list = daResultsList,
        selected_contrast = selectedContrast,
        da_q_val_thresh = daQValThresh,
        lfc_threshold = lfcThreshold,
        show_labels = if (is.null(showLabels)) TRUE else showLabels,
        n_labels = if (is.null(labelTopN)) 10 else labelTopN
    )
}

#' The heatmap (mod_prot_da_render_heatmap.R:31-97 at fe97aac1): its clusters and drawing kept on the tab's values for
#' the cluster summary and Save Heatmap.
#' @param daData The tab's reactive values.
#' @return The heat map, or a function that draws a message in its place.
#' @noRd
diaDaHeatmapView <- function(daData, selectedContrast, topN, clusterMethod, distanceMethod, clustering, scaling, colorScheme,
    showLabels, daQValThresh, treeCutMethod, nClusters, cutHeight, minClusterSize, showDendro) {
    shiny::req(selectedContrast, daData$da_results_list)
    diaDaRequireTested(daData$da_results_list, selectedContrast)

    tryCatch(
        {
            # Create a compatible data structure for the plotting function
            plot_data_structure <- if (isDIAResultManifest(daData$da_results_list)) daData$da_results_list else list(
                da_proteins_long = daData$da_results_list$da_proteins_long,
                theObject = daData$da_results_list$theObject
            )

            # The heatmap contrast input should now match the comparison column in da_proteins_long
            cat(sprintf("   HEATMAP: Looking for contrast = %s\n", selectedContrast))

            heatmap_result <- generateProtDAHeatmap(
                da_results_list = plot_data_structure,
                selected_contrast = selectedContrast,
                top_n_genes = topN,
                clustering_method = clusterMethod,
                distance_method = distanceMethod,
                cluster_rows = clustering %in% c("both", "row"),
                cluster_cols = clustering %in% c("both", "column"),
                scale_data = scaling,
                color_scheme = colorScheme,
                show_gene_names = showLabels,
                da_q_val_thresh = daQValThresh,
                tree_cut_method = treeCutMethod,
                n_clusters = nClusters,
                cut_height = cutHeight,
                min_cluster_size = minClusterSize,
                show_dendrogram = if (is.null(showDendro)) TRUE else isTRUE(showDendro)
            )

            if (!is.null(heatmap_result)) {
                # Check if it's a list (new format) or just the plot (old format/fallback)
                if (is.list(heatmap_result) && "plot" %in% names(heatmap_result)) {
                    # Store cluster info and plot object
                    daData$current_row_clusters <- heatmap_result$row_clusters
                    daData$current_col_clusters <- heatmap_result$col_clusters
                    daData$current_heatmap_plot <- heatmap_result$plot

                    # Return plot for rendering
                    heatmap_result$plot
                } else {
                    # Fallback for old return format
                    heatmap_result
                }
            } else {
                # No significant genes found: Save Heatmap must not save an earlier comparison's map
                omicDaForgetHeatmap(daData)
                # A function, so that the message is written again whenever the picture is drawn again
                function() {
                    plot(1, 1,
                        type = "n", axes = FALSE, xlab = "", ylab = "",
                        main = paste("No significant genes found for contrast:", selectedContrast)
                    )
                    text(1, 1, "Adjust significance thresholds\nor select different contrast", cex = 1.2)
                }
            }
        },
        error = function(e) {
            omicDaForgetHeatmap(daData)
            cat(paste("*** ERROR in heatmap generation:", e$message, "\n"))
            function() {
                plot(1, 1,
                    type = "n", axes = FALSE, xlab = "", ylab = "",
                    main = "Error generating heatmap"
                )
                text(1, 1, paste("Error:", e$message), cex = 1.0)
            }
        }
    )
}

#' The tree cut's cluster summary, printed (mod_prot_da_render_heatmap.R:104-130 at fe97aac1; KIT-111 F106-03: the
#' no-clusters text returns invisibly, so `renderPrint` prints no `NULL` after it).
#' @noRd
diaDaClusterSummaryView <- function(treeCutMethod, rowClusters) {
    shiny::req(treeCutMethod != "none")

    if (is.null(rowClusters)) {
        cat("No clusters defined. Enable clustering and tree cutting on the heatmap.")
        return(invisible(NULL))
    }

    clusters <- rowClusters
    n_clusters <- length(unique(clusters))

    cat(sprintf("Total Clusters: %d\n", n_clusters))
    cat("----------------------------------\n")

    unique_sorted_clusters <- sort(unique(clusters))
    purrr::walk(unique_sorted_clusters, function(i) {
        members <- names(clusters)[clusters == i]
        cat(sprintf("\nCluster %d (%d proteins):\n", i, length(members)))

        # If we have gene names, try to show them too
        # This requires looking up the proteins in the da_results list
        cat(paste(head(members, 20), collapse = ", "))
        if (length(members) > 20) {
            cat(sprintf(", ... and %d more", length(members) - 20))
        }
        cat("\n")
    })
}

#' The DIA results table's number format (display only).
#' @noRd
diaDaFormatTable <- function(widget, shown) {
    # KIT-339 (T01): the fold change to 4 decimals as before; p and adjusted p to 3 significant digits (display only; 4
    # decimals showed 0.0000 for small values).
    widget |>
        DT::formatRound(columns = intersect("log2FC", shown), digits = 4) |>
        DT::formatSignif(columns = intersect(c("raw_pvalue", "fdr_qvalue", "fdr_value_bh_adjustment"), shown), digits = 3)
}

#' The results table (mod_prot_da_render_table.R:6-99 at fe97aac1). KIT-024: on the native session it is paged
#' server-side from the store (the significance selection applied in the read); `pager` holds the reader and the
#' selection's row count for the table's filter.
#' @noRd
diaDaResultsTableView <- function(daResultsList, tableContrast, tableSignificance, daQValThresh, lfcCutoff, tableMaxRows, pager) {
    shiny::req(tableContrast, daResultsList)
    pager$read <- NULL
    diaDaRequireTested(daResultsList, tableContrast)

    tryCatch(
        {
            if (isDIAResultManifest(daResultsList)) {
                manifest <- daResultsList
                contrast <- tableContrast
                significance <- tableSignificance %||% "all"
                qvalue <- daQValThresh
                lfc <- lfcCutoff
                page_length <- as.integer(tableMaxRows %||% 25L)
                if (is.na(page_length)) page_length <- 25L # an emptied "Rows per page" box
                # The owner is resolved here, in the render; the page requests run outside any reactive domain.
                manager <- getDIAActiveManager()
                first <- readDIAResultPage(manifest, contrast, significance, qvalue, lfc, limit = max(1L, min(page_length, 10000L)),
                    manager = manager)
                pager$rows <- as.integer(if (identical(significance, "all")) first$full_population_rows else first$counts[[significance]])
                pager$read <- function(offset, limit) readDIAResultPage(manifest, contrast, significance, qvalue, lfc,
                    offset = offset, limit = limit, manager = manager)$data
                return(DT::datatable(first$data, options = diaDisplayTableOptions(page_length, scrollX = TRUE,
                    dom = "Bfrtip", buttons = diaDisplayTablePageButtons()), extensions = "Buttons", rownames = FALSE) |>
                    diaDaFormatTable(names(first$data)))
            }
            # Get DA results from the new format
            if (!is.null(daResultsList$da_proteins_long)) {
                # Debug: Show available contrasts in data vs selected contrast
                available_contrasts <- unique(daResultsList$da_proteins_long$comparison)
                cat(sprintf("   DA TABLE: Available contrasts in data: %s\n", paste(available_contrasts, collapse = ", ")))
                cat(sprintf("   DA TABLE: Selected contrast from UI: %s\n", tableContrast))

                # Filter for selected contrast (the table contrast now matches the comparison column)
                current_results <- daResultsList$da_proteins_long |>
                    dplyr::filter(comparison == tableContrast)

                cat(sprintf("   DA TABLE: Found %d rows for contrast %s\n", nrow(current_results), tableContrast))

                if (nrow(current_results) > 0) {
                    # KIT-325 (VAL-714): the column that decided the run's significance
                    decided <- daSignificanceColumn(daResultsSignificanceMethod(daResultsList))
                    # Filter based on significance selection
                    if (tableSignificance == "significant") {
                        current_results <- current_results[current_results[[decided]] < daQValThresh, ]
                    } else if (tableSignificance == "up") {
                        current_results <- current_results[current_results[[decided]] < daQValThresh &
                            current_results$log2FC > lfcCutoff, ]
                    } else if (tableSignificance == "down") {
                        current_results <- current_results[current_results[[decided]] < daQValThresh &
                            current_results$log2FC < -lfcCutoff, ]
                    }

                    # Limit rows
                    if (isTRUE(nrow(current_results) > tableMaxRows)) {
                        current_results <- current_results[1:tableMaxRows, ]
                    }

                    # Select relevant columns for display - use the correct protein ID column
                    if (!is.null(daResultsList$theObject)) {
                        protein_id_column <- daResultsList$theObject@protein_id_column
                        cat(sprintf("   DA TABLE: Using protein ID column = %s\n", protein_id_column))
                    } else {
                        # Fallback: try to find protein ID column in the data
                        possible_protein_cols <- c("Protein.Ids", "uniprot_acc", "protein_id", "Protein_ID")
                        protein_id_column <- intersect(possible_protein_cols, names(current_results))[1]
                        cat(sprintf("   DA TABLE: Using fallback protein ID column = %s\n", protein_id_column))
                    }

                    display_columns <- c(protein_id_column, "log2FC", "raw_pvalue", "fdr_qvalue", "fdr_value_bh_adjustment",
                        "low_intensity_value")
                    current_results <- current_results |>
                        dplyr::select(any_of(display_columns))

                    DT::datatable(
                        current_results,
                        options = list(
                            pageLength = 25,
                            scrollX = TRUE,
                            dom = "Bfrtip",
                            buttons = c("copy", "csv", "excel")
                        ),
                        extensions = "Buttons"
                    ) |>
                        diaDaFormatTable(names(current_results))
                } else {
                    # No results for this contrast
                    DT::datatable(data.frame(Message = "No results available for selected contrast"))
                }
            } else {
                # No DA results available
                DT::datatable(data.frame(Message = "No differential abundance results available"))
            }
        },
        error = function(e) {
            cat(paste("*** ERROR in DA results table:", e$message, "\n"))
            DT::datatable(data.frame(Message = paste("Error:", e$message)))
        }
    )
}

#' The reason the second not-tested line states (KIT-309b, VAL-535): in limpa's correction mode (model `dpcDE`) its own, because
#' RUV-III corrects every protein there and the untested ones are those left without a residual degree of freedom; every other
#' route keeps the reason it had.
#' @param model The DA model's name (`limma` or `dpcDE`), or NULL.
#' @return The reason text.
#' @noRd
diaDaRuvReason <- function(model) {
    if (identical(model, "dpcDE")) "too few degrees of freedom left after RUV" else "RUV could not correct them, because of missing values"
}

#' The summary statistics (mod_prot_da_render_table.R:103-149 at fe97aac1).
#' KIT-204 (VAL-129 (1)): the line "Not tested (no value in a compared group): n" counts the contrast's rows without a
#' p-value, always shown (also at 0) as in lipidomics and metabolomics; a results list whose table has no `raw_pvalue`
#' column shows no such line.
#' @noRd
diaDaSummaryStatsView <- function(daResultsList, tableContrast, daQValThresh, lfcCutoff) {
    shiny::req(tableContrast, daResultsList)
    diaDaRequireTested(daResultsList, tableContrast)

    tryCatch(
        {
            # KIT-325 (VAL-714): the summary names what decided significance (plain words; draft wording for the owner)
            decided <- daSignificanceColumn(daResultsSignificanceMethod(daResultsList))
            decided_label <- daSignificanceShortLabel(daResultsSignificanceMethod(daResultsList))
            if (isDIAResultManifest(daResultsList)) {
                counts <- readDIAResultPage(daResultsList, tableContrast,
                    qvalue = daQValThresh, lfc = lfcCutoff, limit = 1L)$counts
                # KIT-220 E-7: the interactive volcano follows the run's fold-change cutoff (SD-6 (a)); a box that
                # differs from it is said beside the summary.
                run_lfc <- daResultsList$parameters$lfc
                note <- if (!is.null(run_lfc) && !isTRUE(all.equal(as.numeric(run_lfc), as.numeric(lfcCutoff))))
                    sprintf(paste("The fold-change cutoff box (%.2f) differs from the cutoff the analysis ran at (%.2f);",
                        "the interactive volcano plot uses the analysis's cutoff."), lfcCutoff, as.numeric(run_lfc))
                return(paste(c(sprintf("Total proteins: %d", counts$total),
                    sprintf("Significant (%s < %s): %d", decided_label, daThresholdText(daQValThresh), counts$significant),
                    sprintf("Up-regulated: %d", counts$up), sprintf("Down-regulated: %d", counts$down),
                    # KIT-309 (VAL-531): the rows without a p-value split by reason; the two sum to `not_tested`; the second line
                    # is shown only above 0 (the first stays shown at 0, KIT-204)
                    sprintf("Not tested (no value in a compared group): %d", counts$not_tested - (counts$not_tested_ruv %||% 0)),
                    if ((counts$not_tested_ruv %||% 0) > 0) sprintf("Not tested (%s): %d", diaDaRuvReason(daResultsList$model$model), counts$not_tested_ruv),
                    sprintf("Fold-change cutoff: %.2f", lfcCutoff), note,
                    # G1-26: the selected comparison's q-value fallback, beside the table
                    if (length(tryCatch(selectDIAContrastReference(daResultsList, tableContrast)$qvalue_warnings,
                        error = function(error) NULL))) daQvalueRepeatText(tableContrast, NA_character_)), collapse = "\n"))
            }
            if (!is.null(daResultsList$da_proteins_long)) {
                # Filter for selected contrast
                current_results <- daResultsList$da_proteins_long |>
                    dplyr::filter(comparison == tableContrast)

                if (nrow(current_results) > 0) {
                    total_genes <- nrow(current_results)
                    significant <- sum(current_results[[decided]] < daQValThresh, na.rm = TRUE)
                    up_reg <- sum(current_results[[decided]] < daQValThresh &
                        current_results$log2FC > lfcCutoff, na.rm = TRUE)
                    down_reg <- sum(current_results[[decided]] < daQValThresh &
                        current_results$log2FC < -lfcCutoff, na.rm = TRUE)
                    # KIT-309 (VAL-531): split by reason as above, from the run's record
                    ruv_ids <- as.character(daResultsList$da_model$ruv_df_adjustment$not_tested_by_ruv)
                    untested <- if ("raw_pvalue" %in% names(current_results)) is.na(current_results$raw_pvalue)
                    id_column <- if (length(ruv_ids)) names(current_results)[vapply(current_results,
                        function(x) any(as.character(x) %in% ruv_ids), logical(1))][1L]
                    by_ruv <- if (!is.null(untested) && length(id_column) && !is.na(id_column))
                        sum(untested & as.character(current_results[[id_column]]) %in% ruv_ids) else 0L
                    not_tested <- c(if (!is.null(untested)) sprintf("Not tested (no value in a compared group): %d", sum(untested) - by_ruv),
                        if (by_ruv > 0L) sprintf("Not tested (%s): %d", diaDaRuvReason(daResultsList$da_model$model), by_ruv))

                    paste(c(
                        sprintf("Total proteins: %d", total_genes),
                        sprintf("Significant (%s < %s): %d", decided_label, daThresholdText(daQValThresh), significant),
                        sprintf("Up-regulated: %d", up_reg),
                        sprintf("Down-regulated: %d", down_reg),
                        not_tested,
                        sprintf("Fold-change cutoff: %.2f", lfcCutoff)
                    ), collapse = "\n")
                } else {
                    "No results available for selected contrast"
                }
            } else {
                "No differential abundance results available"
            }
        },
        error = function(e) {
            paste("Error calculating statistics:", e$message)
        }
    )
}

#' The download's content (P-26; it was a placeholder line, F106-04): the long DA results table of every contrast as
#' CSV, as lipid, metab and trx download theirs. On the native session each contrast's saved long table (the table the
#' tab pages) is read from the store in turn, one contrast in memory at a time, and appended; a column a contrast's
#' table lacks is written as NA. A results list that holds `da_proteins_long` is written as it is.
#' In either case the `raw.*` columns become `log2_before_normalisation.*`, or are left out with the reason notified.
#' @param daResultsList The tab's results: the accepted manifest, or a list with `da_proteins_long`.
#' @param file The file to write.
#' @param manager The session owner whose store holds the manifest's tables.
#' @return `file`, invisibly.
#' @noRd
diaDaDownloadContent <- function(daResultsList, file, manager = getDIAActiveManager()) {
    shiny::req(daResultsList)
    if (!isDIAResultManifest(daResultsList)) {
        shiny::req(daResultsList$da_proteins_long)
        labelled <- labelProtDaBeforeColumns(daResultsList$da_proteins_long)
        noticeProtDaBeforeReason(labelled$reason)
        utils::write.csv(labelled$table, file, row.names = FALSE)
        return(invisible(file))
    }
    if (!inherits(manager, "DIAStateAdapter")) {
        cli::cli_abort("no state owner for the results download", class = "dia_owner_missing")
    }
    results <- Filter(function(result) !is.null(result$tables$da_proteins_long), daResultsList$results)
    shiny::req(length(results) > 0L)
    before <- protDaBeforeNormalisation(manager)
    columns <- unique(unlist(lapply(results, `[[`, "columns"), use.names = FALSE))
    columns <- if (is.null(before)) columns[!startsWith(columns, "raw.")] else
        sub("^raw\\.", "log2_before_normalisation.", columns[!isDaRawPadding(columns)])
    noted <- any(vapply(results, function(result) length(result$qvalue_warnings) > 0L, logical(1)))
    if (noted && !"q_value_note" %in% columns) columns <- append(columns, "q_value_note", after = match("fdr_qvalue", columns, nomatch = length(columns)))
    first <- TRUE
    reason <- NULL
    for (result in results) {
        table <- as.data.frame(materializeDIATable(manager$.context, result$tables$da_proteins_long, NULL))
        labelled <- labelProtDaBeforeColumns(table, before, daResultsList$protein_id_column)
        table <- labelled$table
        if (noted) table$q_value_note <- daQvalueNoteRows(table, length(result$qvalue_warnings) > 0L)
        reason <- reason %||% labelled$reason
        for (absent in setdiff(columns, names(table))) table[[absent]] <- NA
        utils::write.table(table[, columns, drop = FALSE], file, sep = ",", dec = ".", qmethod = "double",
            row.names = FALSE, col.names = first, append = !first)
        first <- FALSE
    }
    noticeProtDaBeforeReason(reason)
    invisible(file)
}
