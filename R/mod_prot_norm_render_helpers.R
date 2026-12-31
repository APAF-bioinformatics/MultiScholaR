renderProtNormPostNormFilteringSummary <- function(
  normData,
  renderPlotFn = shiny::renderPlot,
  gridDrawFn = grid::grid.draw,
  plotNewFn = graphics::plot.new,
  textFn = graphics::text
) {
  emptyText <- function() if (isTRUE(normData$normalization_complete)) "No proteins were removed in this step." else
    "The filtering summary appears here after the normalisation."
  renderPlotFn(alt = function() {
    if (is.null(normData$post_norm_filtering_plot)) emptyText() else
      "Charts of what remains after each filtering step."
  }, expr = {
    if (!is.null(normData$post_norm_filtering_plot)) {
      gridDrawFn(normData$post_norm_filtering_plot)
    } else {
      plotNewFn()
      textFn(0.5, 0.5, emptyText(), cex = 1.2)
    }
  })
}

checkProtNormMemoryUsage <- function(
  threshold_gb = 8,
  context = "",
  gcFn = gc,
  warningFn = warning,
  messageFn = message
) {
  mem_info <- gcFn()
  mem_used_mb <- sum(mem_info[, 2])
  mem_used_gb <- mem_used_mb / 1024

  if (mem_used_gb > threshold_gb) {
    warningFn(sprintf(
      "*** HIGH MEMORY WARNING [%s]: %.1f GB used (threshold: %.1f GB) ***",
      context,
      mem_used_gb,
      threshold_gb
    ))
    messageFn(sprintf(
      "*** HIGH MEMORY WARNING [%s]: %.1f GB used ***",
      context,
      mem_used_gb
    ))
  } else {
    messageFn(sprintf(
      "*** MEMORY CHECK [%s]: %.1f GB used ***",
      context,
      mem_used_gb
    ))
  }

  invisible(mem_used_gb)
}

#' The fields of proteomics' normalisation tab state and their starting values. KIT-120: proteomics' server sets them
#' on the shared frame's state (`protNormFrameServer`; the tab's own shell made its reactive values of them). The core reads several by name (utils_workflow_dia_products.R,
#' utils_workflow_dia_norm.R, utils_workflow_dia_sessions.R). KIT-122 (audit F6): `QC_composite_figure` and `qc_plots`
#' are no longer fields; nothing read them, and only code that is not called gave them a value (the composite is built
#' from the saved images, and the stage figures are the frame's image slots).
#' @noRd
protNormStateFields <- function() {
  list(
    pre_norm_qc_generated = FALSE,
    normalization_complete = FALSE,
    ruv_complete = FALSE,
    correlation_filtering_complete = FALSE,
    normalized_protein_obj = NULL,
    ruv_normalized_obj = NULL,
    correlation_filtered_obj = NULL,
    best_k = NULL,
    control_genes_index = NULL,
    correlation_vector = NULL,
    correlation_threshold = NULL,
    final_qc_plot = NULL,
    final_filtering_plot = NULL,
    post_norm_filtering_plot = NULL,
    filtering_summary_text = NULL,
    plot_refresh_trigger = 0,
    ruv_optimization_result = NULL,
    ruv_optimization_table = NULL
  )
}

renderProtNormFilteringSummaryText <- function(
  normData,
  renderTextFn = shiny::renderText,
  getSummaryTextFn = getProtNormFilteringSummaryText
) {
  renderTextFn({
    getSummaryTextFn(normData$filtering_summary_text)
  })
}

renderProtNormFinalQcPlot <- function(
  normData,
  renderPlotFn = shiny::renderPlot,
  resolveFinalQcRenderStateFn = resolveProtNormFinalQcRenderState,
  gridNewpageFn = grid::grid.newpage,
  pushViewportFn = grid::pushViewport,
  popViewportFn = grid::popViewport,
  viewportFn = grid::viewport,
  gridLayoutFn = grid::grid.layout,
  gridDrawFn = grid::grid.draw,
  ggplotGrobFn = ggplotGrob,
  plotNewFn = graphics::plot.new,
  textFn = graphics::text,
  messageFn = message
) {
  renderPlotFn(alt = function() {
    omicsProtFinalQcAlt(resolveFinalQcRenderStateFn(finalQcPlot = normData$final_qc_plot,
      finalFilteringPlot = normData$final_filtering_plot))
  }, expr = {
    messageFn("--- DEBUG66 [final_qc_plot]: Rendering ---")

    final_qc_state <- resolveFinalQcRenderStateFn(
      finalQcPlot = normData$final_qc_plot,
      finalFilteringPlot = normData$final_filtering_plot
    )

    if (final_qc_state$mode == "combined") {
      messageFn("   [final_qc_plot] Drawing PCA + Filtering Progression...")
      gridNewpageFn()
      # a stacked counts figure gets most of the (taller) picture
      heights <- if (isTRUE(attr(final_qc_state$finalFilteringPlot, "tall"))) c(0.25, 0.75) else c(0.4, 0.6)
      pushViewportFn(
        viewportFn(layout = gridLayoutFn(2, 1, heights = heights))
      )

      pushViewportFn(viewportFn(layout.pos.row = 1))
      gridDrawFn(ggplotGrobFn(final_qc_state$finalQcPlot))
      popViewportFn()

      pushViewportFn(viewportFn(layout.pos.row = 2))
      gridDrawFn(final_qc_state$finalFilteringPlot)
      popViewportFn()

      popViewportFn()
      messageFn("   [final_qc_plot] Render complete.")
    } else if (final_qc_state$mode == "filtering_only") {
      messageFn("   [final_qc_plot] Drawing Filtering Progression ONLY...")
      gridDrawFn(final_qc_state$finalFilteringPlot)
      messageFn("   [final_qc_plot] Render complete.")
    } else if (final_qc_state$mode == "pca_only") {
      messageFn("   [final_qc_plot] Drawing PCA ONLY...")
      final_qc_state$finalQcPlot
    } else {
      plotNewFn()
      textFn(0.5, 0.5, "Apply correlation filter to generate final QC plot", cex = 1.2)
    }
  })
}

renderProtNormRuvCanonicalCorrelationPlot <- function(
  normData,
  renderPlotFn = shiny::renderPlot,
  getCanonicalCorrelationPlotFn = getProtNormRuvCanonicalCorrelationPlot,
  plotNewFn = graphics::plot.new,
  textFn = graphics::text
) {
  renderPlotFn(alt = function() {
    # The same states as below: a text drawn in the plot's place is the text read.
    result <- normData$ruv_optimization_result
    plot <- getCanonicalCorrelationPlotFn(result)
    if (is.null(plot) && is.null(result) && isTRUE(normData$normalization_complete)) return("No RUV result yet")
    if (isTRUE(result$ruv_skipped)) {
      return("No RUV was used in this run ('No removal of unwanted variation' was selected). Nothing to show here.")
    }
    if (!is.null(plot)) return(omicsRuvCancorAlt(plot))
    protNormRuvNoSearchText(result) %||% "Run normalization to generate RUV canonical correlation plot"
  }, expr = {
    cancor_plot <- getCanonicalCorrelationPlotFn(normData$ruv_optimization_result)
    if (is.null(cancor_plot) && is.null(normData$ruv_optimization_result) && isTRUE(normData$normalization_complete)) {
      plotNewFn()
      textFn(0.5, 0.5, "No RUV result yet", cex = 1.2)
      return(invisible(NULL))
    }
    if (isTRUE(normData$ruv_optimization_result$ruv_skipped)) {
      plotNewFn()
      textFn(0.5, 0.5, "No RUV was used in this run\n('No removal of unwanted variation' was selected).\nNothing to show here.", cex = 1.2)
      return(invisible(NULL))
    }

    if (!is.null(cancor_plot)) {
      if (inherits(cancor_plot, "grob")) grid::grid.draw(cancor_plot) else cancor_plot
    } else {
      plotNewFn()
      textFn(0.5, 0.5, protNormRuvNoSearchText(normData$ruv_optimization_result) %||%
        "Run normalisation to generate RUV canonical correlation plot", cex = 1.2)
    }
  })
}

#' The RUV summary of the result the tab holds. KIT-122 (audit F2): the mode and the grouping are those of the run
#' that produced the result, read from its saved product (`resolveDIARuvRunDescription`) each time the result changes,
#' not the tab's inputs, which were read once and named the first run's mode for every later one.
#' @noRd
renderProtNormRuvOptimizationSummary <- function(
  normData,
  getManagerFn = getDIAActiveManager,
  renderTextFn = shiny::renderText,
  buildSummaryFn = buildProtNormRuvOptimizationSummary,
  resolveRunFn = resolveDIARuvRunDescription
) {
  renderTextFn({
    result <- normData$ruv_optimization_result
    if (is.null(result) && isTRUE(normData$normalization_complete)) return(protNormRuvNotYetText())
    run <- if (!is.null(result)) resolveRunFn(getManagerFn())
    buildSummaryFn(
      ruvOptimizationResult = result,
      # Without a saved product (an in-memory owner) the result is described by what it carries itself.
      ruvMode = run$ruv_mode %||% result$ruv_mode %||%
        if (identical(result$separation_metric_used, "manual")) "manual" else "automatic",
      groupingVariable = run$grouping %||% NA_character_
    )
  })
}

renderProtNormRuvOptimizationTable <- function(
  normData,
  renderDataTableFn = DT::renderDataTable,
  prepareOptimizationResultsTableFn = prepareProtNormOptimizationResultsTable,
  datatableFn = DT::datatable,
  formatStyleFn = DT::formatStyle,
  styleEqualFn = DT::styleEqual
) {
  # KIT-024: on the on-disk default the grid is a saved display table paged server-side from the store; after an
  # Open the reference is resolved from the accepted normalisation product. In memory, the widget's own filter runs.
  pager <- new.env(parent = emptyenv())
  renderDataTableFn({
    reference <- resolveProtNormRuvOptimizationTable(normData)
    pager$read <- NULL
    optimization_table <- if (isWorkflowTableReference(reference)) {
      # The owner is resolved here, in the render; the page requests run outside any reactive domain.
      manager <- getDIAActiveManager()
      pager$rows <- reference$metadata$shape[[1L]]
      pager$read <- function(offset, limit) prepareOptimizationResultsTableFn(list(
        optimization_results = readDIADisplayTablePage(reference, offset = offset, limit = limit, manager = manager)$data,
        best_percentage = NULL))$results
      prepareOptimizationResultsTableFn(list(
        optimization_results = readDIADisplayTablePage(reference, limit = 10L, manager = manager)$data,
        best_percentage = normData$ruv_optimization_result$best_percentage %||%
          resolveDIARuvOptimizationResult(manager)$best_percentage))
    } else if (is.null(normData$ruv_optimization_result) && isTRUE(normData$normalization_complete)) {
      list(hasResults = FALSE, results = data.frame(Message = protNormRuvNotYetText()), bestPercentage = NULL)
    } else prepareOptimizationResultsTableFn(normData$ruv_optimization_result)

    datatable_output <- datatableFn(
      optimization_table$results,
      options = if (is.null(pager$read)) list(pageLength = 10, scrollY = "300px", scrollCollapse = TRUE, dom = "t") else
        diaDisplayTableOptions(10L, scrollY = "300px", scrollCollapse = TRUE, dom = "tip"),
      rownames = FALSE
    )

    # G2-27: without a best percentage no row is highlighted (an empty value makes invalid page code).
    if (!optimization_table$hasResults || !length(optimization_table$bestPercentage) || anyNA(optimization_table$bestPercentage)) {
      return(datatable_output)
    }

    # The row is coloured cell by cell: the dark theme's row ground overrides one set on the row itself.
    formatStyleFn(
      datatable_output,
      names(optimization_table$results),
      valueColumns = "percentage",
      backgroundColor = styleEqualFn(optimization_table$bestPercentage, "#e6f3ff"),
      color = styleEqualFn(optimization_table$bestPercentage, "#1a1a1a")
    )
  }, server = TRUE, funcFilter = diaDisplayTableFilter(pager))
}

#' The RUV optimisation grid's saved table (KIT-024): the one the normalisation step saved in this session, else
#' the grid of the accepted normalisation product (after an Open), saved as a display table on first use.
#' @return Table reference, or NULL for an in-memory owner or before normalisation.
#' @noRd
resolveProtNormRuvOptimizationTable <- function(normData) {
  reference <- normData$ruv_optimization_table
  if (isWorkflowTableReference(reference)) return(reference)
  manager <- getDIAActiveManager()
  result <- resolveDIARuvOptimizationResult(manager)
  if (is.null(result$optimization_results)) return(NULL)
  reference <- saveDIADisplayTable(manager, result$optimization_results)
  normData$ruv_optimization_table <- reference
  reference
}

registerProtNormRenderOutputs <- function(
  output,
  normData,
  getManagerFn = getDIAActiveManager,
  renderPostNormFilteringSummaryFn = renderProtNormPostNormFilteringSummary,
  renderFilteringSummaryTextFn = renderProtNormFilteringSummaryText,
  renderFinalQcPlotFn = renderProtNormFinalQcPlot,
  renderRuvCanonicalCorrelationPlotFn = renderProtNormRuvCanonicalCorrelationPlot,
  renderRuvOptimizationSummaryFn = renderProtNormRuvOptimizationSummary,
  renderRuvOptimizationTableFn = renderProtNormRuvOptimizationTable
) {
  output$post_norm_filtering_summary <- renderPostNormFilteringSummaryFn(
    normData = normData
  )
  output$filtering_summary_text <- renderFilteringSummaryTextFn(
    normData = normData
  )
  output$final_qc_plot <- renderFinalQcPlotFn(
    normData = normData
  )
  output$ruv_canonical_correlation_plot <- renderRuvCanonicalCorrelationPlotFn(
    normData = normData
  )
  output$ruv_optimization_summary <- renderRuvOptimizationSummaryFn(
    normData = normData,
    getManagerFn = getManagerFn
  )
  output$ruv_optimization_table <- renderRuvOptimizationTableFn(
    normData = normData
  )

  invisible(output)
}

