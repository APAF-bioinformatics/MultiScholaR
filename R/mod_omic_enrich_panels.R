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

# KIT-107 W3 (D2, D3): the enrichment tab's views, moved unchanged with their names from
# mod_prot_enrich_render_helpers.R (the `format*` and `render*` functions, `protEnrichRenderValue`, the download's name
# and archive), and the two reactives and the restore that stay in the GUI: createProtEnrichCurrentAnalysisMethodReactive
# (mod_prot_enrich_execution_helpers.R), createProtEnrichRawContrastNameReactive (mod_prot_enrich_input_helpers.R) and
# restoreProtEnrichResultsFromState (mod_prot_enrich_state_helpers.R). W3 deletes the eight helper files. Names are kept,
# not made neutral: MCI-010, its helper and test-workflow-dia-products.R call them by name (recorded divergence: a shared
# file holds *ProtEnrich* names). The restore's body calls the core (`restoreWorkflowEnrichment`,
# utils_workflow_enrichment.R), and its guard treats an empty holder as nothing restored (F107-02).

#' The label of a significance rule of the clusterProfiler route (KIT-203); NULL (a run made before the rule) is the
#' q-value's.
#' @noRd
enrichmentSignificanceLabel <- function(significance_rule) {
  rules <- ENRICHMENT_SIGNIFICANCE_RULES
  rules$label[match(significance_rule %||% "qvalue", rules$rule)]
}

#' Show p-value and ratio columns with three significant figures, in scientific notation below 0.001 (G3-38). The values are not
#' changed: the widget formats them when it draws the table, and its copy, CSV and Excel buttons save what is drawn.
#' @param table A `DT::datatable` without row names. @param columns The columns to format.
#' @return `table`.
#' @noRd
formatEnrichmentPValueColumns <- function(table, columns) {
  if (!length(columns)) return(table)
  render <- DT::JS(paste(
    "function(data, type) {",
    "  if (data === null || data === '' || isNaN(Number(data))) return data;",
    "  var x = Number(data);",
    "  var shown = x !== 0 && Math.abs(x) < 0.001 ? x.toExponential(2) : String(Number(x.toPrecision(3)));",
    "  return type === 'display' ? '<span style=\\'white-space:nowrap\\'>' + shown + '</span>' : shown;",
    "}"))
  table$x$options$columnDefs <- c(table$x$options$columnDefs,
    list(list(targets = match(columns, names(table$x$data)) - 1L, render = render)))
  table
}

#' The g:Profiler table as the page shows it (G3-38): without the columns that repeat another (`term_name`, `p_value`,
#' `intersection_size`, `source`). The saved and downloaded tables keep every column.
#' @noRd
protEnrichGprofilerScreenTable <- function(table) {
  repeats <- c(Description = "term_name", p.adjust = "p_value", Count = "intersection_size", data_source = "source")
  table <- table[, setdiff(names(table), names(repeats)[repeats %in% names(table)]), drop = FALSE]
  # The term's name stands before its numbers, so that it is on screen without scrolling.
  if (all(c("term_name", "p_value") %in% names(table))) {
    names_now <- setdiff(names(table), "term_name")
    table <- table[, append(names_now, "term_name", after = match("p_value", names_now) - 1L), drop = FALSE]
  }
  table
}

#' A setting as the run used it, never rounded (G3-37).
#' @noRd
protEnrichValue <- function(value) {
  if (is.null(value)) return("")
  # Very large and very small numbers in powers of ten, not as hundreds of digits.
  size <- suppressWarnings(abs(as.numeric(value)))
  format(value, digits = 15, trim = TRUE, scientific = isTRUE(size >= 1e15 || (size > 0 && size < 1e-10)))
}

#' The g:Profiler correction's line of the status and of the download summary (G3-37); NULL on the clusterProfiler route,
#' whose significance rule says what was applied.
#' @noRd
protEnrichCorrectionLine <- function(method, correction) {
  if (!identical(method, "gprofiler2") || !length(correction)) return(NULL)
  sprintf("Correction: %s", switch(correction, gSCS = "g:SCS", fdr = "FDR", correction))
}

#' DRAFT wording (the owner sets it): one line per list, the significant of the tested terms (G1-17); a list not tested
#' or without proteins says so instead.
#' @param counts The table's `term_counts`. @param notes `protEnrichDirectionNotes`.
#' @param directions The directions wanted.
#' @noRd
protEnrichSignificantLines <- function(counts, notes, directions = c("up", "down")) {
  vapply(directions, function(direction) {
    if (!is.na(notes[direction])) return(notes[[direction]])
    list_name <- c(up = "Up list", down = "Down list")[[direction]]
    found <- counts[[direction]]
    if (is.null(found)) return(sprintf("%s: the run returned no terms for this list.", list_name))
    sprintf("%s: %d of %d terms significant.", list_name, found[["significant"]], found[["tested"]])
  }, character(1), USE.NAMES = FALSE)
}

formatProtEnrichStatusText <- function(analysisComplete,
                                       methodInfo = NULL,
                                       selectedContrast = NULL,
                                       upCutoff = NULL,
                                       downCutoff = NULL,
                                       qCutoff = NULL,
                                       gprofilerResults = NULL,
                                       clusterprofilerResults = NULL,
                                       stringdbResults = NULL,
                                       significanceRule = NULL,
                                       notTested = NULL,
                                       noList = NULL,
                                       correctionMethod = NULL) {
  if (isTRUE(analysisComplete)) {
    gprofilerCount <- if (!is.null(gprofilerResults)) nrow(gprofilerResults) else 0
    clusterprofilerCount <- if (!is.null(clusterprofilerResults)) nrow(clusterprofilerResults) else 0

    # G1-17: on the clusterProfiler route the table also holds terms that are not significant; they are not counted as
    # found.
    counts <- attr(clusterprofilerResults, "term_counts")
    none_significant <- !is.null(counts) && sum(vapply(counts, function(found) found[["significant"]], numeric(1))) == 0
    # A clusterProfiler run with nothing to test says which list, and names no other method.
    nothing_cp <- identical(methodInfo$method, "clusterprofiler") && gprofilerCount + clusterprofilerCount == 0
    found_lines <- if (nothing_cp) {
      protEnrichSignificantLines(list(), protEnrichDirectionNotes(notTested, noList, selectedContrast,
        c(up = "Up list", down = "Down list")))
    } else if (is.null(counts)) {
      # A g:Profiler run used no clusterProfiler: it is not reported as having found nothing.
      c(sprintf("* gprofiler2: %d terms", gprofilerCount),
        if (!(identical(methodInfo$method, "gprofiler2") && is.null(clusterprofilerResults))) {
          sprintf("* clusterProfileR: %d terms", clusterprofilerCount)
        })
    } else protEnrichSignificantLines(counts, protEnrichDirectionNotes(notTested, noList, selectedContrast,
      c(up = "Up list", down = "Down list")))
    # KIT-345 (P01; DRAFT): a finished run with no terms is a warning, not an [OK].
    header <- if (none_significant) {
      "[WARNING] The analysis finished and found no significant term for this comparison. Check that the organism below matches your data."
    } else if (gprofilerCount + clusterprofilerCount == 0) {
      # Nothing tested: both directions have no list or were not tested; the organism is named only when terms were looked for.
      nothing_tested <- length(selectedContrast) == 1L && length(protEnrichDirectionNotes(notTested, noList, selectedContrast,
        c(up = "up", down = "down"))) == 2L
      if (nothing_tested) {
        "[WARNING] The analysis finished but nothing was tested: no protein list could be formed for this comparison. See the notes in the result tabs."
      } else {
        "[WARNING] The analysis finished and found no enrichment terms among the proteins tested. Check that the organism below matches your data."
      }
    } else "[OK] Analysis Complete"
    return(paste(
      paste0(header, "\n"),
      sprintf("Method: %s\n", methodInfo$method),
      sprintf("Comparison shown: %s\n", selectedContrast),
      sprintf("Up log2FC cutoff: %s\n", protEnrichValue(upCutoff)),
      sprintf("Down log2FC cutoff: %s\n", protEnrichValue(downCutoff)),
      # KIT-203: the run's significance rule, on the clusterProfiler route only. It is joined to the cutoff's line
      # (`paste` would turn a NULL argument into an empty line), so the g:Profiler text is unchanged.
      paste0(sprintf("Q-value cutoff: %s\n", protEnrichValue(qCutoff)),
        if (length(protEnrichCorrectionLine(methodInfo$method, correctionMethod)))
          paste0("\n", protEnrichCorrectionLine(methodInfo$method, correctionMethod), "\n"), if (identical(methodInfo$method, "clusterprofiler"))
        sprintf("\nSignificance: %s\n", enrichmentSignificanceLabel(significanceRule))),
      sprintf("Organism: %s\n", methodInfo$species_name),
      "",
      "Results Available:",
      paste(found_lines, collapse = "\n"),
      "",
      "[OK] Results saved to workflow state",
      sep = "\n"
    ))
  }

  paste(
    "[WAITING] Ready for analysis\n",
    "",
    "Steps:",
    "1. Select contrast from differential abundance results",
    "2. Set log fold change cutoffs",
    "3. Set Q-value cutoff (significance threshold)",
    "4. Click 'Run Enrichment Analysis'",
    "",
    "Method automatically determined by organism.",
    sep = "\n"
  )
}

formatProtEnrichAnalysisMethodText <- function(methodInfo) {
  if (isTRUE(methodInfo$supported)) {
    return(sprintf("This run will use: g:Profiler, for %s. It tests GO, KEGG and Reactome terms.",
      methodInfo$species_name))
  }

  sprintf(paste("This run will use: clusterProfiler, with the Gene Ontology terms of your annotation (%s). This number",
    "is not one of g:Profiler's 13 organisms here. The annotation is used, from your design or from your own file,",
    "whatever number stands here. KEGG and Reactome are not tested."), methodInfo$species_name)
}

formatProtEnrichContrastsText <- function(contrastsAvailable) {
  if (!is.null(contrastsAvailable)) {
    return(paste(contrastsAvailable, collapse = "\n"))
  }

  "No contrasts available.\nComplete differential abundance\nanalysis first."
}

#' The reason a list was not tested (KIT-215, VAL-170): each route has one.
#' @param route `"gprofiler2"` or `"clusterprofiler"`.
#' @param proteins The list's size.
#' @noRd
enrichmentNotTestedReason <- function(route, proteins) {
  ifelse(route == "clusterprofiler",
    sprintf("none of its %d proteins has a Gene Ontology annotation that this analysis tests", proteins),
    sprintf("none of its %d proteins has a gene name, and g:Profiler tests gene names", proteins))
}

#' The summary's lines for the selected comparison's lists with 1 to 4 testable proteins (KIT-429, FD-4, I429-09; DRAFT
#' wording, WORDING-093): the proteins the route can test are tested as they are, and the note says that a result from so
#' few proteins may be unstable.
#' @param smallList The tab's `enrichment_small_list` (NULL when absent).
#' @param selectedContrast The selected comparison (display name).
#' @param label `c(up =, down =)` labels.
#' @return A character vector, one line per such direction; empty when there are none.
#' @noRd
protEnrichSmallListNotes <- function(smallList, selectedContrast, label) {
  if (!NROW(smallList)) return(character())
  rows <- smallList[smallList$comparison %in% selectedContrast, , drop = FALSE]
  vapply(seq_len(NROW(rows)), function(i) {
    n <- as.integer(rows$proteins[[i]])
    sprintf("%s: %d protein%s could be tested in this list. A result from a list this small rests on one to four proteins and may be unstable.",
      label[[rows$direction[[i]]]], n, if (n == 1L) "" else "s")
  }, character(1))
}

#' The summary's lines for the selected comparison's directions that were not tested or had no list (KIT-215): one
#' line per such direction, in the form of the summary's direction lines; none when there are none.
#' @param notTested,noList The tab's `enrichment_not_tested`, `enrichment_no_list` (NULL when absent).
#' @param selectedContrast The selected comparison (display name).
#' @param label `"Up-regulated"` and `"Down-regulated"`, or the g:Profiler summary's `"... pathways"` labels.
#' @return Named character vector (`up`, `down`), only the directions concerned.
#' @noRd
protEnrichDirectionNotes <- function(notTested, noList, selectedContrast, label) {
  notes <- character()
  for (direction in c("up", "down")) {
    hit <- if (NROW(notTested)) notTested[notTested$comparison %in% selectedContrast &
      notTested$direction == direction, , drop = FALSE]
    empty <- NROW(noList) && any(noList$comparison %in% selectedContrast & noList$direction == direction)
    if (NROW(hit)) {
      notes[[direction]] <- sprintf("%s: not tested (%s)", label[[direction]],
        enrichmentNotTestedReason(hit$route[[1L]], hit$proteins[[1L]]))
    } else if (isTRUE(empty)) {
      notes[[direction]] <- sprintf("%s: no list (no protein passed the cutoffs)", label[[direction]])
    }
  }
  notes
}

formatProtEnrichGprofilerSummaryText <- function(gprofilerResults,
                                                 directionFilter = "all",
                                                 notTested = NULL,
                                                 noList = NULL,
                                                 selectedContrast = NULL,
                                                 smallList = NULL) {
  # KIT-215: the selected comparison's directions not tested or with no list replace their counts.
  notes <- protEnrichDirectionNotes(notTested, noList, selectedContrast,
    c(up = "Up-regulated pathways", down = "Down-regulated pathways"))
  small <- protEnrichSmallListNotes(smallList, selectedContrast, c(up = "Up-regulated", down = "Down-regulated")) # KIT-429
  if (is.null(gprofilerResults) || nrow(gprofilerResults) == 0) {
    return(paste(c("No g:Profiler results available.", notes, small), collapse = "\n"))
  }

  tryCatch({
    if (!identical(directionFilter, "all") &&
        "directionality" %in% names(gprofilerResults)) {
      directionValue <- if (identical(directionFilter, "up")) "positive" else "negative"
      filteredResults <- gprofilerResults |> dplyr::filter(directionality == directionValue)
      displayedCount <- nrow(filteredResults)

      if (identical(directionFilter, "up")) {
        messageText <- sprintf("Showing %d up-regulated pathways", displayedCount)
      } else {
        messageText <- sprintf("Showing %d down-regulated pathways", displayedCount)
      }
        # KIT-215 (VAL-170 (5)): a filtered direction that was not tested or had no list says so, not a count of 0.
        if (!is.na(notes[directionFilter])) messageText <- notes[[directionFilter]]
    } else {
      totalTerms <- nrow(gprofilerResults)
      positiveTerms <- sum(gprofilerResults$directionality == "positive", na.rm = TRUE)
      negativeTerms <- sum(gprofilerResults$directionality == "negative", na.rm = TRUE)

      messageText <- paste(
        sprintf("Total enrichment terms: %d", totalTerms),
        if (is.na(notes["up"])) sprintf("Up-regulated pathways: %d", positiveTerms) else notes[["up"]],
        if (is.na(notes["down"])) sprintf("Down-regulated pathways: %d", negativeTerms) else notes[["down"]],
        sep = "\n"
      )
    }

    paste(c(messageText, small, "", "Results displayed in table below."), collapse = "\n")
  }, error = function(e) {
    paste("Error calculating statistics:", e$message)
  })
}

formatProtEnrichClusterProfilerSummaryText <- function(clusterprofilerResults,
                                                       directionFilter = "all",
                                                       notTested = NULL,
                                                       noList = NULL,
                                                       selectedContrast = NULL,
                                                       smallList = NULL) {
  # KIT-215: the selected comparison's directions not tested or with no list replace their counts.
  notes <- protEnrichDirectionNotes(notTested, noList, selectedContrast,
    c(up = "Up-regulated", down = "Down-regulated"))
  small <- protEnrichSmallListNotes(smallList, selectedContrast, c(up = "Up-regulated", down = "Down-regulated")) # KIT-429
  if (is.null(clusterprofilerResults) || nrow(clusterprofilerResults) == 0) {
    return(paste(c("No clusterProfiler results available.", notes, small), collapse = "\n"))
  }

  counts <- attr(clusterprofilerResults, "term_counts")
  if (!is.null(counts)) { # G1-17
    lines <- protEnrichSignificantLines(counts, notes,
      if (identical(directionFilter, "all")) c("up", "down") else directionFilter)
    return(paste(c(lines, small, "", "Results displayed in table below."), collapse = "\n"))
  }

  tryCatch({
    if (!identical(directionFilter, "all") &&
        "directionality" %in% names(clusterprofilerResults)) {
      filteredResults <- clusterprofilerResults |>
        dplyr::filter(directionality == directionFilter)
      displayedCount <- nrow(filteredResults)

      if (identical(directionFilter, "up")) {
        messageText <- sprintf("Showing %d up-regulated GO terms", displayedCount)
      } else {
        messageText <- sprintf("Showing %d down-regulated GO terms", displayedCount)
      }
        # KIT-215 (VAL-170 (5)): a filtered direction that was not tested or had no list says so, not a count of 0.
        if (!is.na(notes[directionFilter])) messageText <- notes[[directionFilter]]
    } else {
      totalTerms <- nrow(clusterprofilerResults)
      upTerms <- sum(clusterprofilerResults$directionality == "up", na.rm = TRUE)
      downTerms <- sum(clusterprofilerResults$directionality == "down", na.rm = TRUE)

      messageText <- paste(
        sprintf("Total GO terms: %d", totalTerms),
        if (is.na(notes["up"])) sprintf("Up-regulated: %d", upTerms) else notes[["up"]],
        if (is.na(notes["down"])) sprintf("Down-regulated: %d", downTerms) else notes[["down"]],
        sep = "\n"
      )
    }

    paste(c(messageText, small, "", "Results displayed in table below."), collapse = "\n")
  }, error = function(e) {
    paste("Error calculating statistics:", e$message)
  })
}

formatProtEnrichStringDbSummaryText <- function(stringdbResults) {
  if (is.null(stringdbResults) || nrow(stringdbResults) == 0) {
    return("STRING-DB analysis not yet implemented.\nThis will show network enrichment statistics.")
  }

  paste(
    "STRING-DB Network Analysis",
    "Status: Implementation pending",
    "",
    "Features planned:",
    "* Protein-protein interaction networks",
    "* Functional cluster identification",
    "* Network topology analysis",
    "* Interactive network visualisation",
    sep = "\n"
  )
}

#' The sentence of the results tab the shown run did not use (G3-35; DRAFT).
#' @param used The method of the run whose results are shown, or NULL. @param which The tab's service.
#' @return The sentence, or NULL for the tab the run used (and before a run).
#' @noRd
omicEnrichUnusedTabMessage <- function(used, which) {
  if (is.null(used) || identical(used, which)) return(NULL)
  name <- if (identical(used, "gprofiler2")) "g:Profiler" else "clusterProfiler"
  sprintf("This run used %s, so this tab is empty. The results are in the %s tab.", name, name)
}

#' The text of an empty results tab once a run has finished (KIT-345, P08; DRAFT): names the method that did produce results,
#' or says the run found no terms. NULL before a run (the tab's own "Run analysis first").
#' @param tab The tab's reactive values.
#' @param which The tab's service, "gprofiler2" or "clusterprofiler".
#' @noRd
omicEnrichEmptyTabMessage <- function(tab, which) {
  if (!isTRUE(tab$analysis_complete)) return(NULL)
  other <- if (identical(which, "gprofiler2")) tab$clusterprofiler_results else tab$gprofiler_results
  other_name <- if (identical(which, "gprofiler2")) "clusterProfiler" else "g:Profiler"
  if (is.data.frame(other) && nrow(other) > 0) {
    return(sprintf("This run used %s, so this tab is empty. The results are in the %s tab.", other_name, other_name))
  }
  "The analysis finished and found no enrichment terms."
}

#' Resolve a render-helper argument that may be a zero-argument accessor (KIT-064, roar BUG-08).
#' @param value A value, or a function of no arguments returning it (a reactive read).
#' @return The value.
#' @noRd
protEnrichRenderValue <- function(value) {
  if (is.function(value)) value() else value
}

renderProtEnrichGprofilerResultsTable <- function(gprofilerResults,
                                                  directionFilter = "all",
                                                  renderDtFn = DT::renderDT,
                                                  datatableFn = DT::datatable,
                                                  formatRoundFn = formatEnrichmentPValueColumns,
                                                  catFn = cat,
                                                  gprofilerResultsTable = NULL,
                                                  emptyMessage = NULL,
    unusedMessage = NULL) {
  pager <- new.env(parent = emptyenv())
  renderDtFn({
    # KIT-064 (roar BUG-08): the arguments may be zero-argument accessors of reactive values; they are read here,
    # inside the render expression, so every render re-evaluates them (a value read in the enclosing frame would be
    # memoised by R's promise on the first render and never update).
    gprofilerResultsNow <- protEnrichRenderValue(gprofilerResults)
    directionFilterNow <- protEnrichRenderValue(directionFilter)
    gprofilerResultsTableNow <- protEnrichRenderValue(gprofilerResultsTable)
    pager$read <- NULL
    if (!is.null(protEnrichRenderValue(unusedMessage))) return(NULL) # G3-35: said once, at the top of the tab
    if (is.null(gprofilerResultsNow) || nrow(gprofilerResultsNow) == 0) {
      return(datatableFn(data.frame(
        Message = protEnrichRenderValue(emptyMessage) %||% "No g:Profiler results available. Run analysis first."
      )))
    }

    tryCatch({
      if (isWorkflowTableReference(gprofilerResultsTableNow)) {
        # KIT-024: the saved display table is paged server-side from the store (the direction filter applied in
        # the store read); the widget shows the row count.
        filter <- if (identical(directionFilterNow, "all")) NULL else
          list(column = "directionality", value = if (identical(directionFilterNow, "up")) "positive" else "negative")
        manager <- getDIAActiveManager()
        first <- readDIADisplayTablePage(gprofilerResultsTableNow, filter = filter, limit = 25L, manager = manager)
        pager$rows <- first$rows
        pager$read <- function(offset, limit) readDIADisplayTablePage(gprofilerResultsTableNow, filter = filter,
          offset = offset, limit = limit, manager = manager)$data
        readAll <- pager$read
        pager$read <- function(offset, limit) omicEnrichTermTable(protEnrichGprofilerScreenTable(readAll(offset, limit)))
        currentResults <- first$data
      } else {
      currentResults <- gprofilerResultsNow

      if (!identical(directionFilterNow, "all") &&
          "directionality" %in% names(currentResults)) {
        directionValue <- if (identical(directionFilterNow, "up")) "positive" else "negative"
        currentResults <- currentResults |>
          dplyr::filter(directionality == directionValue)
      }
      }

      currentResults <- omicEnrichTermTable(protEnrichGprofilerScreenTable(currentResults))

      datatableFn(
        currentResults,
        colnames = omicEnrichTermHeadings(names(currentResults)),
        options = if (is.null(pager$read)) list(
          pageLength = 25,
          scrollX = TRUE,
          dom = "Bfrtip",
          buttons = diaDisplayTablePageButtons()
        ) else diaDisplayTableOptions(25L, scrollX = TRUE, dom = "Bfrtip", buttons = diaDisplayTablePageButtons()),
        extensions = "Buttons",
        rownames = FALSE
      ) |>
        formatRoundFn(columns = intersect(c("p_value", "pvalue", "p.adjust", "qvalue"), names(currentResults)))
    }, error = function(e) {
      catFn(paste("*** ERROR in gprofiler2 results table:", e$message, "\n"))
      datatableFn(data.frame(Message = paste("Error:", e$message)))
    })
  }, server = TRUE, funcFilter = diaDisplayTableFilter(pager))
}

#' The enrichment plot for the directions asked: one direction gives its plot; "all" gives the up and the down plot side by
#' side when both exist (A29: the plot used to show the up list only), else the one that exists.
#' @param results The stored enrichment results. @param contrast The comparison. @param directions `"up"`, `"down"` or both.
#' @return A plot, or NULL when no direction has one.
#' @noRd
resolveEnrichmentDirectionPlot <- function(results, contrast, directions) {
  plots <- lapply(stats::setNames(directions, directions), function(direction) resolveEnrichmentPlotly(results, contrast, direction))
  plots <- plots[!vapply(plots, is.null, logical(1))]
  if (!length(plots)) return(NULL)
  if (length(plots) == 1L || !all(vapply(plots, inherits, logical(1), what = "plotly"))) return(plots[[1L]])
  titles <- c(up = "Up list", down = "Down list")[names(plots)]
  # DRAFT WORDING FOR THE OWNER (F4): one overall title; the list labels sit just under it, in the plot's top margin.
  plotly::layout(plotly::subplot(plots, nrows = 1L, margin = 0.06, titleX = TRUE, titleY = TRUE),
    title = list(text = paste0("Enrichment for ", daComparisonTitle(contrast,
      if (isS4(results)) daComparisonExpression(results@contrasts, contrast)), " (up and down lists)"), y = 0.98, yanchor = "top"),
    margin = list(t = 80),
    annotations = lapply(seq_along(plots), function(i) list(text = titles[[i]], x = c(0.25, 0.75)[[i]], y = 1.02, xref = "paper",
      yref = "paper", xanchor = "center", yanchor = "bottom", showarrow = FALSE)))
}

renderProtEnrichGprofilerPlot <- function(analysisComplete,
                                          enrichmentResultsFull,
                                          rawContrast,
                                          directionFilter = "all",
                                          renderPlotlyFn = plotly::renderPlotly,
                                          plotLyFn = plotly::plot_ly,
                                          addTextFn = plotly::add_text,
                                          notTested = NULL,
    unusedMessage = NULL) {
  renderPlotlyFn({
    # KIT-064 (roar BUG-08): the arguments may be zero-argument accessors of reactive values; they are read here,
    # inside the render expression, so every render re-evaluates them (a value read in the enclosing frame would be
    # memoised by R's promise on the first render and never update).
    analysisCompleteNow <- protEnrichRenderValue(analysisComplete)
    enrichmentResultsFullNow <- protEnrichRenderValue(enrichmentResultsFull)
    rawContrastNow <- protEnrichRenderValue(rawContrast)
    directionFilterNow <- protEnrichRenderValue(directionFilter)
    buildPlaceholderPlot <- function(messageText) {
      plotLyFn() |>
        addTextFn(
          x = 0.5,
          y = 0.5,
          text = messageText,
          showlegend = FALSE
        )
    }

    # G3-35: the tab the run did not use shows its sentence and no figure.
    unusedNow <- protEnrichRenderValue(unusedMessage)
    if (!is.null(unusedNow)) shiny::validate(shiny::need(FALSE, unusedNow))

    if (!analysisCompleteNow) {
      return(buildPlaceholderPlot("Run enrichment analysis first"))
    }

    if (is.null(enrichmentResultsFullNow)) {
      return(buildPlaceholderPlot("No enrichment results"))
    }

    tryCatch({
      # KIT-119: a plot the results hold is shown as stored; otherwise it is built here from the stored result, by
      # the builder the run wrote its saved file with (`resolveEnrichmentPlotly`). "all" shows up, else down.
      directions <- if (identical(directionFilterNow, "all")) c("up", "down") else
        intersect(directionFilterNow, c("up", "down"))
      plot <- resolveEnrichmentDirectionPlot(enrichmentResultsFullNow, rawContrastNow, directions)
      if (!is.null(plot)) {
        return(plot)
      }

      # KIT-215 (VAL-170): a direction that was not tested says so, with its reason.
      notTestedNow <- protEnrichRenderValue(notTested)
      if (NROW(notTestedNow) && isTRUE(directionFilterNow %in% c("up", "down"))) {
        hit <- notTestedNow[notTestedNow$contrast %in% rawContrastNow & notTestedNow$direction == directionFilterNow, ,
          drop = FALSE]
        if (NROW(hit)) {
          return(buildPlaceholderPlot(paste0("Not tested: ", enrichmentNotTestedReason(hit$route[[1L]],
            hit$proteins[[1L]]), ". An empty result here does not mean that no term is enriched.")))
        }
      }

      if (identical(directionFilterNow, "up")) {
        return(buildPlaceholderPlot("No up-regulated enrichment data"))
      }

      if (identical(directionFilterNow, "down")) {
        return(buildPlaceholderPlot("No down-regulated enrichment data"))
      }

      buildPlaceholderPlot("No plot data for this contrast")
    }, error = function(e) {
      buildPlaceholderPlot(paste("Plot error:", e$message))
    })
  })
}

renderProtEnrichClusterProfilerPlot <- function(analysisComplete,
                                                enrichmentResultsFull,
                                                rawContrast,
                                                directionFilter = "all",
                                                renderPlotlyFn = plotly::renderPlotly,
                                                plotLyFn = plotly::plot_ly,
                                                addTextFn = plotly::add_text,
                                                notTested = NULL,
    unusedMessage = NULL) {
  renderPlotlyFn({
    # KIT-064 (roar BUG-08): the arguments may be zero-argument accessors of reactive values; they are read here,
    # inside the render expression, so every render re-evaluates them (a value read in the enclosing frame would be
    # memoised by R's promise on the first render and never update).
    analysisCompleteNow <- protEnrichRenderValue(analysisComplete)
    enrichmentResultsFullNow <- protEnrichRenderValue(enrichmentResultsFull)
    rawContrastNow <- protEnrichRenderValue(rawContrast)
    directionFilterNow <- protEnrichRenderValue(directionFilter)
    buildPlaceholderPlot <- function(messageText) {
      plotLyFn() |>
        addTextFn(
          x = 0.5,
          y = 0.5,
          text = messageText,
          showlegend = FALSE
        )
    }

    # G3-35: the tab the run did not use shows its sentence and no figure.
    unusedNow <- protEnrichRenderValue(unusedMessage)
    if (!is.null(unusedNow)) shiny::validate(shiny::need(FALSE, unusedNow))

    if (!analysisCompleteNow) {
      return(buildPlaceholderPlot("Run enrichment analysis first"))
    }

    if (is.null(enrichmentResultsFullNow)) {
      return(buildPlaceholderPlot("No enrichment results"))
    }

    tryCatch({
      # KIT-119: a plot the results hold is shown as stored; otherwise it is built here from the stored result, by
      # the builder the run wrote its saved file with (`resolveEnrichmentPlotly`). "all" shows up, else down.
      directions <- if (identical(directionFilterNow, "all")) c("up", "down") else
        intersect(directionFilterNow, c("up", "down"))
      plot <- resolveEnrichmentDirectionPlot(enrichmentResultsFullNow, rawContrastNow, directions)
      if (!is.null(plot)) {
        return(plot)
      }

      # KIT-215 (VAL-170): a direction that was not tested says so, with its reason.
      notTestedNow <- protEnrichRenderValue(notTested)
      if (NROW(notTestedNow) && isTRUE(directionFilterNow %in% c("up", "down"))) {
        hit <- notTestedNow[notTestedNow$contrast %in% rawContrastNow & notTestedNow$direction == directionFilterNow, ,
          drop = FALSE]
        if (NROW(hit)) {
          return(buildPlaceholderPlot(paste0("Not tested: ", enrichmentNotTestedReason(hit$route[[1L]],
            hit$proteins[[1L]]), ". An empty result here does not mean that no term is enriched.")))
        }
      }

      if (identical(directionFilterNow, "up")) {
        return(buildPlaceholderPlot("No up-regulated enrichment data"))
      }

      if (identical(directionFilterNow, "down")) {
        return(buildPlaceholderPlot("No down-regulated enrichment data"))
      }

      buildPlaceholderPlot("No plot data for this contrast")
    }, error = function(e) {
      buildPlaceholderPlot(paste("Plot error:", e$message))
    })
  })
}

renderProtEnrichClusterProfilerResultsTable <- function(clusterprofilerResults,
                                                        directionFilter = "all",
                                                        renderDtFn = DT::renderDT,
                                                        datatableFn = DT::datatable,
                                                        formatRoundFn = formatEnrichmentPValueColumns,
                                                        catFn = cat,
                                                        clusterprofilerResultsTable = NULL,
                                                        emptyMessage = NULL,
    unusedMessage = NULL) {
  pager <- new.env(parent = emptyenv())
  renderDtFn({
    # KIT-064 (roar BUG-08): the arguments may be zero-argument accessors of reactive values; they are read here,
    # inside the render expression, so every render re-evaluates them (a value read in the enclosing frame would be
    # memoised by R's promise on the first render and never update).
    clusterprofilerResultsNow <- protEnrichRenderValue(clusterprofilerResults)
    directionFilterNow <- protEnrichRenderValue(directionFilter)
    clusterprofilerResultsTableNow <- protEnrichRenderValue(clusterprofilerResultsTable)
    pager$read <- NULL
    if (!is.null(protEnrichRenderValue(unusedMessage))) return(NULL) # G3-35: said once, at the top of the tab
    if (is.null(clusterprofilerResultsNow) || nrow(clusterprofilerResultsNow) == 0) {
      return(datatableFn(data.frame(
        Message = protEnrichRenderValue(emptyMessage) %||% "No clusterProfiler results available. Run analysis first."
      )))
    }

    tryCatch({
      if (isWorkflowTableReference(clusterprofilerResultsTableNow)) {
        # KIT-024: server-side pages from the store, the direction filter applied in the read.
        filter <- if (identical(directionFilterNow, "all")) NULL else list(column = "directionality", value = directionFilterNow)
        manager <- getDIAActiveManager()
        first <- readDIADisplayTablePage(clusterprofilerResultsTableNow, filter = filter, limit = 25L, manager = manager)
        pager$rows <- first$rows
        pager$read <- function(offset, limit) omicEnrichTermTable(readDIADisplayTablePage(
          clusterprofilerResultsTableNow, filter = filter, offset = offset, limit = limit, manager = manager)$data)
        currentResults <- first$data
      } else {
      currentResults <- clusterprofilerResultsNow

      if (!identical(directionFilterNow, "all") &&
          "directionality" %in% names(currentResults)) {
        currentResults <- currentResults |>
          dplyr::filter(directionality == directionFilterNow)
      }
      }

      currentResults <- omicEnrichTermTable(currentResults)

      datatableFn(
        currentResults,
        colnames = omicEnrichTermHeadings(names(currentResults)),
        options = if (is.null(pager$read)) list(
          pageLength = 25,
          scrollX = TRUE,
          dom = "Bfrtip",
          buttons = diaDisplayTablePageButtons()
        ) else diaDisplayTableOptions(25L, scrollX = TRUE, dom = "Bfrtip", buttons = diaDisplayTablePageButtons()),
        extensions = "Buttons",
        rownames = FALSE
      ) |>
        formatRoundFn(columns = intersect(c("pvalue", "p.adjust", "qvalue", "p_adjust_family", "RichFactor",
          "FoldEnrichment", "zScore"), names(currentResults)))
    }, error = function(e) {
      catFn(sprintf("*** ERROR in clusterProfileR results table: %s ***\n", e$message))
      datatableFn(data.frame(Message = paste("Error:", e$message)))
    })
  }, server = TRUE, funcFilter = diaDisplayTableFilter(pager))
}

renderProtEnrichStringDbResultsTable <- function(stringdbResults,
                                                 filterSignificant = FALSE,
                                                 enrichmentPValThresh = NULL,
                                                 maxResults = Inf,
                                                 renderDtFn = DT::renderDT,
                                                 datatableFn = DT::datatable) {
  renderDtFn({
    # KIT-064 (roar BUG-08): the arguments may be zero-argument accessors of reactive values; they are read here,
    # inside the render expression, so every render re-evaluates them (a value read in the enclosing frame would be
    # memoised by R's promise on the first render and never update).
    stringdbResultsNow <- protEnrichRenderValue(stringdbResults)
    filterSignificantNow <- protEnrichRenderValue(filterSignificant)
    enrichmentPValThreshNow <- protEnrichRenderValue(enrichmentPValThresh)
    maxResultsNow <- protEnrichRenderValue(maxResults)
    if (is.null(stringdbResultsNow) || nrow(stringdbResultsNow) == 0) {
      return(datatableFn(data.frame(
        Message = "STRING-DB analysis not yet implemented.",
        Note = "This tab will show protein-protein interaction network enrichment results.",
        Status = "Coming soon..."
      )))
    }

    tryCatch({
      currentResults <- stringdbResultsNow

      if (isTRUE(filterSignificantNow)) {
        currentResults <- currentResults |>
          dplyr::filter(p_value < enrichmentPValThreshNow)
      }

      if (nrow(currentResults) > maxResultsNow) {
        currentResults <- currentResults |>
          dplyr::slice_head(n = maxResultsNow)
      }

      datatableFn(
        currentResults,
        options = list(
          pageLength = 25,
          scrollX = TRUE,
          dom = "Bfrtip",
          buttons = c("copy", "csv", "excel")
        ),
        extensions = "Buttons"
      )
    }, error = function(e) {
      datatableFn(data.frame(Message = paste("STRING-DB Error:", e$message)))
    })
  })
}

renderProtEnrichStringDbPlot <- function(renderPlotlyFn = plotly::renderPlotly,
                                         plotLyFn = plotly::plot_ly,
                                         addTextFn = plotly::add_text) {
  renderPlotlyFn({
    plotLyFn() |>
      addTextFn(
        x = 0.5,
        y = 0.5,
        text = "STRING-DB coming soon",
        showlegend = FALSE
      )
  })
}

buildProtEnrichResultsDownloadFilename <- function(selectedContrast,
                                                   date = Sys.Date(),
                                                   prefix = "Enrichment_results") {
  # Before any differential analysis there is no comparison to name.
  if (!length(selectedContrast) || !nzchar(selectedContrast)) selectedContrast <- "no_run"
  contrastSafe <- gsub("[^A-Za-z0-9_.-]", "_", selectedContrast)
  paste0(prefix, "_", contrastSafe, "_", date, ".zip")
}

#' The download summary's lines for the selected comparison's directions not tested or with no list (KIT-215): the
#' no-list lines, then a section "## Not tested:"; NULL when there are none (the summary is then as before).
#' @noRd
protEnrichDownloadNotes <- function(notTested, noList, selectedContrast) {
  shown <- c(up = "up-regulated", down = "down-regulated")
  empty <- if (NROW(noList)) noList[noList$comparison %in% selectedContrast, , drop = FALSE]
  hit <- if (NROW(notTested)) notTested[notTested$comparison %in% selectedContrast, , drop = FALSE]
  lines <- character()
  if (NROW(empty)) {
    lines <- sprintf("%s, %s: no list (no protein passed the cutoffs)", empty$comparison, shown[empty$direction])
  }
  if (NROW(hit)) {
    lines <- c(lines, "", "## Not tested:", sprintf("%s, %s: %s", hit$comparison, shown[hit$direction],
      enrichmentNotTestedReason(hit$route, hit$proteins)))
  }
  if (length(lines)) paste(lines, collapse = "\n")
}

#' KIT-432 (plan 2c): the share sentence of the download summary for the selected comparison, from the run's recorded
#' `enrichment_coverage_share` ("<comparison>: <annotated> of <tested> (<percent> percent); ..."); NULL when the run
#' recorded none for it (a g:Profiler run, a run before the rule).
#' @noRd
protEnrichDownloadCoverageLine <- function(coverageShare, selectedContrast) {
  if (!is.character(coverageShare) || length(coverageShare) != 1L || is.na(coverageShare)) return(NULL)
  entries <- strsplit(coverageShare, "; ", fixed = TRUE)[[1L]]
  entry <- entries[startsWith(entries, paste0(selectedContrast, ": "))]
  if (!length(entry)) return(NULL)
  # DRAFT
  sprintf(paste("Tested proteins with a Gene Ontology annotation, comparison %s. The results describe these",
    "annotated proteins only."), entry[[1L]])
}

#' VAL-1204: the summary's line on the gene names taken from the FASTA, for the selected comparison, from the run's
#' recorded `enrichment_fasta_gene_names` ("<comparison>: query <n> of <m>, background <b> of <t>; ..."); NULL when the
#' run recorded none (a clusterProfiler run, a run before this record). A zero count is shown as zero.
#' @noRd
protEnrichDownloadFastaLine <- function(fastaGeneNames, selectedContrast) {
  if (!is.character(fastaGeneNames) || length(fastaGeneNames) != 1L || is.na(fastaGeneNames)) return(NULL)
  entries <- strsplit(fastaGeneNames, "; ", fixed = TRUE)[[1L]]
  entry <- entries[startsWith(entries, paste0(selectedContrast, ": "))]
  if (!length(entry)) return(NULL)
  # DRAFT WORDING (VAL-1204)
  if (grepl(": not known$", entry[[1L]])) {
    return(sprintf(paste("The number of gene names taken from the FASTA file is not known for comparison %s: the protein",
      "annotation was saved before this count existed. To count them, import the data again and run the steps again:",
      "after Quality Control, saving an unchanged design again does not look the annotation up."), # DRAFT
      sub(": not known$", "", entry[[1L]])))
  }
  sprintf("Gene names taken from the FASTA file because UniProt gave none, comparison %s.", entry[[1L]])
}

writeProtEnrichResultsDownloadArchive <- function(file,
                                                  selectedContrast,
                                                  methodInfo,
                                                  organismTaxid,
                                                  upCutoff,
                                                  downCutoff,
                                                  qCutoff,
                                                  gprofilerResults = NULL,
                                                  clusterprofilerResults = NULL,
                                                  stringdbResults = NULL,
                                                  tempDir = tempdir(),
                                                  writeTsvFn = readr::write_tsv,
                                                  writeLinesFn = writeLines,
                                                  # KIT-241: the zip package writes the archive itself (no external zip program, which the
                                                  # installed Windows application lacks); zipr stores each file under its base name, as -j
                                                  # did; flags stays in the seam's signature for the injected test doubles.
                                                  zipFn = \(zipfile, files, flags) zip::zipr(zipfile = zipfile, files = files),
                                                  sysTimeFn = Sys.time,
                                                  significanceRule = NULL,
                                                  notTested = NULL,
                                                  noList = NULL,
                                                  coverageShare = NULL,
                                                  fastaGeneNames = NULL,
                                                  correctionMethod = NULL,
                                                  # Said instead of the counts when no run has finished on the page.
                                                  notRunNote = NULL) {
  tryCatch({
    filesToZip <- character()

    if (!is.null(gprofilerResults) && nrow(gprofilerResults) > 0) {
      gprofilerFile <- file.path(tempDir, "gprofiler2_results.tsv")
      writeTsvFn(gprofilerResults, gprofilerFile)
      filesToZip <- c(filesToZip, gprofilerFile)
    }

    if (!is.null(clusterprofilerResults) && nrow(clusterprofilerResults) > 0) {
      clusterprofilerFile <- file.path(tempDir, "clusterProfileR_results.tsv")
      writeTsvFn(clusterprofilerResults, clusterprofilerFile)
      filesToZip <- c(filesToZip, clusterprofilerFile)
    }

    if (!is.null(stringdbResults) && nrow(stringdbResults) > 0) {
      stringdbFile <- file.path(tempDir, "stringdb_results.tsv")
      writeTsvFn(stringdbResults, stringdbFile)
      filesToZip <- c(filesToZip, stringdbFile)
    }

    summaryFile <- file.path(tempDir, "enrichment_analysis_summary.txt")
    stringdbLine <- "" # the notes below are appended to it (the STRING-DB count line is gone, A31)
    # KIT-215: the selected comparison's directions with no list, then the lists not tested, after the term counts.
    downloadNotes <- protEnrichDownloadNotes(notTested, noList, selectedContrast)
    if (!is.null(downloadNotes)) stringdbLine <- paste(stringdbLine, downloadNotes, sep = "\n")
    # KIT-432 (plan 2c): the selected comparison's annotated share, before the notes.
    shareLine <- protEnrichDownloadCoverageLine(coverageShare, selectedContrast)
    if (!is.null(shareLine)) stringdbLine <- paste(stringdbLine, shareLine, sep = "\n")
    # VAL-1204: the gene names taken from the FASTA, after the share.
    fastaLine <- protEnrichDownloadFastaLine(fastaGeneNames, selectedContrast)
    if (!is.null(fastaLine)) stringdbLine <- paste(stringdbLine, fastaLine, sep = "\n")
    not_run <- length(filesToZip) == 0L && !is.null(notRunNote)
    cp_only <- identical(methodInfo$method, "clusterprofiler") && is.null(gprofilerResults)
    gp_only <- identical(methodInfo$method, "gprofiler2") && is.null(clusterprofilerResults)
    summaryContent <- paste(
      "# MultiScholaR Enrichment Analysis Results",
      paste("Date:", sysTimeFn()),
      paste("Contrast:", selectedContrast),
      paste("Analysis Method:", methodInfo$method),
      paste("Organism:", methodInfo$species_name),
      paste("Taxonomy ID:", organismTaxid),
      "",
      "## Analysis Parameters:",
      paste("Up log2FC Cutoff:", upCutoff),
      paste("Down log2FC Cutoff:", downCutoff),
      # KIT-203 (OD9): on the clusterProfiler method the cutoff is named for both its uses, and the run's rule is
      # given. KIT-226 (VAL-196): on g:Profiler the cutoff applies to the service's adjusted p-value.
      if (identical(methodInfo$method, "clusterprofiler")) paste0("Significance cutoff: ", qCutoff, "\nSignificance: ",
        enrichmentSignificanceLabel(significanceRule)) else paste(c(paste("Adjusted p-value cutoff:", qCutoff),
        protEnrichCorrectionLine(methodInfo$method, correctionMethod)), collapse = "\n"),
      "",
      "## Results Summary:",
      if (not_run) notRunNote else paste(c(
        if (!cp_only) paste("gprofiler2 terms:", if (!is.null(gprofilerResults)) nrow(gprofilerResults) else 0),
        if (is.null(attr(clusterprofilerResults, "term_counts"))) {
          if (!gp_only) paste("clusterProfileR terms:", if (!is.null(clusterprofilerResults)) nrow(clusterprofilerResults) else 0)
        } else { # G1-17
          paste(protEnrichSignificantLines(attr(clusterprofilerResults, "term_counts"), protEnrichDirectionNotes(notTested,
            noList, selectedContrast, c(up = "Up list", down = "Down list"))), collapse = "\n")
        },
        stringdbLine), collapse = "\n"),
      "",
      "## Files Included:",
      if (length(filesToZip) > 0) paste("*", basename(filesToZip), collapse = "\n") else if (not_run) "* No result files." else
        "* No result files: there are no terms to save.",
      "",
      "Generated by MultiScholaR Enrichment Analysis Module",
      sep = "\n"
    )

    writeLinesFn(summaryContent, summaryFile)
    filesToZip <- c(filesToZip, summaryFile)

    if (length(filesToZip) > 0) {
      zipFn(zipfile = file, files = filesToZip, flags = "-j")
    } else {
      noteFile <- file.path(tempDir, "no_results.txt")
      writeLinesFn("No enrichment results available to download.", noteFile)
      zipFn(zipfile = file, files = noteFile, flags = "-j")
      filesToZip <- noteFile
    }

    invisible(list(
      status = "ok",
      files = filesToZip,
      zipfile = file
    ))
  }, error = function(e) {
    errorFile <- file.path(tempDir, "download_error.txt")
    writeLinesFn(paste("Error creating download:", e$message), errorFile)
    zipFn(zipfile = file, files = errorFile, flags = "-j")

    invisible(list(
      status = "error",
      files = errorFile,
      zipfile = file,
      error = e$message
    ))
  })
}

createProtEnrichCurrentAnalysisMethodReactive <- function(input,
                                                          enrichmentData,
                                                          supportedOrganismsFn,
                                                          reactiveFn = shiny::reactive,
                                                          reqFn = shiny::req,
                                                          resolveAnalysisMethodFn = resolveProtEnrichAnalysisMethod) {
  reactiveFn({
    reqFn(input$organism_taxid)

    methodState <- resolveAnalysisMethodFn(
      organismTaxid = input$organism_taxid,
      supportedOrganisms = supportedOrganismsFn()
    )

    enrichmentData$analysis_method <- methodState$analysisMethod
    enrichmentData$organism_supported <- methodState$organismSupported

    methodState$methodInfo
  })
}

createProtEnrichRawContrastNameReactive <- function(input,
                                                    workflowData = NULL,
                                                    globalEnv = NULL,
                                                    reactiveFn = shiny::reactive,
                                                    reqFn = shiny::req,
                                                    existsFn = exists,
                                                    getFn = get,
                                                    resolveRawContrastNameFn = resolveProtEnrichRawContrastName) {
  reactiveFn({
    reqFn(input$selected_contrast)

    contrastsTbl <- resolveProtEnrichContrastsTable(workflowData, globalEnv, existsFn, getFn)

    resolveRawContrastNameFn(input$selected_contrast, contrastsTbl)$rawContrastName
  })
}

#' Restore the enrichment results from the completed state (KIT-024): after an Open the tab holds no results although
#' the state carries the KIT-003 `EnrichmentResults`; on first use they are rebuilt into the per-contrast tables (and
#' saved display tables) exactly as the run builds them, by the core (`restoreWorkflowEnrichment`, KIT-107 D3).
#' F107-02: the tab starts with an empty list, so an empty holder counts as nothing restored (the start commit tested
#' for NULL, and the restore never ran after an Open).
#' @param enrichmentData The tab's reactive values.
#' @param workflowData The bus (its `state_manager`).
#' @param config The omic's `enrichment` group (`state_name`); the frame passes its own.
#' @return TRUE when restored, FALSE when nothing was needed or nothing was available.
#' @noRd
restoreProtEnrichResultsFromState <- function(enrichmentData, workflowData,
                                              config = omicGuiConfig("proteomics")$enrichment) {
  if (length(shiny::isolate(enrichmentData$all_enrichment_results))) return(FALSE)
  manager <- if (is.null(workflowData)) NULL else shiny::isolate(workflowData$state_manager)
  restored <- restoreWorkflowEnrichment(manager, config)
  if (is.null(restored)) return(FALSE)
  enrichmentData$all_enrichment_results <- restored$all_enrichment_results
  enrichmentData$enrichment_results_full <- restored$enrichment_results_full
  holdOmicEnrichOptionalFields(enrichmentData, restored) # KIT-215
  enrichmentData$analysis_complete <- TRUE
  TRUE
}

# ------------------------------------------------------------------------------------------------
# The page on the shared parts (utils_page_frame.R): the action bar's reasons, the result card and what the shell's next
# line reads. ALL WORDING BELOW IS A DRAFT FOR THE OWNER.
# ------------------------------------------------------------------------------------------------

#' The clock time of an event of this session (the run's end, the arrival of a differential analysis), for the card.
#' @noRd
omicEnrichNoteTime <- function(session, name) {
  if (!is.null(session) && is.environment(session$userData)) session$userData[[name]] <- sub("^0", "", format(Sys.time(), "%d %b %Y, %H:%M"))
  invisible(NULL)
}

#' TRUE when the organism box is on the page and holds nothing.
#' @noRd
omicEnrichPageNoOrganism <- function(value) !is.null(value) && !nzchar(trimws(value))

#' Why Run cannot be pressed, as one sentence, or NULL. The differential analysis the tab holds is checked as the press
#' checks it.
#' @noRd
omicEnrichRunReason <- function(session, input, tab, workflowData, background) {
  workflowData$state_update_trigger
  workflowData$tab_status
  workflowData$da_analysis_results_list
  if (is.function(background$changed)) background$changed()
  if (isTRUE(background$active)) return("The enrichment analysis is running.")
  busy <- workflowDaBusyText(workflowSessionRunningStep(session))
  if (!is.null(busy)) return(omicDaReasonWords(busy))
  if (is.null(tab$da_results_data)) return("There is no differential analysis to test yet.")
  if (omicEnrichPageEarlierTable(tab, workflowData)) {
    return("The differential analysis was made on an earlier table.")
  }
  if (omicEnrichPageNoOrganism(input$organism_taxid)) return("No organism is entered.")
  if (any(c(input$up_cutoff, input$down_cutoff) < 0, na.rm = TRUE)) return("A fold change cutoff is negative.")
  if (identical(input$annotation_source, "file") && is.null(input$annotation_file)) {
    "Choose your annotation file, or select UniProt (default)."
  }
}

#' The card's sentence for a run that did not finish.
#' @noRd
omicEnrichUnfinishedText <- function(error) {
  if (inherits(error, "workflow_enrichment_service")) return(omicEnrichUnreachableText())
  paste0("Not finished: ", sub("[. ]+$", "", conditionMessage(error)), ". No results were saved.")
}

#' The notice of a run that failed; an organism number the engine refused is said in plain words.
#' @noRd
omicEnrichErrorNotice <- function(message) {
  if (grepl("organism_taxid", message, fixed = TRUE)) {
    message <- "The organism must be a positive whole NCBI taxonomy number, for example 9606."
  }
  sprintf("Error in enrichment analysis: %s", message)
}

#' The status texts without their bracketed labels.
#' @noRd
omicEnrichPlainWords <- function(text) gsub("\\[(OK|WAITING|WARNING|NOT READY)\\] ?", "", text)

#' A comparison's name as the screen writes it.
#' @noRd
omicEnrichShownName <- function(name) gsub("_vs_", " vs ", name, fixed = TRUE)

#' The term tables' first columns, in the order a reader needs them; the List column says Up or Down. Every other column
#' follows, so none is lost.
#' @noRd
omicEnrichTermTable <- function(table) {
  if (!is.data.frame(table)) return(table)
  if (!is.null(table$directionality)) {
    words <- c(positive = "Up", up = "Up", negative = "Down", down = "Down")
    table$directionality <- unname(words[as.character(table$directionality)])
  }
  first <- intersect(c("term_name", "Description", "Significant", "directionality", "source", "p.adjust", "Count",
    "term_size", "term_id", "ID", "intersection", "geneID"), names(table))
  table[, c(first, setdiff(names(table), first)), drop = FALSE]
}

#' The headings of the term tables' columns, in the reader's words.
#' @noRd
omicEnrichTermHeadings <- function(names) {
  words <- c(term_name = "Term", Description = "Term", directionality = "List", source = "Source",
    p.adjust = "Adjusted p-value", Count = "Proteins in list", term_size = "Term size", term_id = "Term ID",
    ID = "Term ID", intersection = "Proteins", geneID = "Proteins")
  unname(ifelse(names %in% base::names(words), words[names], names))
}

#' The page's own style rules: one line for each row of the term tables, long protein lists cut short on screen (the
#' cell keeps its whole text, so copying and saving give all of it).
#' @noRd
omicEnrichCss <- function() {
  shiny::tags$style(shiny::HTML(paste(
    ".omic-bar [data-omic-why$='download_all_comparisons'] { position: absolute; width: 1px; height: 1px;",
    "overflow: hidden; clip: rect(0 0 0 0); white-space: nowrap; }",
    ".omic-enrich-results table.dataTable td { white-space: nowrap; max-width: 22em; overflow: hidden;",
    "text-overflow: ellipsis; }")))
}

#' What a figure shows, for a screen reader.
#' @noRd
omicEnrichPlotText <- function(tool, shown_name, counts) {
  found <- counts[[shown_name]]
  if (is.null(found)) return("No enrichment plot yet.")
  sprintf("Plot of the %s terms of %s: %d significant term%s.", tool, omicEnrichShownName(shown_name), found$total,
    if (found$total == 1L) "" else "s")
}

#' TRUE when the differential analysis the tab holds is no longer the current one of the table (the Run refuses it).
#' @noRd
omicEnrichPageEarlierTable <- function(tab, workflowData) {
  isDIAResultManifest(tab$da_results_data) && !omicEnrichManifestCurrent(workflowData, tab$da_results_data)
}

#' Which service gets which data, for the tool the organism leads to.
#' @param method The method information, or NULL while no organism is entered.
#' @noRd
omicEnrichDataSentText <- function(method) {
  if (is.null(method)) return("The tool and what it sends are named here once the organism is entered.")
  if (identical(method$method, "gprofiler2")) {
    return(paste("Needs the internet. The gene names of your listed proteins and of all tested proteins are sent to the",
      "g:Profiler web service. Intensities and sample names are not sent. This connection is not encrypted. If the",
      "project holds no annotation yet,",
      "your protein accessions are also sent to UniProt."))
  }
  paste("The test runs on this computer. If the project holds no annotation yet, your protein accessions are sent to",
    "UniProt to read their Gene Ontology terms (this needs the internet). With your own annotation file, nothing is sent.")
}

#' The terms of one comparison, as the card counts them.
#' @param shown `resolveProtEnrichSelectedContrastResults()`'s value.
#' @return A list: `total`, `up`, `down` (significant terms), `notes` (the lists not tested or empty) and
#'   `nothing_tested`.
#' @noRd
omicEnrichComparisonCounts <- function(shown, name, not_tested, no_list) {
  notes <- protEnrichDirectionNotes(not_tested, no_list, name, c(up = "Up list", down = "Down list"))
  tables <- Filter(function(x) is.data.frame(x) && nrow(x) > 0, list(shown$gprofilerResults, shown$clusterprofilerResults))
  term_counts <- attr(shown$clusterprofilerResults, "term_counts")
  count <- function(direction, words) {
    if (!is.null(term_counts)) return(as.integer(sum(term_counts[[direction]][["significant"]])))
    sum(vapply(tables, function(x) sum(x$directionality %in% words), integer(1)))
  }
  up <- count("up", c("up", "positive"))
  down <- count("down", c("down", "negative"))
  total <- if (!is.null(term_counts)) up + down else sum(vapply(tables, nrow, integer(1)))
  list(total = total, up = up, down = down, notes = unname(notes),
    nothing_tested = total == 0 && length(notes) == 2L)
}

#' The contrasts table of the differential analysis the tab holds; Design's only where that holds none.
#' @noRd
omicEnrichRunContrasts <- function(tab, workflowData) {
  tab$da_results_data$contrasts %||% resolveProtEnrichContrastsTable(workflowData)
}

#' "Both comparisons will be analysed: A, B." and its forms for one and for more.
#' @noRd
omicEnrichComparisonsText <- function(names, verb = "will be analysed") {
  if (!length(names)) return(NULL)
  lead <- if (length(names) == 1L) "1 comparison" else if (length(names) == 2L) "Both comparisons" else
    sprintf("All %d comparisons", length(names))
  sprintf("%s %s: %s.", lead, verb, paste(omicEnrichShownName(names), collapse = ", "))
}

#' TRUE when the tab shows results of a run that was not saved.
#' @noRd
omicEnrichPageUnsaved <- function(tab) {
  !isTRUE(tab$analysis_complete) && (!is.null(tab$gprofiler_results) || !is.null(tab$clusterprofiler_results) ||
    length(tab$all_enrichment_results) > 0L)
}

#' The page's state, from what the tab holds.
#' @return A list: `state` (the shell's words: not_ready, ready, running, done, refused), `variant` and `look` (the bar's
#'   and card's state).
#' @noRd
omicEnrichPageState <- function(input, tab, workflowData, background, reason, stale, unfinished, counts) {
  page <- function(state, look = state, variant = NULL) list(state = state, variant = variant, look = look)
  if (is.function(background$changed)) background$changed()
  if (isTRUE(background$active)) return(page("running"))
  if (!is.null(unfinished)) return(page("refused"))
  if (omicEnrichPageUnsaved(tab)) return(page("refused", "unsaved"))
  earlier_table <- !is.null(tab$da_results_data) && omicEnrichPageEarlierTable(tab, workflowData)
  if (earlier_table) return(page("not_ready", if (isTRUE(tab$analysis_complete)) "outdated" else "not_ready", "table"))
  if (stale) {
    # a new run needs the organism first
    if (omicEnrichPageNoOrganism(input$organism_taxid)) return(page("not_ready", "outdated", "organism"))
    return(page("ready", "outdated", "stale"))
  }
  if (isTRUE(tab$analysis_complete)) {
    if (length(counts) && all(vapply(counts, `[[`, logical(1), "nothing_tested"))) {
      return(page("done", "nothing", "nothing_tested"))
    }
    return(page("done"))
  }
  if (is.null(tab$da_results_data)) return(page("not_ready"))
  if (omicEnrichPageNoOrganism(input$organism_taxid)) return(page("not_ready", variant = "organism"))
  if (!is.null(reason)) page("not_ready") else page("ready")
}

#' The bar's word and sentence.
#' @noRd
omicEnrichBarStatus <- function(look, names, done_at) {
  switch(look,
    not_ready = omicBarStatusUi("not_ready"),
    ready = omicBarStatusUi("ready", paste("Not run yet.", omicEnrichComparisonsText(names))),
    running = omicBarStatusUi("running",
      "Running the enrichment analysis. To stop it, press Cancel in the message at the corner of the page."),
    refused = omicBarStatusUi("refused", "Nothing was saved. The reason is below."),
    unsaved = omicBarStatusUi("attention", "The results below were not saved. Press 'Run Enrichment Analysis' again.",
      "Not saved"),
    done = omicBarStatusUi("done", paste(c(paste0("Done", if (length(done_at)) paste0(" ", done_at), "."),
      omicEnrichComparisonsText(names, "analysed")), collapse = " ")),
    nothing = omicBarStatusUi("attention", "Finished, but nothing was tested."),
    outdated = omicBarStatusUi("attention", "The results below are out of date and cannot be downloaded.",
      "Out of date"))
}

#' The card of a run that did not finish: a plain sentence, with the engine's words under Details.
#' @noRd
omicEnrichRefusedCard <- function(text, earlier_results) {
  plain <- if (identical(text, omicEnrichUnreachableText())) {
    text
  } else if (grepl("organism_taxid", text, fixed = TRUE)) {
    paste("Not finished: nothing was saved. The organism must be a positive whole NCBI taxonomy number, for example",
      "9606. Correct it, then press 'Run Enrichment Analysis'.")
  } else paste("Not finished: nothing was saved. Check the settings, then press 'Run Enrichment Analysis' again.",
    "Details says what went wrong.")
  omicResultCard("refused", "Not done", body = shiny::tagList(shiny::tags$p(plain),
    if (earlier_results) shiny::tags$p("The results below are from the earlier run.")),
    details = if (!identical(plain, text)) shiny::tags$p(text))
}

#' What was done, for the comparison on screen, and the settings of that run.
#' @noRd
omicEnrichDoneCard <- function(shown_name, counts, used, method, extra = character()) {
  found <- counts[[shown_name]]
  if (is.null(found)) return(omicResultCard("done", "Enrichment finished"))
  organism <- if (!is.null(method)) paste0(method$species_name, if (length(used$organism_taxid) &&
      !grepl(used$organism_taxid, method$species_name, fixed = TRUE)) paste0(" (", used$organism_taxid, ")"))
  settings <- if (!is.null(used) && !is.null(method)) sprintf(paste("%s, %s; up list: log2 fold change above %s; down",
    "list: below minus %s; cutoff %s%s."), if (identical(method$method, "gprofiler2")) "g:Profiler" else
      "clusterProfiler", organism, protEnrichValue(used$up_cutoff), protEnrichValue(used$down_cutoff),
    protEnrichValue(used$q_cutoff), if (identical(method$method, "gprofiler2"))
      paste0("; ", sub("^Correction: ", "correction ", protEnrichCorrectionLine(method$method, used$correction_method) %||%
        "Correction: not recorded")) else paste0("; ", enrichmentSignificanceLabel(used$significance_rule)))
  notes <- shiny::tagList(lapply(c(found$notes, extra), shiny::tags$p))
  title <- omicEnrichShownName(shown_name)
  overview <- if (length(counts) > 1L) omicEnrichOverviewTable(counts)
  if (found$nothing_tested) {
    return(omicResultCard("attention", sprintf("%s: nothing could be tested", title), settings,
      shiny::tagList(notes, shiny::tags$p("This says nothing about the biology."), overview)))
  }
  if (found$total == 0) {
    return(omicResultCard("done", sprintf("%s: no significant term was found", title), settings,
      shiny::tagList(shiny::tags$p(paste0("The lists that were tested gave no term that passed the cutoff. This is a ",
        "valid result. If you did not expect it, check first that the organism is right", if (!is.null(organism))
          paste0(": ", organism), ".")), notes, overview)))
  }
  omicResultCard("done", sprintf("%s: %d significant term%s, %d for the up list and %d for the down list", title,
    found$total, if (found$total == 1L) "" else "s", found$up, found$down), settings, shiny::tagList(notes, overview))
}

#' One row for each comparison: its significant terms and what was not tested.
#' @noRd
omicEnrichOverviewTable <- function(counts) {
  cell <- shiny::tags$td
  shiny::tags$table(class = "table table-condensed", `aria-label` = "Overview of the comparisons",
    shiny::tags$thead(shiny::tags$tr(lapply(c("Comparison", "Significant terms up", "Significant terms down", "Note"), shiny::tags$th,
      scope = "col"))),
    shiny::tags$tbody(lapply(names(counts), function(name) shiny::tags$tr(cell(omicEnrichShownName(name)), cell(counts[[name]]$up),
      cell(counts[[name]]$down), cell(paste(counts[[name]]$notes, collapse = "; "))))))
}

#' The page's bar, button owners and card, and the state the shell's next line reads.
#' @param earlierRun,noDa The status text's two notes, read when the card needs them.
#' @noRd
registerOmicEnrichPage <- function(session, output, input, tab, workflowData, config, method, ran, stale, run_method,
                                   unfinished, background, selectedTab, earlierRun, noDa,
                                   fastaGeneNames = function() NULL, folder = NULL) {
  run_reason <- function() {
    # Sent again when a tab is opened: a change sent before the page holds the button is lost.
    if (!is.null(selectedTab)) selectedTab()
    omicEnrichRunReason(session, input, tab, workflowData, background)
  }
  run <- registerOmicAction(session, "run_enrichment_analysis", run_reason, omicEnrichRunLabel(), output,
    function(id, condition) if (!isTRUE(background$active)) omicEnrichSetRunEnabled(session, condition))
  # off before there is a result, and for results that are out of date (a run that did not finish keeps its note)
  no_download <- function() {
    if (stale()) return("The results are out of date: run the enrichment again.")
    if (is.function(background$changed)) background$changed()
    if (omicEnrichPageUnsaved(tab)) return(omicEnrichUnsavedRunText())
    if (!isTRUE(tab$analysis_complete) && is.null(unfinished())) {
      if (isTRUE(background$active)) "There is no result yet: the enrichment is still running." else
        "There is no result yet: run the enrichment first."
    }
  }
  registerOmicAction(session, "download_enrichment_results", no_download, omicEnrichDownloadLabel(), output)
  registerOmicAction(session, "download_all_comparisons", no_download, omicEnrichDownloadAllLabel(), output)
  # both are off for one reason: the bar shows it once (the second button's own sentence stays for screen readers)
  output$download_enrichment_results_why <- shiny::renderText({
    why <- no_download()
    if (!is.null(why)) paste("The two downloads are off.", why)
  })
  omicKeepWhyCurrent(output, "download_enrichment_results_why")

  comparisons <- shiny::reactive({
    held <- tab$contrasts_available
    if (is.null(held)) character() else as.character(held)
  })
  counts <- shiny::reactive({
    if (!isTRUE(tab$analysis_complete)) return(list())
    table <- omicEnrichRunContrasts(tab, workflowData)
    names <- comparisons()
    stats::setNames(lapply(names, function(name) omicEnrichComparisonCounts(
      resolveProtEnrichSelectedContrastResults(name, tab$all_enrichment_results, table), name,
      tab$enrichment_not_tested, tab$enrichment_no_list)), names)
  })
  page <- shiny::reactive(omicEnrichPageState(input, tab, workflowData, background, run(), isTRUE(stale()),
    unfinished(), counts()))

  # The next line's facts of this page.
  shiny::observe({
    value <- page()
    remedy <- if (value$state == "refused") {
      if (identical(unfinished(), omicEnrichUnreachableText())) "check your internet connection" else
        "read the reason below"
    }
    setOmicPageState(workflowData, "enrichment_analysis", Filter(Negate(is.null), list(state = value$state,
      button = omicEnrichRunLabel(), variant = value$variant, remedy = remedy)))
  })
  # The results have a place once there are results; the tool that ran opens its tab.
  shiny::observe({
    # sent again when a tab is opened, as the method's boxes are
    if (!is.null(selectedTab)) selectedTab()
    shown <- isTRUE(tab$analysis_complete) || !is.null(tab$gprofiler_results) || !is.null(tab$clusterprofiler_results)
    tryCatch(shiny::withReactiveDomain(session, shinyjs::toggle(id = "results_box", condition = shown)),
      error = function(e) logger::log_warn(paste("The results could not be shown or hidden:", conditionMessage(e))))
  })
  shiny::observeEvent(ran(), {
    used <- run_method(ran())$method
    if (!is.null(used)) shiny::updateTabsetPanel(session, "enrichment_method_tabs", selected = used)
  })
  registerOmicEnrichCutoffStart(session, output, input, workflowData, config, ran, stale, selectedTab)
  # VAL-1263: names looked up for every species wait for the organism's number. DRAFT WORDING FOR THE OWNER.
  output$organism_note <- shiny::renderUI({
    if (omicEnrichPageNoOrganism(input$organism_taxid) &&
        UNIPROT_OWN_ORGANISM_COLUMN %in% names(workflowData$uniprot_dat_cln)) {
      shiny::helpText(paste("Protein names were looked up for all species. Enter your organism's number here:",
        "enrichment then uses only the entries of that organism."))
    }
  })
  entered_method <- function() {
    if (omicEnrichPageNoOrganism(input$organism_taxid)) return(NULL)
    # a number that is no taxonomy number is refused by the run; the notes here just name no tool
    tryCatch(method(), error = function(e) NULL)
  }
  output$annotation_note <- shiny::renderUI({
    used <- entered_method()
    if (identical(used$method, "gprofiler2")) shiny::helpText(sprintf(
      "Not used for %s: g:Profiler has its own annotation.", used$species_name))
  })
  output$gprofiler_plot_about <- shiny::renderText(omicEnrichPlotText("g:Profiler", input$selected_contrast %||% "",
    counts()))
  output$clusterprofiler_plot_about <- shiny::renderText(omicEnrichPlotText("clusterProfiler",
    input$selected_contrast %||% "", counts()))
  # The one correction or rule that applies; both while the tool is not known.
  shiny::observe({
    if (!is.null(selectedTab)) selectedTab()
    used <- tryCatch(method()$method, shiny.silent.error = function(e) NULL, error = function(e) NULL)
    if (omicEnrichPageNoOrganism(input$organism_taxid)) used <- NULL
    tryCatch(shiny::withReactiveDomain(session, {
      shinyjs::toggle(id = "correction_box", condition = !identical(used, "clusterprofiler"))
      shinyjs::toggle(id = "rule_box", condition = !identical(used, "gprofiler2"))
    }), error = function(e) logger::log_warn(paste("The method's settings could not be changed:", conditionMessage(e))))
  })
  output$data_sent <- shiny::renderUI({
    used <- entered_method()
    shiny::helpText(omicEnrichDataSentText(used))
  })
  output$bar_status <- shiny::renderUI({
    state <- page()
    if (state$look == "ready" && isTRUE(background$cancelled)) {
      return(omicBarStatusUi("undone", "The run was cancelled. No result was kept.", "Cancelled"))
    }
    if (state$look %in% c("done", "nothing") && isTRUE(background$cancelled)) {
      at <- session$userData$omicEnrichDoneAt
      return(omicBarStatusUi("undone", sprintf("The last run was cancelled. The results are from %s.",
        if (length(at)) at else "an earlier run"), "Cancelled"))
    }
    omicEnrichBarStatus(state$look, comparisons(), session$userData$omicEnrichDoneAt)
  })
  output$enrich_card <- shiny::renderUI({
    state <- page()
    shown_name <- input$selected_contrast %||% ""
    again <- omicEnrichComparisonsText(comparisons())
    earlier <- function() earlierRun()
    paragraphs <- function(text) if (length(text)) lapply(strsplit(text, "\n", fixed = TRUE)[[1L]], shiny::tags$p)
    switch(state$look,
      not_ready = omicResultCard("none", body = if (identical(state$variant, "table")) {
          shiny::tags$p(protSessionAfterEnrichmentTexts()$enrichment_da_stale)
        } else if (is.null(tab$da_results_data)) {
          paragraphs(earlier() %||% noDa())
        } else shiny::tagList(paragraphs(earlier()), shiny::tags$p(again))),
      ready = omicResultCard("none", body = shiny::tagList(paragraphs(earlier()), shiny::tags$p(again))),
      running = omicResultCard("running", "Running the enrichment analysis"),
      refused = omicEnrichRefusedCard(unfinished(), isTRUE(tab$analysis_complete)),
      unsaved = omicResultCard("attention", "Not saved: these results are only on this page",
        body = shiny::tags$p(omicEnrichUnsavedRunText())),
      outdated = omicResultCard("attention", "Out of date: these results belong to an earlier differential analysis",
        body = shiny::tagList(
          if (length(session$userData$omicEnrichDoneAt)) shiny::tags$p(sprintf(
            "The results below were made at %s, before the present differential analysis.",
            session$userData$omicEnrichDoneAt)),
          shiny::tags$p(if (identical(state$variant, "table")) {
            protSessionAfterEnrichmentTexts()$enrichment_da_stale
          } else "Do not use them with the new analysis. The files of the earlier run stay in the project folder."))),
      {
        used <- ran()
        changed <- !is.null(used$organism_taxid) &&
          !identical(trimws(input$organism_taxid %||% ""), trimws(used$organism_taxid))
        cutoffs <- c("up_cutoff", "down_cutoff", "q_cutoff")
        cutoffs_changed <- any(vapply(cutoffs, function(name) !is.null(used[[name]]) &&
          !isTRUE(all.equal(as.numeric(input[[name]]), as.numeric(used[[name]]))), logical(1)))
        extra <- c(if (changed) omicEnrichOrganismChangedNotice(), if (cutoffs_changed) omicEnrichCutoffsChangedNotice(),
          protEnrichSmallListNotes(tab$enrichment_small_list, shown_name, c(up = "Up list", down = "Down list")),
          omicEnrichFastaStatusLine(fastaGeneNames(), shown_name),
          if (length(folder) && !isTRUE(counts()[[shown_name]]$nothing_tested))
            sprintf("Finished. Tables and plots are in %s.", folder))
        omicEnrichDoneCard(shown_name, counts(), used, run_method(used), extra)
      })
  })
  # The status text is read where "Details" is closed too.
  tryCatch(shiny::outputOptions(output, "enrichment_status", suspendWhenHidden = FALSE), error = function(error) NULL)
  invisible(page)
}

#' The notice of a loaded session, kept so that a page can add to it in the same notice (S-25)
#' @noRd
showOmicSessionLoadedNotice <- function(session, text, duration) {
  if (!is.null(session)) session$userData$omic_session_loaded <- list(text = text, duration = duration)
  shiny::showNotification(text, id = "omic_session_loaded", type = "message", duration = duration)
}

#' @noRd
addToOmicSessionLoadedNotice <- function(session, line) {
  notice <- session$userData$omic_session_loaded
  showOmicSessionLoadedNotice(session, paste(c(notice$text, line), collapse = "\n\n"), max(15, notice$duration))
}

#' The significance cutoff starts from the differential analysis's cutoff (S-25)
#'
#' The box is filled only while nobody has typed in it: with the cutoff of the run whose results are shown (a loaded
#' session keeps its run's value), else, and for results that are out of date, with the differential analysis's. A value
#' typed by hand stays; a session load starts over.
#' @param ran,stale The run whose results are shown, and whether they are out of date.
#' @noRd
registerOmicEnrichCutoffStart <- function(session, output, input, workflowData, config, ran, stale, selectedTab = NULL) {
  initial <- config$cutoffs$q$value
  held <- new.env(parent = emptyenv())
  held$sent <- numeric() # values sent to the box and not yet reported back by it
  held$seen <- FALSE
  typed <- shiny::reactiveVal(FALSE)
  loads <- shiny::reactiveVal(0L)
  held$replaced <- NULL # a typed value a load took away, until the load's notice names it
  start_over <- function() {
    box <- if (shiny::isolate(typed())) shiny::isolate(input$q_cutoff)
    held$replaced <- if (length(box) == 1L && is.finite(box)) box # an emptied box holds no value to name
    held$sent <- numeric()
    typed(FALSE)
  }
  same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b)))
  analysis_value <- function() {
    used <- workflowData$da_ui_params$q_value_threshold
    if (length(used) == 1L && is.finite(used)) used
  }
  shiny::observeEvent(list(workflowData$native_session_restored, workflowData$session_reloaded), {
    start_over()
    loads(loads() + 1L)
  }, ignoreInit = TRUE, priority = 10)
  # A change that is not the report of a value the page sent was typed by hand. The box's first report of its start
  # value is neither.
  shiny::observeEvent(input$q_cutoff, {
    first <- !held$seen
    held$seen <- TRUE
    reported <- which(vapply(held$sent, same, logical(1), input$q_cutoff))
    if (length(reported)) {
      held$sent <- held$sent[-seq_len(max(reported))]
    } else if (!(first && same(input$q_cutoff, initial))) typed(TRUE)
  }, priority = 5)
  shiny::observe({
    # sent again when a tab is opened: a change sent before the page holds the box is lost
    if (!is.null(selectedTab)) selectedTab()
    loads()
    shown <- ran()$q_cutoff
    value <- if (length(shown) && !isTRUE(stale())) shown else analysis_value() %||% initial
    if (!is.null(held$replaced)) {
      replaced <- held$replaced
      held$replaced <- NULL
      # without a value of its own the session's load only puts the box back to its start value
      sentence <- if (length(shown) || !is.null(analysis_value())) "was replaced by the loaded session's: the box now shows" else
        "was not kept: the box is back at its start value," # DRAFT
      if (!same(value, replaced)) addToOmicSessionLoadedNotice(session, sprintf(
        "The significance cutoff you had typed on the Enrichment page (%s) %s %s.",
        protEnrichValue(replaced), sentence, protEnrichValue(value)))
    }
    if (typed() || same(value, shiny::isolate(input$q_cutoff) %||% initial)) return()
    held$sent <- c(held$sent, value)
    shiny::updateNumericInput(session, "q_cutoff", value = value)
  })
  output$da_threshold_note <- shiny::renderUI({
    used <- analysis_value()
    if (is.null(used)) return(NULL)
    matches <- same(used, input$q_cutoff %||% initial)
    if (matches && typed()) return(NULL) # typed by hand: not "taken from" anywhere
    shiny::helpText(if (matches) "Taken from the differential analysis." else
      sprintf("Your differential analysis used %s.", protEnrichValue(used))) # DRAFT
  })
}
