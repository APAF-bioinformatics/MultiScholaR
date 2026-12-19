# The integration Enrichment tab's native plot (VAL-1215 (3)): the stored answer drawn by the package's per-omic
# `plotEnrichmentBarplot` through a thin adapter, and saved as PDF and PNG with the terms table. Mocked STRING only; no
# live call, no key in the plot or the files.

# The fixtures of the integration enrichment tests, taken as they are (their top-level definitions only).
epBorrow <- function(file, env = parent.frame()) {
    for (expr in parse(testthat::test_path(file))) {
        if (is.call(expr) && identical(expr[[1L]], as.name("<-"))) eval(expr, envir = env)
    }
    invisible(NULL)
}
epBorrow("test-integration-enrichment.R")

# Fourteen terms below the threshold in two categories, whose FDR rises with the term number and whose score rises with it
# too (so the FDR order and the score order pick different terms), one above the threshold, and a Publications term with
# the best FDR of all. Term 3 is "both ends"; odd terms are "top", even ones "bottom".
epAnswer <- function() {
    n <- 14L
    category <- c(rep(c("Process", "Function"), length.out = n), "Process", "Publications")
    direction <- c(ifelse(seq_len(n) %% 2L == 1L, "top", "bottom"), "top", "top")
    direction[3L] <- "both ends"
    intStringAnswer(category, paste0("T", seq_along(category)), c(paste("term", seq_len(n)), "term not significant", "a publication"),
        enrichmentScore = c(seq_len(n), 9, 10), falseDiscoveryRate = c(0.0001 * seq_len(n), 0.2, 1e-9), direction = direction)
}
epValue <- function(text = epAnswer(), database = "string", ...) {
    list(database = database, factor = "Factor1", view = "proteomics", terms = integrationStringTermsTable(text), ...)
}
epPathways <- function(direction, p = 0.01, raw = seq_along(direction) * 1e-4) {
    data.frame(ID = paste0("hsa", sprintf("%02d", seq_along(direction))), Description = LETTERS[seq_along(direction)], setSize = 10L,
        Direction = direction, pvalue = raw, p.adjust = p, stringsAsFactors = FALSE)
}
epFills <- function(plot) unique(ggplot2::ggplot_build(plot)$data[[1L]]$fill)

test_that("VAL-1215 (3): the plot is the package's bar plot of the stored STRING answer, the best terms by FDR over all categories, no publications", {
    plot <- integrationEnrichmentPlot(epValue())
    expect_s3_class(plot, "ggplot")
    shown <- as.character(plot$data$term)
    # the ten of smallest FDR (terms 1 to 10, both categories); the score rule would have drawn terms 5 to 14
    expect_length(shown, INTEGRATION_ENRICHMENT_PLOT_TOP_TERMS)
    expected <- paste0("term ", 1:10, " [", rep(c("Process", "Function"), 5L), "]")
    expect_setequal(shown, expected)
    expect_false(any(grepl("publication|not significant|term 1[1-4]", shown)))
    group <- stats::setNames(as.character(plot$data$gene_set), shown)
    expect_identical(unname(group["term 1 [Process]"]), "Positive")
    expect_identical(unname(group["term 2 [Function]"]), "Negative")
    expect_identical(unname(group["term 3 [Process]"]), "Both")
    expect_s3_class(plot$layers[[1L]]$geom, "GeomBar")
    expect_no_error(ggplot2::ggplot_build(plot))
    # equal FDR: the larger enrichment score, then the term ID
    tie <- integrationStringTermsTable(intStringAnswer(c("Process", "Process", "Function"), c("T9", "T2", "T1"), c("low", "high", "same"),
        c(1, 5, 5), c(0.001, 0.001, 0.001)))
    table <- integrationEnrichmentPlotTable(list(database = "string", terms = tie))
    expect_identical(sub(" \\[.*$", "", table$term), c("same", "high", "low"))
})

test_that("VAL-1215 (3): a KEGG or Reactome table is drawn by the same function, ranked by adjusted p then raw p then ID", {
    terms <- epPathways(c("Up", "Down", "Up", "Up"), p = c(0.01, 0.02, 0.03, 0.9))
    plot <- integrationEnrichmentPlot(list(database = "kegg", factor = "Factor1", view = "metabolomics", terms = terms))
    expect_s3_class(plot, "ggplot")
    expect_setequal(as.character(plot$data$term), c("A [KEGG]", "B [KEGG]", "C [KEGG]"))
    gsea <- terms[c("ID", "Description", "setSize", "pvalue", "p.adjust")]
    gsea$NES <- c(2, -1.5, 1, 1)
    plot <- integrationEnrichmentPlot(list(database = "reactome", factor = "Factor1", view = "lipidomics", terms = gsea))
    expect_setequal(as.character(plot$data$gene_set), c("Positive", "Negative"))
    # twelve pathways with the same adjusted p: the ten of smallest raw p are drawn (the raw p falls with the letter, reversed)
    many <- epPathways(rep("Up", 12L), p = 0.01, raw = rev(seq_len(12L)) * 1e-4)
    table <- integrationEnrichmentPlotTable(list(database = "kegg", terms = many))
    expect_setequal(sub(" \\[KEGG\\]$", "", table$term), LETTERS[3:12])
})

test_that("VAL-1215 (3): nothing to draw gives no plot", {
    none <- intStringAnswer("Publications", "P1", "only a publication", 3, 0.001)
    expect_null(integrationEnrichmentPlot(epValue(none)))
    expect_null(integrationEnrichmentPlot(list(database = "kegg", factor = "F", view = "v", terms = integrationEnrichmentEmptyTerms())))
    expect_match(integrationGuiTexts()[["enrich_plot_none"]], "Publications")
})

test_that("VAL-1215 (3): the colours are named by direction, whichever directions are present", {
    colours <- INTEGRATION_ENRICHMENT_PLOT_COLOURS
    pathway <- function(direction) integrationEnrichmentPlot(list(database = "kegg", factor = "F", view = "v",
        terms = epPathways(direction)))
    # a pathway table with one direction only: its own colour, never the first colour of the list
    expect_setequal(epFills(pathway(c("Down", "Down"))), unname(colours["Negative"]))
    expect_setequal(epFills(pathway("Up")), unname(colours["Positive"]))
    # STRING: Negative and Both only, then Positive and Both only
    string <- function(direction) integrationEnrichmentPlot(epValue(intStringAnswer("Process", paste0("T", seq_along(direction)),
        paste("term", seq_along(direction)), seq_along(direction), rep(0.001, length(direction)), direction)))
    expect_setequal(epFills(string(c("bottom", "both ends"))), unname(colours[c("Negative", "Both")]))
    expect_setequal(epFills(string(c("top", "both ends"))), unname(colours[c("Positive", "Both")]))
})

test_that("VAL-1215 (3): two terms with the same first seven words are two bars with their own directions", {
    base <- "regulation of release of sequestered calcium ion"
    answer <- intStringAnswer(c("Process", "Process"), c("GO:1", "GO:2"), paste(base, c("into cytosol", "by reticulum")), c(2, 1),
        c(0.001, 0.002), direction = c("top", "bottom"))
    plot <- integrationEnrichmentPlot(epValue(answer))
    expect_equal(nrow(plot$data), 2L)
    expect_false(anyDuplicated(as.character(plot$data$term)) > 0L)
    expect_true(all(grepl("GO:[12]", as.character(plot$data$term))))
    group <- stats::setNames(as.character(plot$data$gene_set), as.character(plot$data$term))
    expect_identical(unname(group[grepl("GO:1", names(group))]), "Positive")
    expect_identical(unname(group[grepl("GO:2", names(group))]), "Negative")
    expect_false("Both" %in% group)
})

test_that("VAL-1215 (3): a direction that cannot be read is never Both; it is not drawn and is counted", {
    answer <- intStringAnswer(c("Process", "Process", "Process"), c("T1", "T2", "T3"), c("one", "two", "three"), 1:3,
        rep(0.001, 3L), direction = c("sideways", "both ends", "top"))
    table <- integrationEnrichmentPlotTable(epValue(answer))
    expect_identical(attr(table, "unplaced"), 1L)
    expect_setequal(table$gene_set, c("Both", "Positive"))
    # a rank direction other than -1 does not read "top" as Positive
    other <- integrationEnrichmentPlotTable(epValue(answer, service = list(rank_direction = 1L)))
    expect_identical(other$gene_set, "Both")
    expect_identical(attr(other, "unplaced"), 2L)
    # NES of 0 or NA, a missing direction, and a table with neither column
    gsea <- epPathways(c("Up", "Up", "Up"))[c("ID", "Description", "pvalue", "p.adjust")]
    gsea$NES <- c(0, NA, 2)
    table <- integrationEnrichmentPlotTable(list(database = "kegg", terms = gsea))
    expect_identical(table$gene_set, "Positive")
    expect_identical(attr(table, "unplaced"), 2L)
    expect_null(integrationEnrichmentPlotTable(list(database = "kegg", terms = gsea[c("ID", "Description", "pvalue", "p.adjust")])))
    expect_null(integrationEnrichmentPlotTable(list(database = "kegg", terms = epPathways(c(NA, "sideways")))))
})

test_that("VAL-1215 (3): the plot's height grows with its bars; the title names the test, the adjustment and the route; texts are as written", {
    expect_gt(integrationEnrichmentPlotHeight(30L), integrationEnrichmentPlotHeight(10L))
    expect_gte(72 * integrationEnrichmentPlotHeight(10L) / 10L, 20)
    expect_lte(integrationEnrichmentPlotHeight(500L), 24)
    texts <- integrationGuiTexts()
    title <- function(...) integrationEnrichmentPlotTitle(list(database = "kegg", factor = "F", view = "v", ...), texts)
    expect_false(identical(title(test = "camera"), title()))
    expect_match(title(), "pre-ranked")
    expect_match(title(test = "permutation"), "permutation")
    expect_match(title(test = "camera", design_detail = list(x = 1)), "adjusted for removed RUV factors")
    expect_false(grepl("adjusted for removed", title(test = "camera")))
    expect_match(integrationEnrichmentPlotTitle(epValue(reference_route = list(a = 1)), texts), "reference organism route")
    expect_false(grepl("reference organism", integrationEnrichmentPlotTitle(epValue(), texts)))
    expect_identical(texts[["enrich_plot_axis"]], "-log10 adjusted p-value")
    plot <- integrationEnrichmentPlot(epValue())
    axis <- if (exists("get_labs", asNamespace("ggplot2"))) ggplot2::get_labs(plot)$x else plot$labels$x
    expect_identical(as.character(axis), texts[["enrich_plot_axis"]])
    expect_match(texts[["enrich_plot_note"]], "Positive.*Negative.*Both")
    expect_match(texts[["enrich_plot_note"]], "-log10 of the\\s+adjusted p-value|-log10 of the adjusted p-value")
})

test_that("VAL-1215 (3): saving writes the terms table, a PDF and a PNG into the results folders, from the stored answer, with no key", {
    paths <- intEnrProject()
    fixture <- intEnrModel(paths)
    intEnrLocalString(epAnswer())
    request <- list(factor = "Factor1", view = "proteomics", database = "string")
    run <- runIntegrationEnrichment(fixture$manager, request, api_key = SENTINEL_KEY, query = intEnrQuery)
    # the save makes no call: every network call now fails
    localNetworkFailure()
    display <- integrationSaveEnrichment(fixture$manager, run, paths)
    expect_length(display$tables, 1L)
    expect_length(display$figures, 2L)
    expect_setequal(tools::file_ext(display$figures), c("pdf", "png"))
    expect_identical(tools::file_path_sans_ext(display$figures[[1L]]), tools::file_path_sans_ext(display$figures[[2L]]))
    tables <- file.path(paths$mofa_tables_dir, display$tables)
    pdf <- file.path(paths$mofa_plots_dir, display$figures[tools::file_ext(display$figures) == "pdf"])
    png <- file.path(paths$mofa_plots_dir, display$figures[tools::file_ext(display$figures) == "png"])
    expect_true(all(file.exists(c(tables, pdf, png))))
    expect_identical(rawToChar(readBin(pdf, "raw", 4L)), "%PDF")
    expect_identical(readBin(png, "raw", 4L), as.raw(c(0x89, 0x50, 0x4e, 0x47)))
    saved <- utils::read.delim(tables, check.names = FALSE, stringsAsFactors = FALSE)
    expect_false("Publications" %in% saved$category)
    expect_false(any(c("proteinIDs", "proteinLabels") %in% names(saved)))
    expect_length(intEnrFilesHoldingKey(c(paths$mofa_tables_dir, paths$mofa_plots_dir)), 0L)
    # saved again: the same files
    again <- integrationSaveEnrichment(fixture$manager, run, paths)
    expect_identical(sort(again$figures), sort(display$figures))
})

test_that("D-1: a long enrichment plot title is wrapped and anchored to the whole plot, so no part is cut at the saved edge", {
    value <- epValue(reference_route = list(a = 1))
    value$view <- "proteomics with a long view name that is typed by the user"
    full <- integrationEnrichmentPlotTitle(value, integrationGuiTexts())
    expect_gt(nchar(full), INTEGRATION_ENRICHMENT_PLOT_TITLE_WIDTH)
    plot <- integrationEnrichmentPlot(value)
    title <- as.character(if (exists("get_labs", asNamespace("ggplot2"))) ggplot2::get_labs(plot)$title else plot$labels$title)
    lines <- strsplit(title, "\n", fixed = TRUE)[[1L]]
    expect_gt(length(lines), 1L)
    expect_lte(max(nchar(lines)), INTEGRATION_ENRICHMENT_PLOT_TITLE_WIDTH)
    expect_identical(paste(lines, collapse = " "), full)
    expect_identical(plot$theme$plot.title.position, "plot")
    expect_identical(INTEGRATION_ENRICHMENT_PLOT_VERSION, 3L)
})
