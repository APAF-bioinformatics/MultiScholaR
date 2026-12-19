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

# Seven Process terms under the threshold (the plot keeps the five of largest score), one above it, a Publications term
# with the best score and FDR, and a KEGG term that goes the other way.
epAnswer <- function() {
    category <- c(rep("Process", 7L), "Process", "Publications", "KEGG")
    intStringAnswer(category, paste0("T", seq_along(category)), c(paste("process term", 1:7), "process term 8 not significant",
        "a publication", "Glycolysis"), enrichmentScore = c(7:1, 9, 10, 2), falseDiscoveryRate = c(rep(0.001, 7L), 0.2, 1e-9, 0.01),
        direction = c(rep("top", 6L), "both ends", "top", "top", "bottom"))
}
epValue <- function(text = epAnswer(), database = "string") {
    list(database = database, factor = "Factor1", view = "proteomics", terms = integrationStringTermsTable(text))
}

test_that("VAL-1215 (3): the plot is the per-omic bar plot of the stored STRING answer, top terms per category, no publications", {
    plot <- integrationEnrichmentPlot(epValue())
    expect_s3_class(plot, "ggplot")
    shown <- as.character(plot$data$term)
    # five of the seven Process terms (by score), the KEGG term; the unsignificant term and the publication are not drawn
    expect_length(shown, 6L)
    expect_true(all(grepl("\\[(Process|KEGG)\\]$", shown)))
    expect_false(any(grepl("publication|not significant", shown)))
    expect_true("Glycolysis [KEGG]" %in% shown)
    expect_true(all(paste0("process term ", 1:5, " [Process]") %in% shown))
    # STRING's direction, as the per-omic plot's three groups; the helper's own default colours
    expect_setequal(as.character(plot$data$gene_set), c("Positive", "Negative"))
    expect_identical(plot$data$gene_set[plot$data$term == "Glycolysis [KEGG]"], factor("Negative", levels = levels(plot$data$gene_set)))
    expect_s3_class(plot$layers[[1L]]$geom, "GeomBar")
    expect_no_error(ggplot2::ggplot_build(plot))
})

test_that("VAL-1215 (3): a KEGG or Reactome table is drawn by the same function, with its own direction", {
    terms <- data.frame(ID = paste0("hsa", 1:4), Description = c("A", "B", "C", "D"), setSize = 10L, Direction = c("Up", "Down", "Up", "Up"),
        pvalue = c(0.001, 0.002, 0.003, 0.4), p.adjust = c(0.01, 0.02, 0.03, 0.9), stringsAsFactors = FALSE)
    plot <- integrationEnrichmentPlot(list(database = "kegg", factor = "Factor1", view = "metabolomics", terms = terms))
    expect_s3_class(plot, "ggplot")
    expect_setequal(as.character(plot$data$term), c("A [KEGG]", "B [KEGG]", "C [KEGG]"))
    gsea <- terms[c("ID", "Description", "setSize", "p.adjust")]
    gsea$NES <- c(2, -1.5, 1, 1)
    plot <- integrationEnrichmentPlot(list(database = "reactome", factor = "Factor1", view = "lipidomics", terms = gsea))
    expect_setequal(as.character(plot$data$gene_set), c("Positive", "Negative"))
})

test_that("VAL-1215 (3): nothing to draw gives no plot", {
    none <- intStringAnswer("Publications", "P1", "only a publication", 3, 0.001)
    expect_null(integrationEnrichmentPlot(epValue(none)))
    expect_null(integrationEnrichmentPlot(list(database = "kegg", factor = "F", view = "v", terms = integrationEnrichmentEmptyTerms())))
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
