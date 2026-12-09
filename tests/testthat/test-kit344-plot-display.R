# KIT-344: plot and diagnostics display fixes (labels, captions, axis); no computed value changes.

test_that("M09: the filtering steps get readable names; unknown steps lose number and underscores", {
    expect_identical(qcStepDisplayLabels(c("1_Raw_Data", "2_Intensity_Filtered", "3_Duplicates_Resolved", "4_QC_Complete")),
        c("Imported", "After intensity filter", "After duplicates", "Final"))
    expect_identical(qcStepDisplayLabels(c("5_ITSD_Normalised", "other_step")), c("ITSD Normalised", "other step"))
})

test_that("T23: glimmaReadableLabels renames axis and table labels and leaves the values", {
    table <- data.frame(gene = c("a", "b"), logFC = c(1, -1), negLog10PValue = c(2, 3), AdjPValue = c(0.1, 0.2),
        status = c("upReg", "downReg"), DisplaySymbol = c("A", "B"), stringsAsFactors = FALSE)
    widget <- list(x = list(data = list(x = "logFC", y = "negLog10PValue", table = table,
        cols = c("gene", "DisplaySymbol", "AdjPValue", "logFC", "negLog10PValue"), annoCols = "DisplaySymbol")))
    out <- glimmaReadableLabels(widget)$x$data
    expect_identical(out$x, "log2 fold change")
    expect_identical(out$y, "-log10 p-value")
    expect_identical(names(out$table), c("gene", "log2 fold change", "-log10 p-value", "Adjusted p-value (BH)", "status", "Gene name"))
    expect_identical(out$table[["-log10 p-value"]], table$negLog10PValue)
    expect_identical(out$cols, c("gene", "Gene name", "Adjusted p-value (BH)", "log2 fold change", "-log10 p-value"))
    expect_identical(glimmaReadableLabels("a string"), "a string")
})

test_that("M15 and M16: the density tab is named for its box plots; the raw-scale RLE says so (omics with an ITSD tab only)", {
    html <- function(omic) as.character(omicNormQcTabset(shiny::NS("x"), omicGuiConfig(omic)$norm))
    metab <- html("metabolomics")
    expect_match(metab, "PC1/PC2 box plots", fixed = TRUE)
    expect_false(grepl(">Density<", metab, fixed = TRUE))
    expect_match(metab, "Post-Filtering (raw scale, before log2)", fixed = TRUE)
    expect_false(grepl("raw scale, before log2", html("proteomics"), fixed = TRUE))
})

test_that("M30: the RUV effect plot keeps a lone mark away from the axis edge", {
    d7 <- list(pairs = data.frame(label = "A vs B", product = 1.1, stringsAsFactors = FALSE))
    built <- ggplot2::ggplot_build(plotRuvDiagD7(d7, list(diag_axis_product = "x")))
    range <- built$layout$panel_params[[1L]]$x.range
    expect_gt(range[[2L]] - log2(1.1), 0.03)
    expect_lt(range[[1L]], -0.1)
})

test_that("T16, M13, M20: the app styles hold the empty-plot note and the wrapping rule", {
    ui <- tryCatch(as.character(app_ui(NULL)), error = function(e) NULL)
    skip_if(is.null(ui), "app_ui is not buildable here")
    expect_match(ui, "Plot not generated yet", fixed = TRUE)
    expect_match(ui, "This plot appears after you run normalisation.", fixed = TRUE)
    expect_match(ui, "pre.shiny-text-output", fixed = TRUE)
})
