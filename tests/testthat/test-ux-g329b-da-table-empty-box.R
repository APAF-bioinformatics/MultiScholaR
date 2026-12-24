# An emptied "Max Rows" box on the results table is not an error.

test_that("the results table is drawn when the row limit box is empty", {
    results <- data.frame(id = c("a", "b"), comparison = "x", friendly_name = "x", assay = "A", logFC = c(1, -1),
        raw_pvalue = c(0.01, 0.2), fdr_qvalue = c(0.02, 0.3), significant = c("yes", "no"))
    columns <- list(id = "id", label = "id", fold_change = "logFC", pvalue = "raw_pvalue", significance = "fdr_qvalue")
    widget <- omicDaTableWidget(results, "x", "All", "all", 0.05, 1, NA_real_, columns)
    expect_identical(nrow(widget$x$data), 2L)
})
