# The app's differential heat maps stack their legends in one column: side by side, the titles ran into each other in the
# running app ("Z-score (per geneGroup").

test_that("the app draws a heat map with its legends in one column", {
    testthat::skip_if_not_installed("ComplexHeatmap")
    heatmap <- ComplexHeatmap::Heatmap(matrix(stats::rnorm(12L), 3L, dimnames = list(c("a", "b", "c"), paste0("s", 1:4))),
        name = "Z-score (per protein)",
        top_annotation = ComplexHeatmap::HeatmapAnnotation(Group = c("A", "A", "B", "B")))
    grDevices::pdf(NULL)
    withr::defer(grDevices::dev.off())
    drawn <- omicsDrawHeatmap(heatmap)
    expect_true(drawn@ht_list_param$merge_legends)
    expect_null(omicsDrawHeatmap(NULL))
    expect_identical(omicsDrawHeatmap("message"), "message")
})
