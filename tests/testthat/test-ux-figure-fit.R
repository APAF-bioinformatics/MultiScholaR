# Long names stay readable: the heat map's title on screen, and the rows of the normalisation figures.

test_that("a long title is broken into lines that fit, without losing a character", {
    title <- paste("Top 50 differentially expressed genes: Sera_heat_inactivated_donor_serum_vs_RPMI_glucose_limited",
        "\nValues shown: corrected for display only", sep = "")
    lines <- omicsWrapText(title, 30, nchar)
    expect_true(all(nchar(lines) <= 30))
    expect_identical(gsub("[ \n]", "", paste(lines, collapse = "")), gsub("[ \n]", "", title))
    expect_identical(omicsWrapText("abcdefghij", 4, nchar), c("abcd", "efgh", "ij"))
    expect_identical(omicsWrapText("Top 3\nshort", 30, nchar), c("Top 3", "short"))
})

test_that("a title too long for the picture is drawn apart and wrapped, and the stored heat map keeps its own", {
    testthat::skip_if_not_installed("ComplexHeatmap")
    title <- paste("Top 3 differentially expressed genes:", strrep("very_long_group_name_", 8L))
    heatmap <- ComplexHeatmap::Heatmap(matrix(stats::rnorm(12L), 3L, dimnames = list(c("a", "b", "c"), paste0("s", 1:4))),
        column_title = title)
    grDevices::pdf(NULL, width = 6, height = 6)
    withr::defer(grDevices::dev.off())
    drawn <- omicsDrawHeatmap(heatmap)
    expect_true(drawn@ht_list_param$merge_legends)
    expect_length(drawn@ht_list[[1L]]@column_title, 0L)
    expect_identical(heatmap@column_title, title)
})

test_that("a heat map title that fits is drawn as ComplexHeatmap draws it", {
    testthat::skip_if_not_installed("ComplexHeatmap")
    heatmap <- ComplexHeatmap::Heatmap(matrix(stats::rnorm(12L), 3L, dimnames = list(c("a", "b", "c"), paste0("s", 1:4))),
        column_title = "Top 3")
    grDevices::pdf(NULL, width = 6, height = 6)
    withr::defer(grDevices::dev.off())
    device <- grDevices::dev.cur()
    drawn <- omicsDrawHeatmap(heatmap, list(), keep_if_fits = TRUE)
    expect_identical(drawn@ht_list[[1L]]@column_title, "Top 3")
    expect_identical(grDevices::dev.cur(), device)
})

test_that("a figure title is wrapped only when it does not fit the file", {
    pairs <- data.frame(pearson_correlation = seq(0.9, 0.99, length.out = 30L))
    short <- trxPearsonPlot(pairs, "Sample correlation: tmm")
    expect_identical(omicsFitFigureTitle(short, 7, 6), short)
    long <- omicsFitFigureTitle(trxPearsonPlot(pairs, "Sample correlation: after TMM (no unwanted variation removed)"), 7, 6)
    expect_match(long$labels$title, "\n", fixed = TRUE)
    expect_identical(gsub("[ \n]", "", long$labels$title), gsub(" ", "", "Sample correlation: after TMM (no unwanted variation removed)"))
})
