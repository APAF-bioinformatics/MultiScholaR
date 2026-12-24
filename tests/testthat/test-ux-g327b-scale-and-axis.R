# G3-27 follow-on: the PCA states the scale of its values and the correlation axis starts at the lowest value.

g327bLipid <- function(logged) {
    values <- matrix(c(9000, 9100, 9200, 9050, 500, 700, 650, 600, 20000, 21000, 25000, 22000, 80, 90, 85, 95), 4L,
        dimnames = list(NULL, paste0("S", 1:4)))
    if (logged) values <- log2(values)
    table <- tibble::as_tibble(cbind(data.frame(id = paste0("L", 1:4)), as.data.frame(values)))
    object <- methods::new("LipidomicsAssayData", lipid_data = list(A = table), lipid_id_column = "id",
        design_matrix = data.frame(Run = paste0("S", 1:4), group = c("a", "a", "b", "b")), sample_id = "Run",
        group_id = "group")
    if (logged) object@args$log_transformed <- TRUE
    object
}

test_that("the lipid PCA says whether its values are log2", {
    caption <- function(logged) suppressWarnings(suppressMessages(plotPca(g327bLipid(logged), grouping_variable = "group",
        shape_variable = NULL, title = "")))$A$labels$caption
    expect_match(caption(TRUE), "Values: log2.", fixed = TRUE)
    expect_match(caption(FALSE), "Values: as imported (the app has not log2 transformed them).", fixed = TRUE)
})

test_that("a protein or peptide table is called log2 only when its values can be", {
    expect_identical(pcaScaleFromValues(matrix(c(12, 25, NA, 30))), "Values: log2 intensities.")
    expect_identical(pcaScaleFromValues(matrix(c(12000, 25, NA))), "Values: intensities, not log2 transformed.")
})

test_that("the correlation axis starts at the lowest value, which the figure states", {
    plot <- suppressWarnings(suppressMessages(plotPearson(g327bLipid(TRUE), correlation_group = "group",
        tech_rep_remove_regex = NA_character_)))$A
    lowest <- min(plot$data$pearson_correlation, na.rm = TRUE)
    built <- ggplot2::ggplot_build(plot)
    expect_identical(plot$labels$caption, sprintf("Lowest correlation: %.3f.", lowest))
    expect_equal(built$layout$panel_scales_x[[1L]]$limits, c(min(floor(lowest * 100) / 100, 0.99), 1))
})
