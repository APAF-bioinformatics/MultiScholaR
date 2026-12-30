# G2-09: with a tibble design matrix (Normalisation Method "None") the lipid and metabolite heat map and interactive
# volcano are drawn. G2-10: a feature without a value in a compared group no longer removes the interactive volcano.

g209Case <- function(omic) {
    set.seed(2L)
    values <- matrix(stats::rnorm(20L * 6L, 20, 1), 20L, 6L, dimnames = list(NULL, paste0("S", 1:6)))
    values[5:8, 4:6] <- values[5:8, 4:6] + 8 # four real differences, so the heat map has rows
    values[1:2, 4:6] <- NA # not measured in group B: these two cannot be tested
    table <- data.frame(id = paste0("F", 1:20), name = paste("Feature", 1:20), values)
    design <- tibble::tibble(Run = paste0("S", 1:6), group = rep(c("A", "B"), each = 3L))
    contrasts <- data.frame(contrasts = "groupB-groupA", friendly_names = "B_vs_A")
    if (identical(omic, "lipidomics")) {
        object <- methods::new("LipidomicsAssayData", lipid_data = list(pos = table), design_matrix = design,
            sample_id = "Run", group_id = "group", lipid_id_column = "id", annotation_id_column = "name")
        list(results = runLipidsDA(object, contrasts, "~ 0 + group"), volcano = generateLipidDAVolcanoPlotGlimma,
            heatmap = generateLipidDAHeatmap, noun = "lipids")
    } else {
        object <- methods::new("MetaboliteAssayData", metabolite_data = list(pos = table), design_matrix = design,
            sample_id = "Run", group_id = "group", metabolite_id_column = "id", annotation_id_column = "name")
        list(results = runMetabolitesDA(object, contrasts, "~ 0 + group"), volcano = generateMetabDAVolcanoPlotGlimma,
            heatmap = generateMetabDAHeatmap, noun = "metabolites")
    }
}

for (omic in c("lipidomics", "metabolomics")) {
    test_that(sprintf("G2-09: %s heat map and interactive volcano are drawn from a tibble design", omic), {
        skip_if_not_installed("Glimma")
        skip_if_not_installed("ComplexHeatmap")
        case <- g209Case(omic)
        case$results$theObject@design_matrix <- tibble::as_tibble(case$results$theObject@design_matrix)
        widget <- case$volcano(case$results, selected_contrast = "B_vs_A", selected_assay = "pos")
        expect_s3_class(widget, "htmlwidget")
        expect_false(is.null(case$heatmap(case$results, selected_contrast = "B_vs_A", selected_assay = "pos")))
    })

    test_that(sprintf("G2-10: %s features that could not be tested are left out of the volcano and counted", omic), {
        skip_if_not_installed("Glimma")
        case <- g209Case(omic)
        case$results$theObject@design_matrix <- as.data.frame(case$results$theObject@design_matrix)
        widget <- case$volcano(case$results, selected_contrast = "B_vs_A", selected_assay = "pos")
        expect_s3_class(widget, "htmlwidget")
        html <- paste(as.character(htmltools::tagList(widget$append)), collapse = "")
        expect_match(html, sprintf("2 %s could not be tested and are not shown.", case$noun), fixed = TRUE)
        ids <- unlist(widget$x$data$table, use.names = FALSE)
        expect_false(any(c("F1", "F2") %in% ids))
        expect_true("F3" %in% ids)
    })
}

test_that("G2-09: the saved-files notice names heat maps only when their files are on disk", {
    graphs <- withr::local_tempdir()
    seen <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ...) seen <<- c(seen, ui), .package = "shiny")
    da <- list(tabs = list(heatmap = TRUE))
    omicDaReportExport(list(success = TRUE), list(publication_graphs_dir = graphs), da)
    expect_identical(seen, c("Differential abundance results saved to disk (tables and volcano plots)",
        "No heatmap was saved: nothing passes the threshold, or it could not be drawn. The log gives the reason."))
    dir.create(file.path(graphs, "Heatmaps"))
    file.create(file.path(graphs, "Heatmaps", "B_vs_A_heatmap.png"))
    seen <- character()
    omicDaReportExport(list(success = TRUE), list(publication_graphs_dir = graphs), da)
    expect_identical(seen, "Differential abundance results saved to disk (tables, volcano plots, heatmaps)")
})
