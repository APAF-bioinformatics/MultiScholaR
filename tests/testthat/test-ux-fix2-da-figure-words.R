# G5-12: every result figure says in words what it shows, and a volcano's counts are its table's.

test_that("G5-12: a volcano's text counts the points as they are coloured", {
    long <- data.frame(lipid_id = paste0("l", 1:6), lipid_name = paste0("n", 1:6), assay = "a", comparison = "B_vs_A",
        friendly_name = "B_vs_A", logFC = c(3, 2, -3, 0.1, 0.2, -0.1), raw_pvalue = 0.01, fdr_qvalue = 0.02,
        fdr_value_bh = 0.02, significant = c("Up", "Up", "Down", "NS", "NS", "NS"))
    plot <- generateLipidDAVolcanoStatic(list(da_lipids_long = long), "B_vs_A", selected_assay = "a", show_labels = FALSE)
    expect_identical(omicsVolcanoAlt(plot, "B_vs_A", "lipids", "at the analysis's threshold (0.05)"),
        "Volcano plot, B_vs_A: 2 lipids up, 1 down and 3 not significant at the analysis's threshold (0.05).")
    genes <- ggplot2::ggplot(data.frame(significance = c("Up-regulated", "Down-regulated", "Not Significant")))
    expect_identical(omicsVolcanoAlt(genes, "B_vs_A=groupB-groupA", "genes", "at FDR 0.05"),
        "Volcano plot, B_vs_A: 1 gene up, 1 down and 1 not significant at FDR 0.05.")
    untested <- ggplot2::ggplot(data.frame(logFC = c(2, 0.1, NA), significant = c("Up", "NS", "NS")))
    expect_identical(omicsVolcanoAlt(untested, "B_vs_A", "lipids", "at FDR 0.05"),
        "Volcano plot, B_vs_A: 1 lipid up, 0 down and 1 not significant at FDR 0.05. 1 could not be tested and is not shown.")
    expect_identical(omicsVolcanoAlt(NULL, "B_vs_A", "genes", "at FDR 0.05"), "Volcano plot, B_vs_A.")
})

test_that("G5-12: a heat map's text names the comparison and where the values are", {
    expect_identical(omicsHeatmapAlt("B_vs_A", 50, "proteins"),
        "Heatmap of up to 50 proteins, B_vs_A. The values are in the abundance results tab.")
})

test_that("G5-12: no result figure is drawn without a text", {
    files <- c("mod_omic_da.R", "mod_integration_results.R", "mod_integration_enrichment.R", "mod_omic_qc_tabs.R",
        "mod_omic_qc_samples.R", "mod_trx_qc_filter.R", "mod_trx_qc_compare.R", "mod_omic_norm_panels.R")
    folder <- testthat::test_path("..", "..", "R")
    skip_if_not(dir.exists(folder), "package sources not available")
    without <- character()
    walk <- function(node, file) {
        if (is.call(node)) {
            if (identical(node[[1L]], quote(shiny::renderPlot)) && !"alt" %in% names(node))
                without <<- c(without, paste(file, substr(paste(deparse(node), collapse = " "), 1L, 80L)))
            for (index in seq_along(node)) if (!missing_part(node, index)) walk(node[[index]], file)
        }
    }
    missing_part <- function(node, index) identical(node[[index]], quote(expr = ))
    for (file in files) for (expression in as.list(parse(file.path(folder, file), keep.source = FALSE))) walk(expression, file)
    # The normalisation page's RUV figures belong to another part of the app and are not covered here.
    expect_identical(without[!(startsWith(without, "mod_omic_norm_panels.R") & grepl("ruv_", without))], character())
})
