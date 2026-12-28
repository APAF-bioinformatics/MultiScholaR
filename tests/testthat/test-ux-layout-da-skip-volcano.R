# The interactive volcano has a Tab stop at many of its points: a link before it leads to the results table.

test_that("every omic's volcano tab has the skip link before the plot, aimed at the results table", {
    for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) {
        da <- MultiScholaR:::omicGuiConfig(omic)$da
        layout <- if (is.null(da$plugins)) MultiScholaR:::omicDaFeatureVolcanoTab else MultiScholaR:::omicDaPluginVolcanoTab
        html <- as.character(MultiScholaR:::omicDaRenderNode(shiny::NS("x"), layout(da)))
        html <- paste(html, collapse = "")
        link <- regexpr("Skip the interactive plot", html, fixed = TRUE)
        expect_gt(link, 0L)
        expect_lt(link, regexpr("x-volcano_glimma_container", html, fixed = TRUE))
        expect_match(html, "getElementById(&#39;x-da_results_table&#39;)", fixed = TRUE)
    }
})
