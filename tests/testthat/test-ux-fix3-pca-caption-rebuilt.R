# S-11: the DIA tab's PCA figure is rebuilt from a saved product; it says how many features were used.

test_that("the rebuilt PCA figure carries the saved caption, and a product saved before has none", {
    product <- list(plot_type = "pca", data = data.frame(PC1 = 1:2, PC2 = 2:1, group = c("a", "b")),
        scientific_parameters = list(color_variable = "group", shape_variable = NULL),
        render_metadata = list(caption = "Drawn from all 2 features.", x_label = "x", y_label = "y"))
    expect_identical(rebuildWorkflowDiaQcPlot(product)$labels$caption, "Drawn from all 2 features.")
    product$render_metadata$caption <- NULL
    expect_null(rebuildWorkflowDiaQcPlot(product)$labels$caption)
})
