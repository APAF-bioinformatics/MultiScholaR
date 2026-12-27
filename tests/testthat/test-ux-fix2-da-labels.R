# G3-28: plot labels tell features apart, and a class column is headed as a class.

test_that("G3-28: a class or a shared name is replaced by the identifier", {
    classes <- omicsAnnotationIsClass(list(annotation_column = "LipidClass"))
    expect_identical(omicsDaFeatureLabels(c("a", "b"), c("TG", "PC"), classes), c("a", "b"))
    expect_identical(omicsDaFeatureLabels(c("m1", "m2", "m3", "m1"), c("Leucine", "Leucine", NA, "Leucine"), FALSE),
        c("m1", "m2", "m3", "m1"))
    expect_identical(omicsDaFeatureLabels(c("m1", "m1", "m2"), c("Alanine", "Alanine", ""), FALSE),
        c("Alanine", "Alanine", "m2"))
    expect_false(omicsAnnotationIsClass(list()))
    expect_false(omicsAnnotationIsClass(list(annotation_column = "lipid_name")))
})

test_that("G3-28: the static volcano of a class-annotated run labels each lipid apart", {
    long <- data.frame(lipid_id = paste0("TG ", 1:4), lipid_name = "TG", assay = "a", comparison = "B_vs_A",
        friendly_name = "B_vs_A", logFC = c(3, -3, 2, -2), raw_pvalue = 1e-4, fdr_qvalue = 0.001, fdr_value_bh = 0.001,
        significant = "Up")
    plot <- generateLipidDAVolcanoStatic(list(da_lipids_long = long, annotation_column = "LipidClass"), "B_vs_A",
        selected_assay = "a", show_labels = TRUE, n_labels = 4)
    built <- ggplot2::ggplot_build(plot)
    labels <- unlist(lapply(built$data, function(layer) layer$label))
    expect_identical(anyDuplicated(labels), 0L)
    expect_setequal(labels, long$lipid_id)
})

test_that("G3-28: the table heads the columns as lipid and class", {
    long <- data.frame(lipid_id = "TG 1", lipid_name = "TG", assay = "a", comparison = "B_vs_A", friendly_name = "B_vs_A",
        logFC = 1, raw_pvalue = 0.01, fdr_value_bh = 0.02, significant = "Up")
    calls <- NULL
    omicDaTableWidget(long, "B_vs_A", "All", "all", 0.05, 0, 100,
        list(id = "lipid_id", label = "lipid_name", fold_change = "logFC", pvalue = "raw_pvalue",
            significance = "fdr_value_bh", headers = c(lipid_id = "Lipid", lipid_name = "Class (LipidClass)")),
        datatableFactory = function(...) calls <<- list(...), formatRoundFactory = function(x, ...) x,
        formatStyleFactory = function(x, ...) x, styleEqualFactory = function(...) NULL, formatSignifFactory = function(x, ...) x)
    expect_true(all(c("Lipid", "Class (LipidClass)") %in% calls$colnames))
})
