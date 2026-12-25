# G3-24: nothing passing the threshold is said in the table and the heat map. G3-25: the legend names the scaling.

g324 <- function(show, q = 0.05, lfc = 1, fc = c(2, -2), fdr = c(0.5, 0.6)) {
    long <- data.frame(metabolite_id = c("a", "b"), assay = c("pos", "neg"), comparison = "KO_vs_WT",
        friendly_name = "KO_vs_WT", logFC = fc, fdr_value_bh = fdr)
    omicDaNothingPassesText(long, "KO_vs_WT", "All", show, q, lfc, list(significance = "fdr_value_bh", fold_change = "logFC"),
        "adjusted p (BH)", "metabolites")
}

test_that("G3-24: a result with nothing significant says so", {
    expect_identical(g324("significant"), "No metabolite passes adjusted p (BH) < 0.05 for KO_vs_WT.")
    expect_null(g324("all"))
    expect_null(g324("significant", fdr = c(0.01, 0.5)))
    expect_identical(g324("down", fdr = c(0.01, 0.5)),
        "No metabolite passes adjusted p (BH) < 0.05 with log2 fold change below -1 for KO_vs_WT.")
})

test_that("G3-25: the lipid and metabolite heat map legends follow the scaling", {
    skip_if_not_installed("ComplexHeatmap")
    set.seed(3L)
    values <- matrix(stats::rnorm(48L, 20), 8L, 6L, dimnames = list(NULL, paste0("S", 1:6)))
    values[, 4:6] <- values[, 4:6] + 8
    table <- data.frame(id = paste0("F", 1:8), name = paste("Feature", 1:8), values)
    design <- data.frame(Run = paste0("S", 1:6), group = rep(c("A", "B"), each = 3L))
    contrasts <- data.frame(contrasts = "groupB-groupA", friendly_names = "B_vs_A")
    lipid <- methods::new("LipidomicsAssayData", lipid_data = list(pos = table), design_matrix = design, sample_id = "Run",
        group_id = "group", lipid_id_column = "id", annotation_id_column = "name")
    metab <- methods::new("MetaboliteAssayData", metabolite_data = list(pos = table), design_matrix = design,
        sample_id = "Run", group_id = "group", metabolite_id_column = "id", annotation_id_column = "name")
    cases <- list(lipid = list(results = runLipidsDA(lipid, contrasts, "~ 0 + group"), heatmap = generateLipidDAHeatmap),
        metabolite = list(results = runMetabolitesDA(metab, contrasts, "~ 0 + group"), heatmap = generateMetabDAHeatmap))
    for (noun in names(cases)) {
        legends <- vapply(c("row", "none"), function(scaling) {
            drawn <- cases[[noun]]$heatmap(cases[[noun]]$results, selected_contrast = "B_vs_A", selected_assay = "pos",
                scale_data = scaling)
            plot <- if (is.list(drawn) && "plot" %in% names(drawn)) drawn$plot else drawn
            plot@name
        }, character(1L))
        expect_identical(unname(legends), c(sprintf("Z-score (per %s)", noun), "log2 intensity"), info = noun)
    }
})
