# G1-22: a transcriptomics run that removed no unwanted variation (k = 0) is not labelled as if RUV had been applied.

g122Inputs <- function(design_columns) {
    set.seed(1L)
    genes <- paste0("g", 1:5)
    de <- tibble::tibble(GeneID = genes, GeneName = paste("name", 1:5), DisplaySymbol = paste("sym", 1:5))
    fit <- structure(list(table = data.frame(logFC = 1:5, row.names = genes),
        design = matrix(0, 4L, length(design_columns), dimnames = list(NULL, design_columns))), class = "DGELRT")
    trxGlimmaInputs(de, fit, "A_vs_B=groupA-groupB")
}

test_that("G1-22: the interactive volcano title names the fitted model, with RUV factors only when there are some", {
    expect_identical(g122Inputs(c("groupA", "groupB"))$main, "A compared with B (edgeR quasi-likelihood test)")
    expect_identical(g122Inputs(c("groupA", "groupB", "W_1", "W_2"))$main,
        "A compared with B (edgeR quasi-likelihood test, 2 unwanted-variation factors in the model)")
})

test_that("G1-22: the step description and the log do not name W_1..W_0", {
    step <- trxNormRuvsStep(NULL, NULL, 0L)
    expect_identical(step$description, "TMM normalisation; no unwanted variation removed")
    expect_identical(trxNormRuvsStep(NULL, NULL, 2L)$description, "RUVs: W_1..W_2 added to the design")
})

test_that("G1-22: with k = 0 the stage figure has two stages and no RUV title", {
    skip_if_not_installed("patchwork")
    set.seed(1L)
    mat <- matrix(stats::rnorm(120L, 5), 20L, 6L, dimnames = list(paste0("g", 1:20), paste0("s", 1:6)))
    design <- data.frame(Run = colnames(mat), group = rep(c("A", "B"), each = 3L))
    titles <- function(k) vapply(trxNormStageGrid(mat, mat + 1, mat + 1, design, k)$panels,
        function(panel) panel$plot$labels$title, character(1L))
    none <- titles(0L)
    expect_false(any(grepl("RUV", none)))
    expect_identical(unname(none), c("PCA: Before normalisation", "PCA: After TMM normalisation",
        "RLE: Before normalisation", "RLE: After TMM normalisation"))
    expect_identical(unname(titles(2L))[[3L]], "PCA: After RUVs (k=2)")
})
