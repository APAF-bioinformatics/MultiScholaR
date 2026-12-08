# KIT-325 (VAL-714): Benjamini-Hochberg adjusted p-values decide significance by default; Storey's q-value is the option.

test_that("the method helpers default to BH, name the column, and read an absent method as Storey", {
    expect_identical(daSignificanceMethod(NULL), "bh")
    expect_identical(daSignificanceMethod("storey"), "storey")
    expect_identical(daSignificanceColumn(), "fdr_value_bh_adjustment")
    expect_identical(daSignificanceColumn("storey"), "fdr_qvalue")
    expect_identical(daSignificanceColumn("bh", "fdr_value_bh"), "fdr_value_bh")
    expect_error(daSignificanceMethod("holm"), class = "da_significance_method_invalid")
    # results with no recorded method (every fixture and stored result made before KIT-325) keep their Storey reading
    expect_identical(daResultsSignificanceMethod(list(da_lipids_long = data.frame())), "storey")
    expect_identical(daResultsSignificanceMethod(list(da_significance_method = "bh")), "bh")
    expect_identical(daSignificanceMethodOfColumn("fdr_qvalue"), "storey")
})

test_that("the proteomics entry points take the column from the method, not a Storey default", {
    expect_null(formals(daAnalysisWrapperFunction)$qvalue_column)
    expect_identical(formals(runLipidsDA)$da_significance_method, "bh")
    expect_identical(formals(runMetabolitesDA)$da_significance_method, "bh")
})

daSignificanceFixture <- function() {
    tbl <- data.frame(logFC = c(2, -2, 2), raw_pvalue = c(0.001, 0.002, 0.05),
        fdr_qvalue = c(0.01, 0.02, 0.2), fdr_value_bh = c(0.04, 0.08, 0.3), row.names = c("f1", "f2", "f3"))
    list(tbl = tbl, annotation = data.frame(lipid_id = c("f1", "f2", "f3"), metabolite_id = c("f1", "f2", "f3")))
}

test_that("lipid: BH calls fewer features than Storey on the same table, and Storey reproduces the old calls", {
    fx <- daSignificanceFixture()
    testthat::local_mocked_bindings(createLipidDaResultsLongFormat = function(lfc_qval_tbl, ...) lfc_qval_tbl)
    run <- function(...) formatLipidDaContrastTable(fx$tbl, "c", "a", "c", fx$annotation, NULL, NULL, "s", "g", 0.05, 0, ...)
    expect_identical(run(significance_method = "storey")$significant, c("Up", "Down", "NS"))
    expect_identical(run(significance_method = "bh")$significant, c("Up", "NS", "NS"))
    expect_identical(run()$significant, c("Up", "Down", "NS"))
})

test_that("metabolites: BH calls fewer features than Storey on the same table, and Storey reproduces the old calls", {
    fx <- daSignificanceFixture()
    testthat::local_mocked_bindings(createMetabDaResultsLongFormat = function(lfc_qval_tbl, ...) lfc_qval_tbl)
    run <- function(...) formatMetabDaContrastTable(fx$tbl, "c", "a", "c", fx$annotation, NULL, NULL, "s", "g", 0.05, 0, ...)
    expect_identical(run(significance_method = "storey")$significant, c("Up", "Down", "NS"))
    expect_identical(run(significance_method = "bh")$significant, c("Up", "NS", "NS"))
})

test_that("the DA tab shows the deciding column, the other beside it, and names the method", {
    da <- list(significance_choice = TRUE, columns = list(fold_change = "logFC", pvalue = "raw_pvalue", significance = "fdr_qvalue"),
        summary = list(noun = "lipids", significance_label = "Q"))
    long <- data.frame(logFC = 1, raw_pvalue = 0.01, fdr_qvalue = 0.02, fdr_value_bh = 0.03)
    bh <- omicDaMethodDisplay(da, list(lipids_long = long, da_significance_method = "bh"), "lipids_long")
    expect_identical(bh$columns$significance, "fdr_value_bh")
    expect_identical(bh$columns$also_show, "fdr_qvalue")
    expect_match(bh$summary$significance_label, "BH")
    storey <- omicDaMethodDisplay(da, list(lipids_long = long), "lipids_long")
    expect_identical(storey$columns$significance, "fdr_qvalue")
    expect_match(storey$summary$significance_label, "Storey")
    # a group without the choice (transcriptomics) is unchanged
    tr <- list(columns = list(significance = "FDR"), summary = list(significance_label = "FDR (BH)"))
    expect_identical(omicDaMethodDisplay(tr, list(), "x"), list(columns = tr$columns, summary = tr$summary))
})

test_that("the record names BH as deciding with no fallback, and Storey keeps the KIT-268 reading", {
    bh <- workflowRecordDaFdrMethod("DA-contrast-output", list(qvalue_warnings = list(a = TRUE)), "bh")
    expect_identical(bh$fdr_method, "BH_decides")
    expect_null(bh$fdr_fallback_reason)
    old <- workflowRecordDaFdrMethod("DA-contrast-output", list(qvalue_warnings = list(a = TRUE)), "storey")
    expect_identical(old$fdr_method, "BH")
    expect_true(nzchar(old$fdr_fallback_reason))
    expect_identical(workflowRecordDaFdrMethod("DA-contrast-output", list(qvalue_warnings = list())), list(fdr_method = "qvalue"))
})
