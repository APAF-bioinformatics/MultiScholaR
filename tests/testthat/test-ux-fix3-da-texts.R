# S-16 and S-22/T-2 (approved 2026-12-29): one sentence on residual degrees of freedom, and what p-values are adjusted over.

dfEntry <- function(df, samples, groups, factors = 0L) list(status = "ok", residual_df = df, samples = samples,
    parameters = groups + factors, removed_k = 0L, level = if (df < 4) "low" else "ok",
    terms = data.frame(role = c("groups", "ruv_factors", "batch", "other"), term = c("group", "W", "batch", "x"),
        parameters = c(groups, factors, 0L, 0L)))

test_that("the sentence names only the terms that are not 0 and always says what few degrees of freedom mean", {
    lines <- daResidualDfLines(dfEntry(4, 6, 2L), omicGuiRuvTexts("lipids"), "lipids")
    expect_identical(lines[[1L]], paste("Residual degrees of freedom: 4 (6 samples minus 2 group means).",
        "Higher is better; with very few, only large changes can be found."))
    expect_match(daResidualDfLines(dfEntry(10, 14, 2L, 2L), omicGuiRuvTexts("genes"), "genes")[[1L]],
        "(14 samples minus 2 group means and 2 unwanted-variation factors). Higher is better", fixed = TRUE)
})

test_that("assays that agree give one line, assays that differ are named", {
    texts <- omicGuiRuvTexts("lipids")
    same <- list(da_residual_df = list(pos = dfEntry(4, 6, 2L), neg = dfEntry(4, 6, 2L)))
    expect_match(daResidualDfReportText(same, texts, "lipids"), "^Residual degrees of freedom: 4 ")
    differ <- list(da_residual_df = list(pos = dfEntry(4, 6, 2L), neg = dfEntry(3, 5, 2L)))
    expect_match(daResidualDfReportText(differ, texts, "lipids"), "^pos: .*\n\nneg: ")
})

test_that("the lipid and metabolomics reports say the p-values are adjusted within each assay", {
    for (omic in c("lipidomics", "metabolomics")) {
        template <- system.file("reports", omic, paste0(omic, "_report.rmd"), package = "MultiScholaR")
        expect_match(paste(readLines(template), collapse = "\n"), "adjusted within each assay, not across assays", fixed = TRUE)
        # ... and only with more than one assay
        expect_match(paste(readLines(template), collapse = "\n"), "as.numeric(numbers$num_assays %||% NA)) > 1", fixed = TRUE)
    }
})
