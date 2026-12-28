# Owner choice of 28 December 2026: the summary of the factors gives figures only.
library(testthat)

test_that("the summary of the factors holds the figures of the association and variance tables, factor by factor", {
    results <- list(shown = c("Factor2", "Factor1"), views = c("proteomics", "lipidomics"), parameters = list(association_test = "anova"),
        variance = data.frame(factor = c("Factor1", "Factor1", "Factor2", "Factor2"),
            view = c("proteomics", "lipidomics", "proteomics", "lipidomics"), r2_percent = c(30, 2, 0.5, 11)),
        association = data.frame(factor = c("Factor1", "Factor2"), samples = 12, groups = 2, r2_percent = c(81.24, 3),
            r2_adjusted_percent = c(79, 0), f_statistic = c(40, 0.3), df_group = 1, df_residual = 10,
            p_value = c(0.0001, 0.6), p_adjusted = c(0.0002, 0.6), status = "tested"))
    table <- integrationResultsSummaryTable(results)
    expect_identical(names(table), c("Factor", names(integrationResultsAssociationTable(results))[[4L]], 
        names(integrationResultsAssociationTable(results))[[9L]], "Explained in proteomics (%)", "Explained in lipidomics (%)"))
    expect_identical(table$Factor, c("Factor2", "Factor1"))
    expect_identical(table[[2L]], c("3.0", "81.2"))
    expect_identical(table[[3L]], c("6e-01", "2e-04"))
    expect_identical(table[["Explained in proteomics (%)"]], c("0.50", "30.00"))
    expect_identical(table[["Explained in lipidomics (%)"]], c("11.00", "2.00"))
})
