# Owner decision, 29 Dec 2026: without a saved comparison Run is off, in proteomics as in the other omics.

test_that("proteomics: the reason Run is off says that no comparison is saved", {
    testthat::local_mocked_bindings(omicDaPluginRunBlocker = function(...) NULL, omicDaRunBoxProblem = function(...) NULL,
        .package = "MultiScholaR")
    bus <- list(contrasts_tbl = NULL)
    tab <- list(current_s4_object = list())
    expect_match(omicDaRunReason(NULL, tab, bus, list(), NULL), "No comparison is saved. Go to Design", fixed = TRUE)
    bus$contrasts_tbl <- data.frame(contrasts = "groupB-groupA")
    expect_null(omicDaRunReason(NULL, tab, bus, list(), NULL))
})

test_that("proteomics: of a missing comparison and a missing design value, one reason is given, the comparison first", {
    testthat::local_mocked_bindings(omicDaPluginRunBlocker = function(...) NULL, omicDaRunBoxProblem = function(...) NULL,
        omicDaPluginDesignRefusal = function(...) "The design has no batch for s1.", .package = "MultiScholaR")
    tab <- list(current_s4_object = list())
    input <- list(formula_string = "~ 0 + group + batch")
    expect_identical(omicDaRunReason(NULL, tab, list(contrasts_tbl = NULL), list(), NULL, input), protDaNoComparisonText())
    expect_identical(omicDaRunReason(NULL, tab, list(contrasts_tbl = data.frame(contrasts = "groupB-groupA")), list(),
        NULL, input), "The design has no batch for s1.")
})
