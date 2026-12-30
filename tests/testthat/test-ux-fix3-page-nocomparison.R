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
