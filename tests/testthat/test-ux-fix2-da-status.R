# G3-06: the analysis page's status says what Run would do: ready, naming the comparisons, or not ready and what to do.

g306 <- function(data, contrasts = data.frame(friendly_names = c("KO_vs_WT"))) {
    da <- list(assays = "multi", texts = c(status_ready = "Ready to test {tested}.", status_waiting = "Not ready.",
        contrasts_none = "No contrasts."))
    testthat::local_mocked_bindings(omicDaRunData = function(...) data)
    omicDaReadinessText(list(), list(contrasts_tbl = contrasts), da, list())
}

test_that("G3-06: the status agrees with what Run would accept", {
    expect_identical(g306(list(current = list(assay_names = c("LCMS_Pos", "LCMS_Neg")))),
        "Ready to test KO_vs_WT in LCMS_Pos and LCMS_Neg.")
    expect_identical(g306(list(refusal = "no_data")), "Not ready.")
    expect_identical(g306(list(refusal = "not_normalised")), "Not ready.")
    expect_identical(g306(list(current = list()), data.frame()), "No contrasts.")
})
