# G2-32: a second, equal normalisation and correlation filter is a saved-product hit that returned the first run's
# checkpoint, whose dependencies name the first run's normalised table; the DA and the export then refused the head.
# Fixtures and helpers: the KIT-254 file's (copied through its top-level definitions, not its tests).

library(testthat)

local({
    path <- testthat::test_path("test-kit254-omics-correlation-skip.R")
    for (expression in as.list(parse(path, keep.source = FALSE))) {
        if (is.call(expression) && identical(expression[[1L]], as.name("<-"))) eval(expression, envir = parent.env(environment()))
    }
})

guxExpectAccepted <- function(fx, nd, label) {
    binding <- fx$binding
    expect_identical(kit254Head(fx), paste0(fx$prefix, "_correlation_filtered"), info = label)
    expect_identical(kit254Removed(kit254Runs(fx)), "A_5", info = paste("a sample was removed", label))
    expect_true(omicDaFallbackHeadNormalised(fx$workflow, binding), info = paste("DA", label))
    expect_no_error(assertOmicNormHeadIsResult(binding, kit254Owner(fx), nd, kind = "export"))
}

for (class in c("lipid", "metab")) {
    test_that(paste("G2-32:", class, "in process: normalise, filter, normalise, filter; the analysis accepts the table"), {
        kit254Notes()
        threshold <- kit254T[[class]][["hi"]]
        ran <- kit254Ran(withr::local_tempdir(), class)
        kit254Apply(ran$fx, ran$nd, threshold = threshold)
        guxExpectAccepted(ran$fx, ran$nd, "first")
        kit254Run(ran$fx, ran$nd)
        kit254Apply(ran$fx, ran$nd, threshold = threshold)
        guxExpectAccepted(ran$fx, ran$nd, "second")
    })

    test_that(paste("G2-32:", class, "managed: normalise, filter, normalise, filter; the analysis accepts the table"), {
        kit254Notes()
        threshold <- kit254T[[class]][["hi"]]
        probe <- NULL
        m <- kit254Managed(withr::local_tempdir(), class, NULL, function(session, press, probe, fx) {
            press("apply_correlation_filter", list(min_pearson_correlation_threshold = threshold))
            probe$first <- kit254Settle(session, probe)
            press("run_normalization")
            probe$second <- kit254Settle(session, probe)
            press("apply_correlation_filter")
            probe$third <- kit254Settle(session, probe)
        })
        expect_true(isTRUE(m$probe$first) && isTRUE(m$probe$second) && isTRUE(m$probe$third))
        guxExpectAccepted(m$fx, m$nd, "managed second")
    })
}
