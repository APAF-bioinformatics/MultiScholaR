# Normalisation of a protein table from which Quality control steps were left out: the values, printed so that two builds
# can be compared (GATEVALUE lines). Fixtures are those of test-kit244-limpa-pass-through.R. Synthetic data only.
library(testthat)

for (part in parse(testthat::test_path("test-kit244-limpa-pass-through.R")))
    if (is.call(part) && identical(part[[1L]], as.name("<-"))) eval(part)

gateValue <- function(fixture, label) {
    head <- kit244HeadRef(fixture)
    value <- kit244Value(fixture, head)
    message("GATEVALUE ", label, " state=", fixture$manager$current_state, " samples=", length(value$samples), " sha=", value$sha)
}

for (type in c("LFQ", "TMT")) {
    test_that(paste("values:", type, "normalised and filtered with no Quality control step applied"), {
        skip_if_not_installed("mixOmics")
        fixture <- kit244Owner(type)
        kit244Commit(fixture, "protein_s4_initial", fixture$original)
        norm <- new.env(parent = emptyenv())
        gateValue(fixture, paste(type, "imported"))
        kit244FullPress(fixture, norm, mode = "skip")
        expect_identical(fixture$manager$current_state, "normalized")
        gateValue(fixture, paste(type, "normalised"))
        expect_true(is.na(kit244Correlate(fixture, norm, "in process", 0.5, "C1")$error))
        gateValue(fixture, paste(type, "filtered"))
    })
}

test_that("values: DIA with limpa from DPC Quantification, no later step applied", {
    kit244NeedLimpa()
    fixture <- kit244LimpaOwner(upto = "protein_dpc_quant")
    norm <- new.env(parent = emptyenv())
    gateValue(fixture, "limpa imported")
    expect_true(is.na(kit244Press(fixture, norm)$error))
    expect_true(is.na(kit244Correlate(fixture, norm, "in process", 0.5, "C1")$error))
    gateValue(fixture, "limpa filtered")
    expect_true(is.na(kit244RuvCovariates(fixture, norm, "in process", "covariates")))
    gateValue(fixture, "limpa covariates")
})
