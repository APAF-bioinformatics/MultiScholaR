library(testthat)

# "Apply Correlation Filter" and "Skip" pressed before the normalisation did nothing and said nothing (lipidomics,
# metabolomics, transcriptomics); proteomics answered in internal words.

test_that("before the normalisation, Apply and Skip say to run it first and change nothing", {
    for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
        config <- omicGuiConfig(omic)
        said <- new.env()
        said$text <- character()
        testthat::local_mocked_bindings(showNotification = function(ui, ..., type = "default") {
            said$text <- c(said$text, paste(type, as.character(ui)))
        }, .package = "shiny")
        normData <- list(ruv_complete = FALSE, normalization_complete = FALSE)
        expected <- paste("warning", omicNormNotNormalisedText(config$norm$panels$actions$run_label %||%
            "Run Normalization Pipeline"))
        applied <- shiny::isolate(applyOmicNormCorrelation(list(), list(), normData, function(...) stop("logged"), config))
        skipped <- shiny::isolate(skipOmicNormCorrelation(list(), normData, function(...) stop("logged"), config))
        expect_false(applied, info = omic)
        expect_false(skipped, info = omic)
        expect_identical(said$text, c(expected, expected), info = omic)
    }
})

test_that("after the normalisation nothing is said", {
    said <- new.env()
    said$text <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ...) said$text <- c(said$text, ui), .package = "shiny")
    expect_true(omicNormCorrelationReady(list(normalization_complete = TRUE), omicGuiConfig("lipidomics")))
    expect_identical(said$text, character())
})

test_that("proteomics says the same before the normalisation", {
    for (route in c("DIA", "DIA_LIMPA")) {
        manager <- new.env()
        manager$workflow_type <- route
        expect_error(diaCorrelationSource(manager, list()), omicNormNotNormalisedText("Run Normalization & RUV"),
            fixed = TRUE)
    }
})
