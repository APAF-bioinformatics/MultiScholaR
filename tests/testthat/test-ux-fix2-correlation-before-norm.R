library(testthat)

# "Apply Correlation Filter" and "Skip" pressed before the normalisation did nothing and said nothing (lipidomics,
# metabolomics); proteomics answered in internal words. RNA has no correlation filter.

test_that("before the normalisation, Apply and Skip say to run it first and change nothing", {
    for (omic in c("lipidomics", "metabolomics")) {
        config <- omicGuiConfig(omic)
        said <- new.env()
        said$text <- character()
        testthat::local_mocked_bindings(showNotification = function(ui, ..., type = "default") {
            said$text <- c(said$text, paste(type, as.character(ui)))
        }, .package = "shiny")
        normData <- list(ruv_complete = FALSE, normalization_complete = FALSE)
        expected <- paste("warning", omicNormNotNormalisedText(config$norm$panels$actions$run_label %||%
            "Run Normalisation Pipeline"))
        applied <- shiny::isolate(applyOmicNormCorrelation(list(), list(), normData, function(...) stop("logged"), config))
        skipped <- shiny::isolate(skipOmicNormCorrelation(list(), normData, function(...) stop("logged"), config))
        expect_false(applied, info = omic)
        expect_false(skipped, info = omic)
        expect_identical(said$text, c(expected, expected), info = omic)
    }
})

test_that("on a loaded normalised table the refusal names a way that works, not a run that is refused", {
    for (omic in c("lipidomics", "metabolomics")) {
        config <- omicGuiConfig(omic)
        said <- new.env()
        said$text <- character()
        testthat::local_mocked_bindings(showNotification = function(ui, ..., type = "default") {
            said$text <- c(said$text, as.character(ui))
        }, .package = "shiny")
        step <- new.env()
        testthat::local_mocked_bindings(omicNormHeadNormalised = function(binding, manager) TRUE,
            omicNormPreNormalisationStep = function(binding, manager) step$name)
        data <- list(state_manager = structure(list(), class = "DIAStateAdapter"))
        normData <- list(ruv_complete = FALSE, normalization_complete = FALSE)
        press <- function() {
            said$text <- character()
            expect_false(shiny::isolate(applyOmicNormCorrelation(list(), data, normData, function(...) stop("logged"), config)))
            expect_false(shiny::isolate(skipOmicNormCorrelation(data, normData, function(...) stop("logged"), config)))
            expect_length(said$text, 2L)
            expect_false(any(grepl("Run the normalisation first", said$text, fixed = TRUE)), info = omic)
            said$text
        }
        # No quality-control result before normalisation is left: the data are imported again.
        for (text in press()) expect_match(text, "import the data again", fixed = TRUE, info = omic)
        # A result before normalisation is in the history: Undo goes back to it, then the run is allowed.
        step$name <- "protein_intensity_filtered"
        for (text in press()) expect_match(text, "press 'Undo last step'", fixed = TRUE, info = omic)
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
        expect_error(diaCorrelationSource(manager, list()), omicNormNotNormalisedText("Run Normalisation & RUV"),
            fixed = TRUE)
    }
})
