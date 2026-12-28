# G2-22 / A7: Export before the data are ready leaves a line under the button, in every omic.

lelPage <- function(envir = parent.frame()) {
    seen <- new.env(parent = emptyenv())
    seen$inserted <- character()
    seen$notes <- character()
    testthat::local_mocked_bindings(drawsPage = function(session) TRUE, .env = envir)
    testthat::local_mocked_bindings(
        insertUI = function(selector, where, ui, multiple = FALSE, immediate = FALSE, session) {
            seen$inserted <- c(seen$inserted, paste(selector, where))
        }, removeUI = function(...) NULL,
        showNotification = function(ui, ...) {
            seen$notes <- c(seen$notes, as.character(ui))
        }, .package = "shiny", .env = envir)
    seen
}

test_that("the line stands under the button while the export is not possible, and goes when it is", {
    seen <- lelPage()
    shiny::testServer(function(input, output, session) {}, {
        ready <- shiny::reactiveVal(FALSE)
        expect_true(showExportBlockedLine("export_session", "Nothing was exported.", function() !ready(), session))
        session$flushReact()
        expect_match(as.character(output$export_session_blocked$html), "Nothing was exported.", fixed = TRUE)
        ready(TRUE)
        session$flushReact()
        expect_false(grepl("Nothing was exported", paste(output$export_session_blocked$html, collapse = ""), fixed = TRUE))
        # The data stop being ready again (a new normalisation): the line does not come back without a press.
        ready(FALSE)
        session$flushReact()
        expect_false(grepl("Nothing was exported", paste(output$export_session_blocked$html, collapse = ""), fixed = TRUE))
        expect_true(showExportBlockedLine("export_session", "Nothing was exported.", function() !ready(), session))
        session$flushReact()
        expect_match(as.character(output$export_session_blocked$html), "Nothing was exported.", fixed = TRUE)
    })
    expect_match(seen$inserted, "export_session afterEnd", fixed = TRUE)
})

test_that("a line without a button to stand under is not counted as shown", {
    lelPage()
    shiny::testServer(function(input, output, session) {}, {
        expect_false(showExportBlockedLine(NULL, "Nothing was exported.", function() TRUE, session))
    })
})

test_that("Export before the normalisation, or in a reopened project, says so on the page, in every omic", {
    for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
        seen <- lelPage()
        config <- omicGuiConfig(omic)
        shiny::testServer(function(input, output, session) {}, {
            normData <- shiny::reactiveValues(normalization_complete = FALSE)
            exportOmicNormSession(input, shiny::reactiveValues(state_manager = list()), list(), omic, normData,
                function(...) NULL, config)
            session$flushReact()
            line <- as.character(output$export_session_blocked$html)
            expect_match(line, "Nothing was exported", fixed = TRUE, info = omic)
        })
        expect_identical(seen$notes, character(), info = omic)
        expect_match(seen$inserted, "export_session afterEnd", fixed = TRUE, info = omic)
    }
})

test_that("proteomics: Export before the correlation filter says so on the page", {
    seen <- lelPage()
    shiny::testServer(function(input, output, session) {}, {
        normData <- shiny::reactiveValues(correlation_filtering_complete = FALSE, correlation_filtered_obj = NULL)
        runProtNormExportObserver(input, shiny::reactiveValues(), normData, list(), messageFn = function(...) NULL)
        session$flushReact()
        expect_match(as.character(output$export_filtered_session_blocked$html),
            "the correlation filter has not been applied or skipped", fixed = TRUE)
    })
    expect_identical(seen$notes, character())
})
