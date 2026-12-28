# UX review G4-18: the saved report can be downloaded and the methods text copied from the Record tab.
library(testthat)

test_that("after a save the report downloads as written and the methods text can be copied", {
    dir <- withr::local_tempdir()
    report <- file.path(dir, "integration_report.docx")
    writeLines("the saved report", report)
    text <- "Methods: a \"quoted\" name, 95% of 12 samples.\nSecond line."
    local_mocked_bindings(
        integrationWriteRecordBundle = function(...) list(directory = dir, files = report, methods = text),
        .package = "MultiScholaR")
    manager <- list(.context = list(snapshot = list(exports = stats::setNames(list(list(results = TRUE)),
        INTEGRATION_MODEL_OPERATION))))
    bus <- shiny::reactiveValues(state_manager = NULL, integration_model = NULL, tab_status = list())
    shiny::testServer(mod_integration_record_server, args = list(workflow_data = bus, paths = list(results_dir = dir),
        withProgressFn = function(message, value, expr) force(expr)), {
        session$flushReact()
        expect_null(output$report_area)
        bus$state_manager <- manager
        bus$integration_model <- list(reference = 1)
        session$flushReact()
        session$setInputs(save = 1)
        expect_match(output$methods$html, "Copy the methods text", fixed = TRUE)
        expect_match(output$report_area$html, "Download the report", fixed = TRUE)
        expect_identical(readLines(output$download_report), "the saved report")
        session$setInputs(copied = "failed")
        expect_match(output$copy_status$html, "could not be copied", fixed = TRUE)
        session$setInputs(copied = "ok")
        expect_match(output$copy_status$html, "The methods text is copied.", fixed = TRUE)
    })
    script <- integrationCopyTextScript(text, "c-copied")
    expect_match(script, "writeText(\"Methods: a \\\"quoted\\\" name, 95% of 12 samples.\\nSecond line.\")", fixed = TRUE)
})
