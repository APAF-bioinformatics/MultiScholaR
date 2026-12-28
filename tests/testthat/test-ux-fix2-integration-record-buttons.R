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

test_that("results saved again, or a later enrichment of the factors, take the earlier record away", {
    dir <- withr::local_tempdir()
    report <- file.path(dir, "integration_report.docx")
    writeLines("the saved report", report)
    local_mocked_bindings(
        integrationWriteRecordBundle = function(...) list(directory = dir, files = report, methods = "Methods."),
        .package = "MultiScholaR")
    manager <- list(.context = list(snapshot = list(exports = stats::setNames(list(list(results = TRUE)),
        INTEGRATION_MODEL_OPERATION))))
    bus <- shiny::reactiveValues(state_manager = NULL, integration_model = NULL, integration_results = NULL,
        integration_enrichment = NULL, tab_status = list())
    outdated <- paste("The analysis changed after the report was written. Press 'Save the results and write the report'",
        "again.")
    shiny::testServer(mod_integration_record_server, args = list(workflow_data = bus, paths = list(results_dir = dir),
        withProgressFn = function(message, value, expr) force(expr)), {
        session$flushReact()
        bus$state_manager <- manager
        bus$integration_model <- list(reference = 1)
        bus$integration_results <- list(saved_at = 1)
        session$flushReact()
        presses <- 0L
        for (later in list(function() bus$integration_results <- list(saved_at = 2),
            function() bus$integration_enrichment <- list(entry = "Factor1", run_at = 3))) {
            presses <- presses + 1L
            session$setInputs(save = presses)
            expect_match(output$report_area$html, "Download the report", fixed = TRUE)
            expect_identical(bus$tab_status$integration_record, "complete")
            expect_false(grepl(outdated, gsub("&#39;", "'", output$record_status$html), fixed = TRUE))
            later()
            session$flushReact()
            expect_null(output$report_area)
            expect_null(output$methods)
            expect_null(bus$integration_record)
            expect_identical(bus$tab_status$integration_record, "pending")
            expect_match(gsub("&#39;", "'", output$record_status$html), outdated, fixed = TRUE)
        }
        # A new model is a new analysis: nothing is said about the earlier record.
        bus$integration_model <- list(reference = 2)
        bus$integration_results <- NULL
        session$flushReact()
        expect_false(grepl(outdated, gsub("&#39;", "'", output$record_status$html), fixed = TRUE))
    })
})

test_that("a record cleared while another sample table was confirmed is not restored as complete", {
    dir <- withr::local_tempdir()
    report <- file.path(dir, "integration_report.docx")
    writeLines("the saved report", report)
    local_mocked_bindings(
        integrationWriteRecordBundle = function(...) list(directory = dir, files = report, methods = "Methods."),
        .package = "MultiScholaR")
    manager <- list(.context = list(snapshot = list(exports = stats::setNames(list(list(results = TRUE)),
        INTEGRATION_MODEL_OPERATION))))
    bus <- shiny::reactiveValues(state_manager = NULL, integration_model = NULL, integration_results = NULL,
        integration_enrichment = NULL, integration_alignment = NULL, tab_status = list())
    shiny::testServer(mod_integration_record_server, args = list(workflow_data = bus, paths = list(results_dir = dir),
        withProgressFn = function(message, value, expr) force(expr)), {
        session$flushReact()
        bus$state_manager <- manager
        bus$integration_model <- list(samples = c("S1", "S2"))
        bus$integration_alignment <- list(samples = c("S1", "S2"))
        bus$integration_results <- list(saved_at = 1)
        session$flushReact()
        session$setInputs(save = 1)
        expect_identical(bus$tab_status$integration_record, "complete")
        bus$integration_alignment <- list(samples = "S1")
        integrationMarkStaleModel(bus)
        bus$integration_results <- list(saved_at = 2)
        session$flushReact()
        bus$integration_alignment <- list(samples = c("S1", "S2"))
        integrationMarkStaleModel(bus)
        expect_identical(bus$tab_status$integration_record, "pending")
    })
})
