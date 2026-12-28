# A report this run of the app did not make is never shown as done, in any omic.
library(testthat)

test_that("a loaded session and a reopened project say that the report is from an earlier session", {
    said <- "A report from an earlier session is in the folder. Generate it again if the analysis has changed since."
    for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) {
        config <- omicGuiConfig(omic)
        keys <- vapply(config$shell$tabs, `[[`, character(1), "status_key")
        summary <- config$shell$tabs[[match("session_summary", keys)]]$value
        for (case in c("loaded session", "reopened project")) {
            paths <- list(results_dir = "results", results_summary_dir = withr::local_tempdir())
            status <- stats::setNames(as.list(rep("complete", length(keys))), keys)
            if (case == "reopened project") {
                status$session_summary <- "pending"
                file.create(file.path(paths$results_summary_dir, "report.docx"))
            }
            workflow <- list(tab_status = status)
            frame <- shiny::isolate(omicWorkflowFrameValues(omic, "Case", paths, workflow, summary, config$shell))
            word <- frame$states$word[frame$states$key == "session_summary"]
            expect_false(identical(word, "Done"), info = paste(omic, case))
            expect_match(frame$next_step$text, said, fixed = TRUE, info = paste(omic, case))
            expect_no_match(frame$next_step$text, "Finished", fixed = TRUE, info = paste(omic, case))
            # made in this run of the app: the line goes
            workflow$made_from <- list(report = list())
            frame <- shiny::isolate(omicWorkflowFrameValues(omic, "Case", paths, workflow, summary, config$shell))
            expect_no_match(paste("", frame$next_step$text), "earlier session", fixed = TRUE, info = paste(omic, case))
        }
    }
})

test_that("results brought back by a session are not followed by a button to a page that is not open yet", {
    config <- omicGuiConfig("proteomics")
    keys <- vapply(config$shell$tabs, `[[`, character(1), "status_key")
    status <- stats::setNames(as.list(rep("disabled", length(keys))), keys)
    status[c("setup_import", "design_matrix", "quality_control", "normalization")] <- "complete"
    status$differential_expression <- "pending"
    workflow <- list(tab_status = status, page_states = list(differential_expression = list(state = "done",
        button = "Run differential abundance")))
    frame <- shiny::isolate(omicWorkflowFrameValues("proteomics", "Case", list(results_dir = "results"), workflow,
        config$shell$tabs[[match("differential_expression", keys)]]$value, config$shell))
    expect_identical(frame$next_step$text, paste("These results are from a saved session. Next: to go on to the report,",
        "press Run differential abundance again."))
    expect_null(frame$next_step$button)
})

test_that("a page that says its own state has its line, with and without a report in the folder", {
    for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) {
        config <- omicGuiConfig(omic)
        keys <- vapply(config$shell$tabs, `[[`, character(1), "status_key")
        differential <- intersect(c("differential_expression", "differential_analysis"), keys)
        for (report in c(FALSE, TRUE)) {
            paths <- list(results_dir = "results", results_summary_dir = withr::local_tempdir())
            if (report) file.create(file.path(paths$results_summary_dir, "report.docx"))
            workflow <- list(tab_status = stats::setNames(as.list(rep("complete", length(keys))), keys))
            workflow$tab_status$session_summary <- "pending"
            for (key in c(differential, "quality_control", "normalization", "session_summary")) {
                value <- config$shell$tabs[[match(key, keys)]]$value
                paged <- workflow
                paged$page_states <- stats::setNames(list(list(state = "ready", button = "Run", ruviii_needed = FALSE,
                    step = omicQcSubStepTitles(omic, NULL)[[1L]])), key)
                line <- shiny::isolate(omicWorkflowFrameValues(omic, "Case", paths, paged, value,
                    config$shell))$next_step$text
                expect_length(line, 1L)
                expect_no_match(paste("", line), "could not be made", fixed = TRUE, info = paste(omic, key, report))
                if (report && key == "session_summary") expect_match(line, "earlier session", fixed = TRUE, info = omic)
            }
        }
    }
})
