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
