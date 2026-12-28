# After a skipped correlation filter the export summaries say it was skipped, not a threshold that was never applied.
library(testthat)

# The proteomics fixtures of the export tests, and the omics session fixtures.
for (file in c("test-ux-fix-export.R", "test-ux-fix-export-audit.R", "test-workflow-omics-sessions.R")) {
    for (expression in parse(testthat::test_path(file))) {
        if (is.call(expression) && identical(expression[[1L]], as.name("<-"))) eval(expression)
    }
}

test_that("a proteomics export after Skip states that the filter was skipped", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, "quantile") # normalises, then presses Skip
    uxaExport(fixture, norm)
    summary <- readLines(file.path(fixture$paths$source_dir, "filtered_session_summary.txt"))
    expect_identical(grep("Correlation Threshold", summary, value = TRUE),
        "- Correlation Threshold: not applied (the filter was skipped)")
})

for (omic in c("lipidomics", "metabolomics")) {
    case <- omicsSessionCase(omic)
    for (skipped in c(TRUE, FALSE)) {
        test_that(sprintf("a %s export states %s", omic,
            if (skipped) "that the filter was skipped" else "the threshold of an applied filter"), {
            skip_if_not(workflowOwnerCapable())
            source_dir <- withr::local_tempdir()
            workflow <- omicsSessionWorkflow(case, source_dir, omicsOwnerSession(), commit = FALSE)
            workflow$state_manager$saveState(case$states[[1]], case$object, workflow$config_list, "the design's object")
            workflow$state_manager$saveState(case$states[[2]], case$object, c(workflow$config_list,
                list(skipped = skipped)), "the correlation filter's object")
            omicsSessionExport(case, workflow, source_dir)
            summary <- readLines(file.path(source_dir, paste0(case$prefix, "_filtered_session_summary.txt")))
            expect_identical(grep("Correlation threshold", summary, value = TRUE), paste("- Correlation threshold:",
                if (skipped) "not applied (the filter was skipped)" else "0.75"))
            session <- readRDS(file.path(source_dir, paste0(case$prefix, "_filtered_session_data_latest.rds")))
            # the number a load puts back on the slider is unchanged
            expect_identical(session$correlation_threshold, 0.75)
        })
    }
}
