# After a skipped correlation filter the export summaries say it was skipped, not a threshold that was never applied.
library(testthat)

# The proteomics fixtures of the export tests, the correlation-filter fixtures of the other omics (KIT-254), and the
# load of an `.rds` session into a new project (the omics session tests).
for (file in c("test-ux-fix-export.R", "test-ux-fix-export-audit.R", "test-kit254-omics-correlation-skip.R",
    "test-workflow-omics-sessions.R", "test-ux-fix2-omics-session.R")) {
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

# The tab's own presses (KIT-254's fixture): run, the filter's buttons, the export; the summary's line, the session's
# number, and the slider's value after that `.rds` is loaded into a new project. `threshold` is the slider at the
# export (the session takes it only where no filter was applied).
skipTextExport <- function(fixture, nd, threshold) {
    source_dir <- withr::local_tempdir()
    testthat::local_mocked_bindings(workflowOmicsManagedActions = function(omic_type) NULL, .package = "MultiScholaR")
    kit172Quiet(shiny::isolate(exportOmicNormSession(kit254Input(threshold = threshold), fixture$workflow,
        list(source_dir = source_dir), "skip text", nd, function(...) invisible(NULL), fixture$config)))
    summary <- readLines(file.path(source_dir, paste0(fixture$prefix, "_filtered_session_summary.txt")))
    session <- readRDS(file.path(source_dir, paste0(fixture$prefix, "_filtered_session_data_latest.rds")))
    case <- omicsSessionCase(if (fixture$prefix == "lipid") "lipidomics" else "metabolomics")
    loaded <- omicsParityLoad(case, file.path(source_dir, paste0(fixture$prefix, "_filtered_session_data_latest.rds")),
        withr::local_tempdir())
    tab <- new.env()
    shiny::isolate(restoreOmicsNormTabState(loaded$workflow, tab, omicGuiConfig(case$omic)))
    list(line = grep("Correlation threshold", summary, value = TRUE), stored = session$correlation_threshold,
        loaded = tab$ruv_restore$values$min_pearson_correlation_threshold)
}

for (class in c("lipid", "metab")) {
    test_that(sprintf("%s: the export states a skip, an applied 0 and a filter applied after a skip", class), {
        skip_if_not(workflowOwnerCapable())
        kit254Notes() # shiny's notices and progress outside a session
        fixture <- kit254Fixture(withr::local_tempdir(), class)
        kit254Defer(fixture)
        nd <- omicNormReactiveState()
        kit254Run(fixture, nd)
        applied <- function(threshold) list(line = paste("- Correlation threshold:", threshold), stored = threshold,
            loaded = threshold)

        kit254Apply(fixture, nd, threshold = 0)
        expect_identical(skipTextExport(fixture, nd, 0), applied(0))

        kit254Skip(fixture, nd)
        expect_identical(kit254Head(fixture), paste0(fixture$prefix, "_norm_complete"))
        # the session keeps the last applied filter's number, as it did before; a load of a skipped filter does not use
        # it and leaves the slider at its default, 0.5
        expect_identical(skipTextExport(fixture, nd, 0.7),
            list(line = "- Correlation threshold: not applied (the filter was skipped)", stored = 0, loaded = 0.5))

        # the next Apply undoes the skip
        kit254Apply(fixture, nd, threshold = 0.5)
        expect_false(paste0(fixture$prefix, "_norm_complete") %in% kit254History(fixture))
        expect_identical(skipTextExport(fixture, nd, 0.5), applied(0.5))
    })
}
