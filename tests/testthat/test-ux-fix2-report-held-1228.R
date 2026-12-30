# Generate Report with the earlier report held open or read-only, and other render failures (installed-app fault 7).

uxhDirs <- function(env = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = env)
    paths <- list(base_dir = root, source_dir = file.path(root, "scripts", "lipidomics"),
        results_summary_dir = file.path(root, "results_summary", "lipidomics_uxh"))
    for (path in paths[-1L]) dir.create(path, recursive = TRUE)
    had <- exists("project_dirs", envir = .GlobalEnv, inherits = FALSE)
    old <- if (had) get("project_dirs", envir = .GlobalEnv)
    withr::defer(if (had) assign("project_dirs", old, envir = .GlobalEnv) else
        if (exists("project_dirs", envir = .GlobalEnv, inherits = FALSE)) rm("project_dirs", envir = .GlobalEnv), envir = env)
    list(lipidomics = paths)
}

uxhReport <- function(dirs, ...) {
    said <- new.env()
    said$notes <- list()
    utils::capture.output(said$value <- suppressMessages(suppressWarnings(renderWorkflowSummaryReport(
        omicGuiConfig("lipidomics")$summary, NULL, dirs, "lipidomics", "uxh",
        notify = function(message, type, duration) said$notes[[length(said$notes) + 1L]] <- list(message, type, duration),
        progress = function(...) NULL, catFn = function(...) NULL, ...))))
    said
}

test_that("a report that cannot be replaced is named before rendering and stays whole", {
    dirs <- uxhDirs()
    target <- file.path(dirs$lipidomics$results_summary_dir, "lipidomics_report_lipidomics_uxh.docx")
    writeLines("the earlier report", target)
    Sys.chmod(target, "0444")
    withr::defer(Sys.chmod(target, "0644"))
    skip_if(workflowSummaryFileWritable(target), "this user can write a read-only file")
    calls <- new.env()
    calls$n <- 0L
    said <- uxhReport(dirs, renderFn = function(...) {
        calls$n <- calls$n + 1L
        NULL
    })
    expect_identical(calls$n, 0L)
    expect_null(said$value$path)
    last <- said$notes[[length(said$notes)]]
    expect_identical(last[[1L]], paste0("Report generation failed: ", target, " could not be written. It is probably ",
        "open in another program, such as Word. Close it, then press 'Generate Report' again."))
    expect_identical(last[[2L]], "error")
    expect_null(last[[3L]])
    expect_identical(readLines(target), "the earlier report")
})

test_that("another render failure gives R's reason and stays until closed", {
    skip_if_not(rmarkdown::pandoc_available())
    dirs <- uxhDirs()
    writeLines(c("---", "output: word_document", "---", "", "```{r}", "stop(\"uxh boom\")", "```"),
        file.path(dirs$lipidomics$source_dir, "lipidomics_report.rmd"))
    said <- uxhReport(dirs)
    expect_null(said$value$path)
    errors <- Filter(function(note) identical(note[[2L]], "error"), said$notes)
    expect_length(errors, 1L)
    expect_match(errors[[1L]][[1L]], "^Report generation failed: the report could not be written. Error: .*uxh boom")
    expect_null(errors[[1L]][[3L]])
})

test_that("after a failed press the summary names the earlier report as earlier, and the template line is true", {
    dirs <- uxhDirs()
    target <- file.path(dirs$lipidomics$results_summary_dir, "lipidomics_report_lipidomics_uxh.docx")
    writeLines("the earlier report", target)
    outcome <- new.env()
    testthat::local_mocked_bindings(showNotification = function(...) NULL, showModal = function(...) NULL,
        .package = "shiny")
    testthat::local_mocked_bindings(renderWorkflowSummaryReport = function(...) {
        file.create(file.path(dirs$lipidomics$source_dir, "lipidomics_report.rmd"))
        list(path = outcome$path)
    }, copyWorkflowSummaryResults = function(...) list(error = NULL, optional = list(), failed = list()),
        .package = "MultiScholaR")
    # the page's own server: the template line is drawn again by the page, not by the test
    utils::capture.output(suppressWarnings(suppressMessages(shiny::testServer(mod_omic_summary_server,
        args = list(project_dirs = dirs, omic_type = "lipidomics", experiment_label = "uxh",
            workflow_data = new.env(parent = emptyenv()), config = omicGuiConfig("lipidomics")$summary), {
            session$setInputs(experiment_label = "uxh", description = "d")
            expect_match(output$template_status, "added to your project when you make the report", fixed = TRUE)
            session$setInputs(copy_to_publication = 1)
            session$setInputs(without_da_go = 1)
            outcome$path <- target
            session$setInputs(generate_report = 1)
            session$setInputs(without_da_go = 2)
            expect_match(output$session_summary, "Report generated", fixed = TRUE)
            expect_identical(output$template_status, "")
            outcome$path <- NULL
            session$setInputs(generate_report = 2)
            session$setInputs(without_da_go = 3)
            expect_false(grepl("Report generated", output$session_summary, fixed = TRUE))
            expect_match(output$session_summary, "New report not made", fixed = TRUE)
            expect_match(output$session_summary, paste0("is still there: ", target), fixed = TRUE)
            expect_false(grepl("added to your project", output$template_status, fixed = TRUE))
        }))))
})

# A reason that already names the button is not followed by the same instruction again.
test_that("a report refused after a refused copy asks for Copy once", {
    dirs <- uxhDirs()
    reason <- workflowSummaryMissingText("Design Matrix")
    notes <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ...) {
        notes <<- c(notes, paste(as.character(ui), collapse = " "))
    }, showModal = function(...) NULL, .package = "shiny")
    testthat::local_mocked_bindings(copyWorkflowSummaryResults = function(...) list(error = reason, optional = list(),
        failed = list()), .package = "MultiScholaR")
    utils::capture.output(suppressWarnings(suppressMessages(shiny::testServer(mod_omic_summary_server,
        args = list(project_dirs = dirs, omic_type = "lipidomics", experiment_label = "uxh",
            workflow_data = new.env(parent = emptyenv()), config = omicGuiConfig("lipidomics")$summary), {
            session$setInputs(experiment_label = "uxh", description = "d")
            session$setInputs(copy_to_publication = 1)
            session$setInputs(generate_report = 1)
        }))))
    said <- grep("The report was not made", notes, value = TRUE)
    expect_length(said, 1L)
    expect_identical(lengths(regmatches(said, gregexpr("'Copy to Publication Directory'", said, fixed = TRUE))), 1L)
    expect_match(said, "Do that before generating the report.", fixed = TRUE)
})

# All comparisons removed after a run: the page says so, unless the run itself was made without comparisons.
test_that("removing every comparison after a run is reported", {
    run <- data.frame(contrasts = "groupB-groupA", friendly_names = "B_vs_A")
    none <- data.frame(contrasts = character(), friendly_names = character())
    expect_true(workflowComparisonsDiffer(none, run))
    testthat::local_mocked_bindings(workflowDaComparisons = function(...) run, .package = "MultiScholaR")
    done <- list(analysis_complete = TRUE)
    expect_true(omicDaComparisonsChanged(done, list(contrasts_tbl = NULL)))
    expect_true(omicDaComparisonsChanged(done, list(contrasts_tbl = none)))
    expect_false(omicDaComparisonsChanged(list(analysis_complete = FALSE), list(contrasts_tbl = none)))
    expect_identical(omicDaCompleteStatus("Analysis Complete", TRUE, "Run DA Analysis", removed = TRUE), paste0(
        "Analysis Complete\n\nThe comparisons were removed after this run: these results are for the earlier list."))
    expect_false(workflowComparisonsDiffer(none, cbind(run, chosen_by = WORKFLOW_ALL_PAIRS_MARK)))
})

# The status of a finished run that could not be saved, after every comparison was removed: both are said.
test_that("unsaved results and removed comparisons are both said", {
    testthat::local_mocked_bindings(omicDaContrastsText = function(...) "", omicDaComparisonsChanged = function(...) TRUE,
        omicDaStatusText = function(...) "[OK] Analysis Complete", omicDaHoldingStep = function(...) NULL,
        omicsDaSampleRoleNote = function(text, ...) text, registerDaRunRefusalReset = function(...) NULL,
        .package = "MultiScholaR")
    server <- function(input, output, session) {
        tab <- withDaRunState(shiny::reactiveValues(analysis_complete = TRUE, da_results_list = list(run = 1L)))
        setDaRunState(tab, "unsaved", "These results were NOT saved.")
        registerOmicDaTextOutputs(output, list(), tab, list(model = list(editable = TRUE), run_button = "Run DA Analysis"),
            list(omic_type = "lipidomics"))
    }
    shiny::testServer(server, {
        expect_match(output$da_status, "These results were NOT saved.", fixed = TRUE)
        expect_match(output$da_status, "Results on this page only", fixed = TRUE)
        expect_match(output$da_status, "The comparisons were removed after this run", fixed = TRUE)
    })
})
