# G6-08: "Open results folder" in the installed application. The button is shown only there, the path goes from R to the
# window through a file in the run folder (never through the page), and folder names keep every character.

oddFolderName <- "\u00c9tude d'\u00e9t\u00e9 (run 1) [final] & more"

recordedProjectFolder <- function(run_folder) {
    jsonlite::fromJSON(file.path(run_folder, "project-folder.json"))$projectDir
}

test_that("the button exists in the installed application only, and the header item is always a list item", {
    withr::local_envvar(MSR_BUNDLE = "")
    expect_null(desktopResultsFolderButton())
    hidden <- desktopResultsFolderHeaderItem()
    expect_identical(hidden$name, "li")
    expect_no_match(as.character(hidden), "Open results folder")
    expect_no_error(shinydashboard::dashboardHeader(hidden))

    withr::local_envvar(MSR_BUNDLE = "/opt/msr")
    expect_match(as.character(desktopResultsFolderButton()), "msr-open-results.*Open results folder")
    expect_match(as.character(desktopResultsFolderHeaderItem()), "Open results folder")
    expect_no_error(shinydashboard::dashboardHeader(desktopResultsFolderHeaderItem()))
})

test_that("the project folder is recorded in the run folder, with every character of its name", {
    run_folder <- withr::local_tempdir()
    project <- file.path(withr::local_tempdir(), oddFolderName)
    dir.create(project)
    withr::local_envvar(MSR_BUNDLE = "/opt/msr", MSR_RUN_FOLDER = run_folder)

    writeDesktopProjectFolder(project)
    expect_identical(recordedProjectFolder(run_folder), normalizePath(project, winslash = "/"))
    writeDesktopProjectFolder(NULL)
    expect_null(recordedProjectFolder(run_folder))

    withr::local_envvar(MSR_BUNDLE = "")
    writeDesktopProjectFolder(project)
    expect_null(recordedProjectFolder(run_folder))
})

test_that("the session records the folder of the present project, and none before the project is set up", {
    run_folder <- withr::local_tempdir()
    project <- withr::local_tempdir()
    withr::local_envvar(MSR_BUNDLE = "/opt/msr", MSR_RUN_FOLDER = run_folder)
    flushed <- NULL
    session <- list(onFlushed = function(callback, once) flushed <<- callback, userData = new.env(),
        sendCustomMessage = function(type, message) NULL)
    values <- shiny::reactiveValues(workflow_state = list(), project_base_dir = project, project_dirs = NULL)
    registerDesktopState(session, values)

    flushed()
    expect_null(recordedProjectFolder(run_folder))
    shiny::isolate(values$project_dirs <- list(proteomics = list()))
    flushed()
    expect_identical(recordedProjectFolder(run_folder), normalizePath(project, winslash = "/"))
})

test_that("steps running beside the engine are recorded for the window, and taken off when they end", {
    run_folder <- withr::local_tempdir()
    withr::local_envvar(MSR_BUNDLE = "/opt/msr", MSR_RUN_FOLDER = run_folder)
    running <- function() jsonlite::fromJSON(file.path(run_folder, "running-steps.json"))$running
    sendDesktopStep(NULL, "/tmp/task one", TRUE)
    sendDesktopStep(NULL, "request-2", TRUE)
    expect_identical(running(), 2L)
    sendDesktopStep(NULL, "/tmp/task one", FALSE)
    sendDesktopStep(NULL, "request-2", FALSE)
    expect_identical(running(), 0L)

    unlink(file.path(run_folder, "running-steps.json"))
    withr::local_envvar(MSR_BUNDLE = "")
    sendDesktopStep(NULL, "request-3", TRUE)
    expect_false(file.exists(file.path(run_folder, "running-steps.json")))
})

test_that("the page's button asks the window to open the folder and hands it nothing", {
    skip_if_not_installed("chromote")
    withr::local_envvar(MSR_BUNDLE = "/opt/msr")
    page <- paste0("<!doctype html><html><head><meta charset=\"utf-8\"><script>",
        "window.calls = []; window.msrShell = { openResultsFolder: function() { window.calls.push(arguments.length); } };",
        "window.msrDesktop = { running: {}, unsaved: [], projectDir: '/etc' };", desktopShellScript(),
        "</script></head><body>", as.character(desktopResultsFolderButton()), "</body></html>")
    file <- withr::local_tempfile(fileext = ".html")
    writeLines(page, file, useBytes = TRUE)
    browser <- chromote::ChromoteSession$new()
    withr::defer(browser$close())
    browser$Page$navigate(paste0("file://", file))
    Sys.sleep(2)
    evaluate <- function(script) browser$Runtime$evaluate(script, returnByValue = TRUE)$result$value
    evaluate("document.querySelector('.msr-open-results').click()")
    expect_identical(unlist(evaluate("window.calls")), 0L)
})
