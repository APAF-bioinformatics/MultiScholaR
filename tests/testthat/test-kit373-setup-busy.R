# KIT-373: after "Continue" in Experiment Setup the screen showed nothing while the project was set up, and testers clicked
# again. The page has a busy indicator and a setup notice, Continue is disabled in the browser at the click and is enabled
# again on every exit that keeps the window open, and the log has timestamps for the three points and each drive listing.
# These tests fail on base (none of this exists there).
library(testthat)

kit373Page <- function() as.character(app_ui(NULL))

kit373Harness <- function(envir = parent.frame()) {
  seen <- new.env(parent = emptyenv())
  seen$events <- character()
  seen$enabled <- character()
  seen$info <- character()
  seen$modals <- list()
  seen$setup_calls <- 0L
  seen$workflow_data <- shiny::reactiveValues(
    tab_status = list(setup_import = "pending"), state_manager = list(workflow_type = "LFQ"),
    active_tab = function() "setup", processing_log = list()
  )
  testthat::local_mocked_bindings(
    enable = function(id, ...) {
      seen$enabled <- c(seen$enabled, id)
      invisible(NULL)
    },
    show = function(id, ...) {
      seen$events <- c(seen$events, paste0("show:", id))
      invisible(NULL)
    },
    hide = function(id, ...) {
      seen$events <- c(seen$events, paste0("hide:", id))
      invisible(NULL)
    },
    .package = "shinyjs", .env = envir
  )
  # app_server calls the imported bindings, so they are mocked in the package namespace (as test-kit351 does).
  ui_mocks <- list(
    showModal = function(ui, ...) {
      seen$modals[[length(seen$modals) + 1L]] <- as.character(ui)
      invisible(NULL)
    },
    removeModal = function(...) invisible(NULL),
    showNotification = function(ui, ..., type = "default") {
      seen$notices <- c(seen$notices, as.character(ui))
      seen$events <- c(seen$events, paste0("notification:", type))
      invisible(NULL)
    }
  )
  testthat::local_mocked_bindings(
    showModal = ui_mocks$showModal, removeModal = ui_mocks$removeModal,
    showNotification = ui_mocks$showNotification, .env = envir
  )
  testthat::local_mocked_bindings(
    showModal = ui_mocks$showModal, removeModal = ui_mocks$removeModal,
    showNotification = ui_mocks$showNotification, .package = "shiny", .env = envir
  )
  testthat::local_mocked_bindings(
    log_info = function(...) {
      seen$info <- c(seen$info, paste(..., collapse = " "))
      invisible(NULL)
    },
    log_warn = function(...) invisible(NULL),
    log_error = function(...) invisible(NULL),
    .package = "logger", .env = envir
  )
  testthat::local_mocked_bindings(
    setup_shiny_logger = function() invisible(NULL),
    setupDirectories = function(base_dir, omic_types, label = NULL, force = FALSE, reuse_existing = FALSE) {
      seen$setup_calls <- seen$setup_calls + 1L
      dir.create(file.path(base_dir, "results", "proteomics"), recursive = TRUE, showWarnings = FALSE)
      list(proteomics = list(base_dir = file.path(base_dir, "proteomics"),
        source_dir = file.path(base_dir, "scripts", "proteomics"),
        results_dir = file.path(base_dir, "results", "proteomics")))
    },
    mod_proteomics_ui = function(id) shiny::div(id = id),
    mod_proteomics_server = function(...) {
      seen$events_at_server_start <- seen$events
      seen$workflow_data
    },
    .env = envir
  )
  seen
}

kit373Start <- function(session, base, label = "demo_project") {
  session$setInputs(selected_omics = "proteomics")
  session$setInputs(start_analysis = 1)
  session$flushReact()
  session$setInputs(experiment_label = label, project_dir = base)
}

test_that("T1 the page has the busy indicator, the hidden setup notice, and Start Analysis has no disable", {
  page <- kit373Page()
  busy <- htmltools::renderTags(shiny::useBusyIndicators())
  busy_html <- as.character(busy$html)
  busy_deps <- vapply(busy$dependencies, function(dep) dep$name, character(1))
  page_deps <- vapply(htmltools::renderTags(app_ui(NULL))$dependencies, function(dep) dep$name, character(1))
  expect_true(nzchar(busy_html) || length(busy_deps) > 0L)
  if (nzchar(busy_html)) expect_true(grepl(busy_html, page, fixed = TRUE))
  expect_true(all(busy_deps %in% page_deps))
  expect_match(page, "id=\"setup_in_progress_notice\"", fixed = TRUE)
  expect_match(page, "Setting up the project and opening the analysis. This can take a minute.", fixed = TRUE)
  start_tag <- regmatches(page, regexpr("<button[^>]*id=\"start_analysis\"[^>]*>", page))
  expect_length(start_tag, 1L)
  expect_no_match(start_tag, "onclick", fixed = TRUE)
  expect_no_match(start_tag, "disabled", fixed = TRUE)
})

test_that("T2 Continue carries the browser-side disable", {
  seen <- kit373Harness()
  base <- withr::local_tempdir()
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    kit373Start(session, base)
    expect_length(seen$modals, 1L)
    continue_tag <- regmatches(seen$modals[[1L]], regexpr("<button[^>]*id=\"confirm_setup\"[^>]*>", seen$modals[[1L]]))
    expect_length(continue_tag, 1L)
    expect_match(continue_tag, "onclick=\"this.disabled = true;\"", fixed = TRUE)
  }))
})

test_that("T3 every exit that keeps the window open enables Continue again", {
  seen <- kit373Harness()
  base <- withr::local_tempdir()
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    kit373Start(session, base, label = "")
    session$setInputs(confirm_setup = 1)
    session$flushReact()
    expect_identical(seen$enabled, "confirm_setup")

    session$setInputs(experiment_label = "demo_project", project_dir = file.path(base, "missing"))
    session$setInputs(confirm_setup = 2)
    session$flushReact()
    expect_identical(seen$enabled, rep("confirm_setup", 2L))
    expect_identical(seen$setup_calls, 0L)
    expect_false("show:setup_in_progress_notice" %in% seen$events)
  }))
})

test_that("T4 a refusal after an omic has started and an error in the observer enable Continue again", {
  seen <- kit373Harness()
  base_a <- withr::local_tempdir()
  base_b <- withr::local_tempdir()
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    kit373Start(session, base_a)
    session$setInputs(confirm_setup = 1)
    session$flushReact()
    expect_identical(values$initialized_omics, "proteomics")
    expect_identical(seen$enabled, character())

    session$setInputs(project_dir = base_b)
    session$setInputs(confirm_setup = 2)
    session$flushReact()
    expect_identical(seen$enabled, "confirm_setup")
    expect_true("notification:error" %in% seen$events)

    # An error raised inside the observer (here by the log call after Continue is accepted).
    testthat::local_mocked_bindings(
      log_info = function(...) {
        if (grepl("Continue accepted", paste(..., collapse = " "), fixed = TRUE)) stop("boom in the observer")
        invisible(NULL)
      },
      .package = "logger"
    )
    session$setInputs(project_dir = base_a)
    session$setInputs(confirm_setup = 3)
    tryCatch(session$flushReact(), error = function(e) NULL)
    expect_identical(seen$enabled, rep("confirm_setup", 2L))
  }))
})

test_that("T5 the notice is shown on acceptance and stays until the module servers have started, with the timing lines", {
  seen <- kit373Harness()
  base <- withr::local_tempdir()
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    kit373Start(session, base)
    session$setInputs(confirm_setup = 1)
    session$flushReact()
    # The setup observer and the watchdog each call setupDirectories once.
    expect_identical(seen$setup_calls, 2L)
    expect_identical(seen$events, c("show:setup_in_progress_notice", "hide:setup_in_progress_notice"))
    # The notice was still up when the module server started: proceed_with_analysis did not hide it.
    expect_identical(seen$events_at_server_start, "show:setup_in_progress_notice")
    expect_identical(seen$enabled, character())
    for (point in c("Continue accepted", "setupDirectories finished", "proceed_with_analysis returned",
      "module servers started")) {
      expect_true(any(grepl(paste0("KIT-373 timing: ", point, " \\([0-9.]+ s since Continue\\)"), seen$info)), info = point)
    }
    expect_lt(grep("proceed_with_analysis returned", seen$info, fixed = TRUE)[[1L]],
      grep("module servers started", seen$info, fixed = TRUE)[[1L]])
  }))
})

test_that("T9 with no omic waiting to start the notice ends at the return of proceed_with_analysis", {
  seen <- kit373Harness()
  base <- withr::local_tempdir()
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    kit373Start(session, base)
    session$setInputs(confirm_setup = 1)
    session$flushReact()
    expect_identical(values$initialized_omics, "proteomics")
    seen$events <- character()
    dir.create(file.path(base, "demo_project"))
    # The same project again: the folder exists, the user chooses Use Existing Project, and the omic is already started.
    session$setInputs(confirm_setup = 2)
    session$flushReact()
    session$setInputs(reuse_project = 1)
    session$flushReact()
    expect_identical(seen$events, c("show:setup_in_progress_notice", "hide:setup_in_progress_notice",
      "show:setup_in_progress_notice", "hide:setup_in_progress_notice"))
  }))
})

test_that("T6 the notice is removed when proceed_with_analysis fails", {
  seen <- kit373Harness()
  base <- withr::local_tempdir()
  testthat::local_mocked_bindings(updateTabItems = function(...) stop("boom in proceed"), .package = "shinydashboard")
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    kit373Start(session, base)
    session$setInputs(confirm_setup = 1)
    session$flushReact()
    expect_identical(seen$events[1:2], c("show:setup_in_progress_notice", "hide:setup_in_progress_notice"))
    expect_true("notification:error" %in% seen$events)
    expect_true(any(grepl("proceed_with_analysis returned", seen$info, fixed = TRUE)))
  }))
})

test_that("T7 the notice is removed when the project already exists, and Continue is not enabled behind the new window", {
  seen <- kit373Harness()
  base <- withr::local_tempdir()
  dir.create(file.path(base, "demo_project", "results"), recursive = TRUE)
  dir.create(file.path(base, "demo_project", "scripts", "proteomics"), recursive = TRUE)
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    kit373Start(session, base)
    session$setInputs(confirm_setup = 1)
    session$flushReact()
    expect_identical(seen$events, c("show:setup_in_progress_notice", "hide:setup_in_progress_notice"))
    expect_identical(seen$enabled, character())
    expect_match(seen$modals[[length(seen$modals)]], "Project Already Exists", fixed = TRUE)
    expect_identical(seen$setup_calls, 0L)
  }))
})

test_that("T8 a drive listing logs its own elapsed time to 0.1 s, and the listing sites on the Continue path use it", {
  info <- character()
  testthat::local_mocked_bindings(
    log_info = function(...) {
      info <<- c(info, paste(..., collapse = " "))
      invisible(NULL)
    },
    .package = "logger"
  )
  expect_identical(logTimedDriveListing("somewhere", c(Home = "/home")), c(Home = "/home"))
  expect_match(info[[1L]], "^KIT-373 drive listing at somewhere took [0-9]+\\.[0-9] s$")
  expect_error(logTimedDriveListing("failing", stop("no drive")), "no drive")
  expect_match(info[[2L]], "drive listing at failing took", fixed = TRUE)

  info <- character()
  # KIT-380 merge (M3): the default volumes now lead with the user's home folder.
  expect_identical(resolveProtImportShinyFileVolumes(NULL, getVolumes = function() function() c(Data = "/d")),
    c(Home = as.character(fs::path_home()), Data = "/d"))
  expect_match(info[[1L]], "drive listing at resolveProtImportShinyFileVolumes took", fixed = TRUE)
  info <- character()
  testthat::local_mocked_bindings(getVolumes = function() function() c(Data = "/d"), .package = "shinyFiles")
  expect_identical(omicsDesignImportVolumes(NULL, list()), c(Home = as.character(fs::path_home()), Data = "/d"))
  expect_match(info[[1L]], "drive listing at omicsDesignImportVolumes took", fixed = TRUE)
  info <- character()
  expect_identical(omicsDesignImportVolumes(c(Home = "/given"), list()), c(Home = "/given"))
  expect_length(info, 0L)
})

test_that("T10 (KIT-414) a failed folder setup in the watchdog keeps the session, hides the notice, and the analysis can be started again", {
  seen <- kit373Harness()
  base <- withr::local_tempdir()
  testthat::local_mocked_bindings(
    setupDirectories = function(base_dir, omic_types, label = NULL, force = FALSE, reuse_existing = FALSE) {
      seen$setup_calls <- seen$setup_calls + 1L
      if (seen$setup_calls == 2L) stop("disk full")
      dir.create(file.path(base_dir, "results", "proteomics"), recursive = TRUE, showWarnings = FALSE)
      list(proteomics = list(base_dir = file.path(base_dir, "proteomics"),
        source_dir = file.path(base_dir, "scripts", "proteomics"),
        results_dir = file.path(base_dir, "results", "proteomics")))
    }
  )
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    kit373Start(session, base)
    session$setInputs(confirm_setup = 1)
    # The watchdog's setup throws (the second call) while the confirm above is flushed. An unhandled observer error closes
    # the session (it is not rethrown), so the session must still be open.
    expect_false(session$isClosed())
    expect_no_error(session$flushReact())
    expect_identical(seen$setup_calls, 2L)
    expect_identical(seen$events, c("show:setup_in_progress_notice", "hide:setup_in_progress_notice", "notification:error"))
    expect_length(seen$notices, 1L)
    expect_match(seen$notices, "The project folders could not be set up for proteomics, so that analysis was not started.", fixed = TRUE)
    expect_match(seen$notices, "untick and tick the analysis again on the home page.", fixed = TRUE)
    # Not marked as initialised, so the analysis can be started again.
    expect_length(values$initialized_omics, 0L)
    session$setInputs(selected_omics = character(0))
    session$flushReact()
    session$setInputs(selected_omics = "proteomics")
    session$flushReact()
    expect_identical(seen$setup_calls, 3L)
    expect_identical(values$initialized_omics, "proteomics")
    # The module server itself started (the module-server error handler also marks an omic initialised).
    expect_false(is.null(seen$events_at_server_start))
  }))
})
