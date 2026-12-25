# KIT-374: Windows path limits at project setup. With long paths off, a project folder longer than 60 characters gets a
# warning at the first Continue (the window stays open; a second Continue with the same folder goes on). On Windows the
# default folder is <profile>/MultiScholaR and is created on Continue. The Windows check, the registry read and the folder
# creation are mocked, so this runs on Linux. These tests fail on base (none of this exists there).
library(testthat)

kit374Harness <- function(windows = TRUE, long_paths = FALSE, default_dir = NULL, create_ok = TRUE, envir = parent.frame()) {
  seen <- new.env(parent = emptyenv())
  seen$enabled <- character()
  seen$notes <- list()
  seen$modals <- character()
  seen$setup_calls <- 0L
  seen$created <- character()
  seen$workflow_data <- shiny::reactiveValues(
    tab_status = list(setup_import = "pending"), state_manager = list(workflow_type = "LFQ"),
    active_tab = function() "setup", processing_log = list()
  )
  testthat::local_mocked_bindings(
    enable = function(id, ...) {
      seen$enabled <- c(seen$enabled, id)
      invisible(NULL)
    },
    show = function(id, ...) invisible(NULL),
    hide = function(id, ...) invisible(NULL),
    .package = "shinyjs", .env = envir
  )
  ui_mocks <- list(
    showModal = function(ui, ...) {
      seen$modals <- c(seen$modals, as.character(ui))
      invisible(NULL)
    },
    removeModal = function(...) invisible(NULL),
    showNotification = function(ui, ..., type = "default", id = NULL) {
      seen$notes[[length(seen$notes) + 1L]] <- list(text = as.character(ui), type = type, id = id)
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
    log_info = function(...) invisible(NULL), log_warn = function(...) invisible(NULL),
    log_error = function(...) invisible(NULL), .package = "logger", .env = envir
  )
  testthat::local_mocked_bindings(
    setup_shiny_logger = function() invisible(NULL),
    setupOnWindows = function() windows,
    windowsLongPathsEnabled = function(...) long_paths,
    setupDefaultProjectDir = function(...) if (is.null(default_dir)) normalizePath("~", winslash = "/") else default_dir,
    setupCreateFolder = function(path) {
      seen$created <- c(seen$created, path)
      if (create_ok) dir.create(path, recursive = TRUE, showWarnings = FALSE)
      create_ok
    },
    setupDirectories = function(base_dir, omic_types, label = NULL, force = FALSE, reuse_existing = FALSE) {
      seen$setup_calls <- seen$setup_calls + 1L
      dir.create(file.path(base_dir, "results", "proteomics"), recursive = TRUE, showWarnings = FALSE)
      list(proteomics = list(base_dir = file.path(base_dir, "proteomics"),
        source_dir = file.path(base_dir, "scripts", "proteomics"),
        results_dir = file.path(base_dir, "results", "proteomics")))
    },
    mod_proteomics_ui = function(id) shiny::div(id = id),
    mod_proteomics_server = function(...) seen$workflow_data,
    .env = envir
  )
  seen
}

kit374Start <- function(session, base, label) {
  session$setInputs(selected_omics = "proteomics")
  session$setInputs(start_analysis = 1)
  session$flushReact()
  session$setInputs(experiment_label = label, project_dir = base)
}

# A label that makes the measured folder exactly `n` characters (base, one separator, label).
kit374LabelFor <- function(base, n) strrep("a", n - nchar(normalizePath(base, winslash = "\\", mustWork = FALSE)) - 1L)

kit374Click <- function(session, count) {
  session$setInputs(confirm_setup = count)
  session$flushReact()
}

run374 <- function(code) withr::with_options(list(multischolar.test_mode = TRUE), code)

test_that("T1 the first Continue warns at 61 characters and keeps the window open; the second goes on; an edited folder warns again", {
  seen <- kit374Harness()
  base <- withr::local_tempdir()
  base2 <- withr::local_tempdir()
  skip_if(nchar(base) > 50L, "temporary folder too long for this test")
  label <- kit374LabelFor(base, 61L)
  run374(testServer(app_server, {
    kit374Start(session, base, label)
    kit374Click(session, 1)
    expect_length(seen$notes, 1L)
    expect_identical(seen$notes[[1L]]$type, "warning")
    expect_identical(seen$notes[[1L]]$id, "setup_long_path_warning")
    expect_match(seen$notes[[1L]]$text, "61 characters long", fixed = TRUE)
    expect_match(seen$notes[[1L]]$text, "With the experiment label, this folder's path is 61", fixed = TRUE)
    expect_match(seen$notes[[1L]]$text, "may not be able to save", fixed = TRUE)
    expect_no_match(seen$notes[[1L]]$text, "lost", fixed = TRUE)
    expect_identical(seen$setup_calls, 0L)
    expect_null(values$project_base_dir)
    expect_identical(seen$enabled, "confirm_setup")

    kit374Click(session, 2)
    expect_length(seen$notes, 1L)
    expect_gt(seen$setup_calls, 0L)
    expect_false(is.null(values$project_base_dir))
  }))
  # An edited folder warns again.
  seen2 <- kit374Harness()
  run374(testServer(app_server, {
    kit374Start(session, base, label)
    kit374Click(session, 1)
    session$setInputs(project_dir = base2, experiment_label = kit374LabelFor(base2, 62L))
    kit374Click(session, 2)
    expect_length(seen2$notes, 2L)
    expect_match(seen2$notes[[2L]]$text, "62 characters long", fixed = TRUE)
    expect_identical(seen2$setup_calls, 0L)
  }))
})

kit374NoWarning <- function(n, windows, long) {
  # A new base folder per case: a folder left by an earlier case would show "Project Already Exists".
  base <- withr::local_tempdir()
  skip_if(nchar(base) > 38L, "temporary folder too long for this test")
  # The harness's mocks end with this function's frame, so cases do not stack.
  seen <- kit374Harness(windows = windows, long_paths = long)
  label <- kit374LabelFor(base, n)
  run374(testServer(app_server, {
    kit374Start(session, base, label)
    kit374Click(session, 1)
    expect_length(seen$notes, 0L)
    expect_gt(seen$setup_calls, 0L)
  }))
  invisible(NULL)
}

test_that("T2a the reader of the Windows setting counts any failure, missing or other value as off", {
  expect_false(windowsLongPathsEnabled(readFn = function() stop("no registry")))
  expect_false(windowsLongPathsEnabled(readFn = function() NULL))
  expect_false(windowsLongPathsEnabled(readFn = function() 0L))
  expect_true(windowsLongPathsEnabled(readFn = function() 1L))
})

test_that("T2b no warning at 40 characters, with long paths on (61 and 130), or off Windows", {
  kit374NoWarning(40L, windows = TRUE, long = FALSE)
  kit374NoWarning(61L, windows = TRUE, long = TRUE)
  kit374NoWarning(130L, windows = TRUE, long = TRUE)
  kit374NoWarning(130L, windows = FALSE, long = FALSE)
})

test_that("T3 the default folder is in the profile, is created on Continue, and a long user name warns with a label hint", {
  expect_identical(setupDefaultProjectDir(windows = TRUE, home = "C:\\Users\\ab"), "C:/Users/ab/MultiScholaR")
  expect_identical(setupDefaultProjectDir(windows = FALSE, home = "C:/Users/ab"), normalizePath("~", winslash = "/"))
  expect_identical(setupDefaultProjectDir(windows = TRUE, home = ""), normalizePath("~", winslash = "/"))

  root <- withr::local_tempdir()
  home <- file.path(root, strrep("u", 25L))
  default_dir <- file.path(home, "MultiScholaR")
  dir.create(home)
  seen <- kit374Harness(default_dir = default_dir)
  run374(testServer(app_server, {
    kit374Start(session, default_dir, "analysis_20261214")
    kit374Click(session, 1)
    expect_identical(seen$created, default_dir)
    expect_true(dir.exists(default_dir))
    expect_length(seen$notes, 1L)
    expect_identical(seen$notes[[1L]]$type, "warning")
    expect_match(seen$notes[[1L]]$text, "shorter experiment label", fixed = TRUE)
    expect_no_match(seen$notes[[1L]]$text, "MultiScholaR", fixed = TRUE)
  }))
  expect_match(setupLongPathWarningText(70L, is_default = FALSE), "C:\\Users\\<you>\\MultiScholaR", fixed = TRUE)
})

test_that("T4 a typed folder that does not exist is still refused, and a default folder that cannot be created is refused by name", {
  root <- withr::local_tempdir()
  default_dir <- file.path(root, "MultiScholaR")
  seen <- kit374Harness(default_dir = default_dir)
  run374(testServer(app_server, {
    kit374Start(session, file.path(root, "typed_missing"), "demo")
    kit374Click(session, 1)
    expect_identical(seen$created, character())
    # G3-31: the message stands under the folder box.
    expect_match(as.character(output$project_dir_problem$html), "does not exist. Choose an existing folder", fixed = TRUE)
    expect_match(as.character(output$project_dir_problem$html), "alert alert-danger", fixed = TRUE)
  }))
  seen <- kit374Harness(default_dir = default_dir, create_ok = FALSE)
  run374(testServer(app_server, {
    kit374Start(session, default_dir, "demo")
    kit374Click(session, 1)
    expect_identical(seen$created, default_dir)
    expect_match(as.character(output$project_dir_problem$html), "could not be created", fixed = TRUE)
    expect_match(as.character(output$project_dir_problem$html), "alert alert-danger", fixed = TRUE)
    expect_identical(seen$setup_calls, 0L)
    expect_identical(seen$enabled, "confirm_setup")
  }))
})

test_that("T5 the Experiment Setup window starts with the default folder from setupDefaultProjectDir", {
  root <- withr::local_tempdir()
  default_dir <- file.path(root, "MultiScholaR")
  seen <- kit374Harness(default_dir = default_dir)
  run374(testServer(app_server, {
    session$setInputs(selected_omics = "proteomics")
    session$setInputs(start_analysis = 1)
    session$flushReact()
    expect_length(seen$modals, 1L)
    expect_match(seen$modals[[1L]], paste0("value=\"", default_dir, "\""), fixed = TRUE)
  }))
})
