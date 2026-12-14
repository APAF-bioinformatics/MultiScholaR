# KIT-381: the folder choosers no longer offer "Create new folder". shinyFiles 0.9.3 reads allowDirCreate only on the
# server, so the app hides the button with its own stylesheet and keeps allowDirCreate = FALSE as a guard.
# These tests need the rule, the argument and the sentence, none of which exist on the base commit.
library(testthat)

kit381Mode <- function(env = parent.frame()) {
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false", .local_envir = env)
  withr::local_options(multischolar.test_mode = FALSE, .local_envir = env)
}

test_that("KIT-381 the page stylesheet contains the rule that hides the new-folder control (presence only)", {
  rendered <- htmltools::renderTags(app_ui(NULL))
  head_text <- paste(as.character(rendered$head), as.character(rendered$html), collapse = " ")
  expect_match(head_text, "\\.sF-modalContainer\\s+\\.sF-newDir\\s*\\{\\s*display:\\s*none;?\\s*\\}")
})

test_that("KIT-381 canary: the installed shinyFiles still uses the class names the hide rule relies on", {
  js_file <- system.file("www", "shinyFiles.js", package = "shinyFiles")
  expect_true(nzchar(js_file))
  js <- paste(readLines(js_file, warn = FALSE), collapse = "\n")
  expect_match(js, "sF-newDir", fixed = TRUE)
  expect_match(js, "sF-modalContainer", fixed = TRUE)
})

test_that("KIT-381 the project window says the folder is created for the user, in plain words", {
  kit381Mode()
  base <- withr::local_tempdir()
  seen <- new.env(parent = emptyenv())
  seen$modals <- character()
  seen$dir_choose <- list()
  testthat::local_mocked_bindings(
    getVolumes = function() function() c(Home = base),
    shinyDirChoose = function(input, id, ..., allowDirCreate = TRUE) {
      seen$dir_choose[[id]] <- allowDirCreate
      invisible(NULL)
    },
    parseDirPath = function(...) base,
    .package = "shinyFiles"
  )
  ui_mocks <- list(
    showModal = function(ui, ...) {
      seen$modals <- c(seen$modals, as.character(ui))
      invisible(NULL)
    },
    removeModal = function(...) invisible(NULL)
  )
  testthat::local_mocked_bindings(showModal = ui_mocks$showModal, removeModal = ui_mocks$removeModal)
  testthat::local_mocked_bindings(showModal = ui_mocks$showModal, removeModal = ui_mocks$removeModal, .package = "shiny")
  testthat::local_mocked_bindings(
    log_info = function(...) invisible(NULL), log_warn = function(...) invisible(NULL),
    log_error = function(...) invisible(NULL), .package = "logger"
  )
  testthat::local_mocked_bindings(setup_shiny_logger = function() invisible(NULL))
  shiny::testServer(app_server, {
    session$setInputs(selected_omics = "proteomics")
    session$setInputs(start_analysis = 1)
    session$flushReact()
    modal <- paste(seen$modals, collapse = " ")
    expect_match(modal, "MultiScholaR creates a new folder, named with the experiment label, inside the folder you choose. You do not need to create it.", fixed = TRUE)
    expect_no_match(modal, "A new folder will be created here", fixed = TRUE)
    expect_false(isTRUE(seen$dir_choose[["browse_dir"]]))
    expect_identical(seen$dir_choose[["browse_dir"]], FALSE)
  })
})

test_that("KIT-381 the wide Import Existing Design folder chooser is registered without folder creation", {
  kit381Mode()
  seen <- new.env(parent = emptyenv())
  seen$flag <- "never called"
  testthat::local_mocked_bindings(
    shinyDirChoose = function(input, id, ..., allowDirCreate = TRUE) {
      seen$flag <- allowDirCreate
      invisible(NULL)
    },
    .package = "shinyFiles"
  )
  module <- function(id) {
    shiny::moduleServer(id, function(input, output, session) {
      registerOmicsDesignFeatureImport(input, output, session, workflow_data = list(),
        experiment_paths = list(base_dir = tempdir()), volumes = c(Home = tempdir()), qc_trigger = NULL,
        config = omicGuiConfig("lipidomics"))
    })
  }
  shiny::testServer(module, {
    expect_identical(seen$flag, FALSE)
  })
})
