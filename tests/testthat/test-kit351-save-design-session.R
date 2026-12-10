# KIT-351: a Windows tester pressed "Save Design" and the session ended (the page went grey). An error on the save path
# reached Shiny's observer unhandled. D1: the save observers show the error and keep the session alive. D2: a caught save
# error closes the "Processing" modal. D3: a project folder changed after an omic's server has started is refused.
# These tests fail on bb158bdad (the error escapes, the modal stays, the folder changes).
library(testthat)

kit351Seen <- function() {
  seen <- new.env(parent = emptyenv())
  seen$notes <- character()
  seen$types <- character()
  seen$modals_removed <- 0L
  seen$logged <- character()
  seen
}

kit351MockUi <- function(seen, envir = parent.frame()) {
  testthat::local_mocked_bindings(
    showNotification = function(ui, ..., type = "default") {
      seen$notes <- c(seen$notes, paste(as.character(ui), collapse = " "))
      seen$types <- c(seen$types, type)
      invisible(NULL)
    },
    removeModal = function(...) {
      seen$modals_removed <- seen$modals_removed + 1L
      invisible(NULL)
    },
    showModal = function(...) invisible(NULL),
    .package = "shiny", .env = envir
  )
  testthat::local_mocked_bindings(
    log_error = function(...) {
      seen$logged <- c(seen$logged, paste(..., collapse = " "))
      invisible(NULL)
    },
    log_info = function(...) invisible(NULL),
    log_warn = function(...) invisible(NULL),
    .package = "logger", .env = envir
  )
}

test_that("D1 an error thrown inside adapter$save leaves the session alive, shows a notification and removes the modal", {
  seen <- kit351Seen()
  kit351MockUi(seen)
  real_adapter <- omicsDesignBuilderAdapter
  testthat::local_mocked_bindings(
    omicsDesignBuilderAdapter = function(config) {
      adapter <- real_adapter(config)
      adapter$save <- function(...) stop("boom in save")
      adapter
    },
    omicsDesignBatchMissingRuns = function(...) character()
  )
  runs <- module_ci_lipid_design_samples()
  suppressMessages(shiny::testServer(mod_omic_design_builder_server,
    args = list(
      data_tbl = function() module_ci_lipid_design_assays(layout = "single", samples = runs),
      config_list = shiny::reactive(list(deAnalysisParameters = list(formula_string = "~ 0 + group"))),
      column_mapping = shiny::reactive(module_ci_lipid_design_column_mapping(runs)),
      config = omicGuiConfig("lipidomics")
    ), {
      session$flushReact()
      session$setInputs(save_results = 1L)
      session$flushReact()
      # The session is alive: a second click is handled by the same observer.
      session$setInputs(save_results = 2L)
      session$flushReact()
      expect_null(session$returned())
    }))
  expect_identical(sum(seen$types == "error"), 2L)
  expect_match(seen$notes[[1L]], "boom in save", fixed = TRUE)
  expect_identical(seen$modals_removed, 2L)
  expect_match(seen$logged[[1L]], "boom in save", fixed = TRUE)
})

test_that("D1 an error in the proteomics results observer is shown and does not escape", {
  seen <- kit351Seen()
  kit351MockUi(seen)
  results_rv <- shiny::reactiveVal(NULL)
  shiny::testServer(function(input, output, session) {
    registerProtDesignBuilderResultsObserver(
      builderResultsRv = results_rv,
      workflowData = list(state_manager = NULL),
      experimentPaths = list(),
      session = session,
      runBuilderObserverShell = function(...) stop("boom in commit")
    )
  }, {
    session$flushReact()
    results_rv(list(design_matrix = data.frame(Run = "S1")))
    session$flushReact()
    results_rv(list(design_matrix = data.frame(Run = "S2")))
    session$flushReact()
  })
  expect_identical(sum(seen$types == "error"), 2L)
  expect_match(seen$notes[[1L]], "boom in commit", fixed = TRUE)
  expect_identical(seen$modals_removed, 2L)
})

test_that("D2 a caught proteomics save error removes the Processing modal", {
  seen <- kit351Seen()
  kit351MockUi(seen)
  source_dir <- withr::local_tempdir()
  testthat::local_mocked_bindings(
    validateOmicsDesignContrasts = function(...) list(valid = TRUE),
    persistProtDesignBuilderArtifacts = function(...) stop("disk write failed")
  )
  saved <- shiny::withReactiveDomain(shiny::MockShinySession$new(), runProtDesignBuilderSaveFlow(
    results = list(design_matrix = data.frame(Run = "S1"), config_list = list(), contrasts_tbl = NULL),
    workflowData = NULL, experimentPaths = list(source_dir = source_dir), session = NULL
  ))
  expect_false(saved)
  expect_identical(seen$modals_removed, 1L)
  expect_identical(seen$types, "error")
  expect_match(seen$notes, "disk write failed", fixed = TRUE)
})

test_that("D3 a project folder changed after the proteomics server has started is refused", {
  seen <- kit351Seen()
  setup_calls <- 0L
  base_a <- withr::local_tempdir()
  base_b <- withr::local_tempdir()
  workflow_data <- shiny::reactiveValues(
    tab_status = list(setup_import = "pending"), state_manager = list(workflow_type = "LFQ"),
    active_tab = function() "setup", processing_log = list()
  )
  testthat::local_mocked_bindings(
    setup_shiny_logger = function() invisible(NULL),
    setupDirectories = function(base_dir, omic_types, label = NULL, force = FALSE, reuse_existing = FALSE) {
      setup_calls <<- setup_calls + 1L
      list(proteomics = list(base_dir = file.path(base_dir, "proteomics"),
        source_dir = file.path(base_dir, "scripts", "proteomics"),
        results_dir = file.path(base_dir, "results", "proteomics")))
    },
    mod_proteomics_ui = function(id) shiny::div(id = id),
    mod_proteomics_server = function(...) workflow_data
  )
  kit351MockUi(seen)
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    session$setInputs(selected_omics = "proteomics")
    session$setInputs(start_analysis = 1)
    session$flushReact()
    session$setInputs(experiment_label = "demo_project", project_dir = base_a)
    session$setInputs(confirm_setup = 1)
    session$flushReact()
    expect_identical(values$initialized_omics, "proteomics")
    expect_identical(setup_calls, 1L)
    started_base <- values$project_base_dir

    session$setInputs(project_dir = base_b)
    session$setInputs(confirm_setup = 2)
    session$flushReact()
    expect_identical(values$project_base_dir, started_base)
    expect_identical(setup_calls, 1L)
  }))
  expect_true("error" %in% seen$types)
  expect_match(seen$notes[seen$types == "error"][[1L]], "restart", fixed = TRUE)
})
