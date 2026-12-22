# UX review 2026-12-22, import package: A13, A14, A15, A16, A34, A45.

test_that("A14: an open analysis stays selected when its tile is unticked", {
  kept <- keepStartedOmics(requested = c("lipidomics"), started = c("proteomics"))
  expect_identical(kept$selected, c("proteomics", "lipidomics"))
  expect_identical(kept$kept, "proteomics")
  none <- keepStartedOmics(requested = c("proteomics", "lipidomics"), started = "proteomics")
  expect_length(none$kept, 0L)
  expect_identical(keepStartedOmics(character(), character())$selected, character())
  expect_match(startedOmicKeptText("proteomics"), "analysis is open and stays open")
})

test_that("A13: the overwrite window and its confirmation name what is deleted", {
  expect_match(overwriteChoiceText(), "deletes its results, results_summary and scripts folders")
  expect_match(overwriteChoiceText(), "keeps the files")
  text <- overwriteConfirmText("/p/analysis_1")
  expect_match(text, "permanently deletes the results, results_summary and scripts folders in /p/analysis_1.", fixed = TRUE)
})

test_that("A16: a stopped import stays on the page with its reason", {
  html <- as.character(buildProtImportStatusUi(FALSE, NULL, NULL, NULL, importError = protImportStoppedText("The file has no protein column")))
  expect_match(html, "alert-danger")
  expect_match(html, "The import stopped: The file has no protein column. Nothing was imported.", fixed = TRUE)
  expect_null(buildProtImportStatusUi(FALSE, NULL, NULL, NULL))

  local_data <- list2env(list())
  resetProtImportFormatDetectionState(local_data, "cannot read header", logError = function(...) NULL)
  expect_identical(local_data$detection_error, "cannot read header")
  html <- as.character(buildProtImportFormatDetectionUi("unknown", 0, detectionError = local_data$detection_error))
  expect_match(html, "Reason: cannot read header", fixed = TRUE)
})

test_that("A16: an error in processing records the reason for the page", {
  workflow_data <- list2env(list(tab_status = list(setup_import = "complete")))
  local_data <- list2env(list())
  resetProtImportWorkflowStateOnError(workflow_data, local_data, "boom", logError = function(...) NULL,
    removeModal = function() NULL, showNotification = function(...) NULL, messageFn = function(...) NULL)
  expect_match(local_data$import_error, "The import stopped: boom. Nothing was imported.", fixed = TRUE)
})

test_that("A15: a refused route change keeps the existing import and says what to do", {
  workflow_data <- list2env(list(data_tbl = data.frame(x = 1)))
  local_data <- list2env(list())
  condition <- NULL
  runProtImportProcessingSafely(
    runProcessing = function() cli::cli_abort("reset the project before changing the route of an on-disk session",
      class = c("workflow_route_fixed", "saved_entity_scope")),
    workflowData = workflow_data, localData = local_data, logError = function(...) NULL, removeModal = function() NULL
  )
  expect_false(is.null(workflow_data$data_tbl))
  expect_match(local_data$import_error, "go to Home, press Start Analysis and give a new experiment label")
  expect_false(grepl("reset the project", local_data$import_error))
})

test_that("A34: the developer checkpoint box shows in test mode only", {
  html_for <- function() paste(as.character(protImportPanelUi(shiny::NS("p"), omicGuiConfig("proteomics"))), collapse = "\n")
  withr::with_options(list(multischolar.test_mode = FALSE), {
    withr::with_envvar(c(MULTISCHOLAR_TEST_MODE = ""), expect_false(grepl("Capture Test Checkpoints", html_for(), fixed = TRUE)))
  })
  withr::with_options(list(multischolar.test_mode = TRUE), expect_true(grepl("Capture Test Checkpoints", html_for(), fixed = TRUE)))
})

test_that("A45: the FASTA failure message has no DRAFT prefix", {
  path <- testthat::test_path("..", "..", "R", "mod_prot_design_import_helpers.R")
  skip_if_not(file.exists(path))
  expect_false(any(grepl("DRAFT: The FASTA file could not be processed", readLines(path, warn = FALSE), fixed = TRUE)))
})
