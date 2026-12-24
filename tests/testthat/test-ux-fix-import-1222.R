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
  choice <- overwriteChoiceText("proteomics")
  expect_match(choice, "deletes the Proteomics folders inside results, results_summary and scripts", fixed = TRUE)
  expect_match(choice, "scripts folder holds saved sessions and designs", fixed = TRUE)
  expect_match(choice, "keeps the files")
  text <- overwriteConfirmText("/p/analysis_1", c("proteomics", "lipidomics"))
  expect_match(text, "permanently deletes the Proteomics and Lipidomics folders inside results, results_summary and scripts in /p/analysis_1", fixed = TRUE)
  expect_match(text, "including the saved Proteomics and Lipidomics analysis. Other files in the folder are kept.", fixed = TRUE)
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
  expect_match(local_data$import_error, "close and restart the app, then start a new project with a new experiment label", fixed = TRUE)
  expect_match(local_data$import_error, "keeps the file type and DIA-NN workflow of its first import", fixed = TRUE)
  expect_false(grepl("reset the project|Standard|Start Analysis", local_data$import_error))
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

test_that("A15: initializeDIANativeImport raises workflow_route_fixed for another route or format", {
  manager <- newDIAStateAdapter(newWorkflowEntityStore(withr::local_tempdir(), "ux-route", "DIA"),
    WorkflowState$new(audit_enabled = FALSE))
  withr::defer(closeDIAStateAdapter(manager))
  workflow <- list2env(list(state_manager = manager), parent = emptyenv())
  expect_error(initializeDIANativeImport(workflow, NULL, NULL, "diann", "DIA_LIMPA"), class = "workflow_route_fixed")
  expect_error(initializeDIANativeImport(workflow, NULL, NULL, "diann", "DIA_LIMPA"), class = "saved_entity_scope")
  expect_error(initializeDIANativeImport(workflow, NULL, NULL, "maxquant", "iq"), class = "workflow_route_fixed")
})

ux1222AppMocks <- function(env = parent.frame()) {
  seen <- new.env(parent = emptyenv())
  seen$notes <- character(); seen$modals <- character(); seen$setup <- list(); seen$js <- character()
  workflow_data <- shiny::reactiveValues(tab_status = list(setup_import = "pending"),
    state_manager = list(workflow_type = "LFQ"), active_tab = function() "setup", processing_log = list())
  testthat::local_mocked_bindings(
    setup_shiny_logger = function() invisible(NULL),
    setupDirectories = function(base_dir, omic_types, label = NULL, force = FALSE, reuse_existing = FALSE) {
      seen$setup[[length(seen$setup) + 1L]] <- list(omics = omic_types, force = force)
      for (o in omic_types) dir.create(file.path(base_dir, "results", o), recursive = TRUE, showWarnings = FALSE)
      stats::setNames(lapply(omic_types, function(o) list(base_dir = file.path(base_dir, o),
        source_dir = file.path(base_dir, "scripts", o), results_dir = file.path(base_dir, "results", o))), omic_types)
    },
    mod_proteomics_ui = function(id) shiny::div(id = id),
    mod_proteomics_server = function(...) workflow_data,
    mod_lipidomics_ui = function(id) shiny::div(id = id),
    mod_lipidomics_server = function(...) workflow_data,
    showNotification = function(ui, ..., type = "default") {
      seen$notes <- c(seen$notes, paste(as.character(ui), collapse = " ")); invisible(NULL)
    },
    showModal = function(ui, ...) { seen$modals <- c(seen$modals, paste(as.character(ui), collapse = " ")); invisible(NULL) },
    removeModal = function(...) invisible(NULL),
    .env = env
  )
  testthat::local_mocked_bindings(
    runjs = function(code, ...) { seen$js <- c(seen$js, code); invisible(NULL) },
    .package = "shinyjs", .env = env
  )
  seen
}

test_that("A13: the first Overwrite press only asks; the confirmation deletes (force = TRUE)", {
  seen <- ux1222AppMocks()
  base <- withr::local_tempdir()
  dir.create(file.path(base, "demo"))
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    session$setInputs(selected_omics = "proteomics")
    session$setInputs(start_analysis = 1)
    session$setInputs(experiment_label = "demo", project_dir = base)
    session$setInputs(confirm_setup = 1)
    session$flushReact()
    expect_length(seen$setup, 0L)
    expect_true(any(grepl("already exists", seen$modals)))
    session$setInputs(overwrite_project = 1)
    session$flushReact()
    expect_length(seen$setup, 0L)
    expect_true(any(grepl("Delete the earlier results?", seen$modals, fixed = TRUE)))
    expect_true(any(grepl("permanently deletes the Proteomics folders", seen$modals)))
    session$setInputs(confirm_overwrite_project = 1)
    session$flushReact()
    expect_true(length(seen$setup) >= 1L)
    expect_true(seen$setup[[1L]]$force)
  }))
})

test_that("A14: an open analysis stays when untick, a new omic can still be added", {
  seen <- ux1222AppMocks()
  base <- withr::local_tempdir()
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    session$setInputs(selected_omics = "proteomics")
    session$setInputs(start_analysis = 1)
    session$setInputs(experiment_label = "demo", project_dir = base)
    session$setInputs(confirm_setup = 1)
    session$flushReact()
    expect_identical(values$initialized_omics, "proteomics")
    # G4-05: with data imported; an omic with nothing imported can be unticked.
    values$workflow_state$proteomics <- shiny::reactiveValues(tab_status = list(setup_import = "complete"))
    session$setInputs(selected_omics = character(0))
    session$flushReact()
    expect_identical(values$selected_omics, "proteomics")
    expect_true(any(grepl("analysis is open and stays open", seen$notes)))
    expect_true(any(grepl("Shiny.setInputValue('selected_omics', selectedOmics)", seen$js, fixed = TRUE)))
    session$setInputs(selected_omics = c("proteomics", "lipidomics"))
    session$flushReact()
    expect_identical(values$selected_omics, c("proteomics", "lipidomics"))
    expect_true("lipidomics" %in% values$initialized_omics)
  }))
})

test_that("A16: Import is refused while the format is unknown and auto-detect is on", {
  started <- 0L
  local_data <- list2env(list(detected_format = "unknown", psm_info = NULL))
  input <- list(format_override = "auto", taxon_id = 9606, organism_name = "Homo sapiens",
    mixed_species_fasta = FALSE, dia_route = "DIA")
  output <- new.env()
  observers <- NULL
  captured <- list()
  registerProtImportObservers(
    input = input, output = output, session = NULL, workflowData = list2env(list()), localData = local_data,
    experimentPaths = list(), useShinyFiles = FALSE,
    searchResultsPathReactive = function() "a.tsv", fastaPathReactive = function() "a.fasta",
    activeFormatReactive = function() "unknown",
    observeEventFn = function(eventExpr, handlerExpr, ...) {
      event <- substitute(eventExpr)
      # Forcing the handler runs it once (the Import button press).
      if (identical(deparse(event), "input$process_data")) captured$ran <<- force(handlerExpr)
      invisible(NULL)
    },
    startProcessingFn = function(...) started <<- started + 1L
  )
  expect_identical(started, 0L)
  expect_match(local_data$import_error, "Choose the format of your file", fixed = TRUE)
})

test_that("A43 (characterization, no behaviour change): a same-workflow re-import is accepted and leaves later steps complete", {
  manager <- newDIAStateAdapter(newWorkflowEntityStore(withr::local_tempdir(), "DIA-native", "DIA"),
    WorkflowState$new(audit_enabled = FALSE))
  withr::defer(closeDIAStateAdapter(manager))
  workflow <- list2env(list(state_manager = manager), parent = emptyenv())
  # The same route and format reach the import again: the owner accepts it.
  expect_identical(initializeDIANativeImport(workflow, NULL, NULL, "diann", "DIA"), manager)
  config <- omicGuiConfig("proteomics")
  keys <- vapply(config$shell$tabs, function(tab) tab$status_key, character(1))
  later <- setdiff(keys, keys[1:2])
  status <- stats::setNames(as.list(rep("complete", length(keys))), keys)
  workflow_data <- list2env(list(tab_status = status))
  completeOmicImport(workflow_data, config, "pending", notify = FALSE)
  expect_identical(workflow_data$tab_status[[keys[2]]], "pending")
  expect_true(all(unlist(workflow_data$tab_status[later]) == "complete"))
})
