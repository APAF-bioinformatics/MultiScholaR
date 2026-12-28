library(testthat)

# What a session load filled in ends only when a new import is complete. An import that fails, is refused or is
# cancelled leaves the loaded options and lists as they were, at each of the four places that end them.

uxfBus <- function(...) shiny::reactiveValues(state_update_trigger = 0, state_manager = NULL,
  ruv_control_list = c("g1", "g2"), session_control_list = c("g1", "g2"), session_norm_tab = list(ruv_inputs = list()),
  session_da_test = "limma_voom", ...)
uxfHeld <- function(bus) shiny::isolate(list(new_data_at = bus$new_data_at, list = bus$ruv_control_list,
  loaded = bus$session_control_list, norm = bus$session_norm_tab, test = bus$session_da_test))
uxfKept <- list(new_data_at = NULL, list = c("g1", "g2"), loaded = c("g1", "g2"), norm = list(ruv_inputs = list()),
  test = "limma_voom")
uxfQuiet <- function(expr) {
  value <- NULL
  utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
  value
}

test_that("proteomics import: nothing ends before the import is complete, and it does when it completes", {
  bus <- uxfBus()
  shiny::isolate(bus$state_manager <- list(workflow_type = "DIA", setWorkflowType = function(type) invisible(NULL)))
  result <- list(data = data.frame(Run = "s1", Protein.Group = "p1"), data_type = "peptide",
    column_mapping = list(run_col = "Run"))
  shiny::isolate(uxfQuiet(applyProtImportResultToWorkflow(bus, result, "diann", "x.fasta", logInfo = function(...) NULL,
    showNotification = function(...) NULL)))
  # the FASTA, the organism count or the configuration may still fail here
  expect_identical(uxfHeld(bus), uxfKept)
  done <- function(local) shiny::isolate(uxfQuiet(completeProtImportSuccessState(bus, local, result, "diann",
    complete = function(notify) NULL, removeModal = function() NULL, showNotification = function(...) NULL,
    messageFn = function(...) NULL)))
  # the organism window is open: Cancel is still possible
  waiting <- new.env(); waiting$waiting_for_organism_selection <- TRUE
  done(waiting)
  expect_identical(uxfHeld(bus), uxfKept)
  done(new.env())
  after <- uxfHeld(bus)
  expect_s3_class(after$new_data_at, "POSIXct")
  expect_null(after$list)
  expect_null(after$loaded)
})

test_that("lipid, metabolite and RNA import: an import that fails at its last step leaves what the load filled", {
  for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
    config <- omicGuiConfig(omic)
    config$import$process <- function(request, config) list(assays = list(a = data.frame(id = "g1", s1 = 1)),
      data_format = "csv", column_mapping = list(), processing_log = list())
    bus <- uxfBus()
    outcome <- shiny::isolate(uxfQuiet(processOmicImportFeatureTable(bus, list(), config,
      function(...) stop("the page could not be marked"), showNotification = function(...) NULL,
      removeNotification = function(...) NULL, logError = function(...) NULL, logInfo = function(...) NULL)))
    expect_identical(outcome$status, "error", info = omic)
    expect_identical(uxfHeld(bus), uxfKept, info = omic)
  }
})

test_that("proteomics design folder: a refused import leaves what the load filled", {
  testthat::local_mocked_bindings(protDesignFastaSource = function(...) list(file = NULL))
  borrowed <- new.env(parent = environment())
  for (e in parse(testthat::test_path("test-kit353-r13-refused-import.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, borrowed)
  }
  workflow <- borrowed$kit353R13Session()
  workflow$ruv_control_list <- c("g1", "g2")
  workflow$session_control_list <- c("g1", "g2")
  workflow$session_norm_tab <- list(ruv_inputs = list())
  workflow$session_da_test <- "limma_voom"
  result <- uxfQuiet(borrowed$kit353R13Import(workflow, function(workflowData, experimentPaths, importArtifacts,
      importedArtifacts, taxonId, organismName, session, qcTrigger, designImported = NULL) {
    runProtDesignImportConfirmationFlowNow(workflowData, experimentPaths, importArtifacts, importedArtifacts, taxonId,
      organismName, session, qcTrigger, "done", "importing_design",
      hydrateFastaSidecar = function(...) invisible(NULL), hydrateUniprotSidecar = function(...) invisible(NULL),
      initializeWorkflowState = function(...) "LFQ",
      buildStateCheckpointFn = function(...) stop("checkpoint refused"),
      completePostCheckpointFn = function(...) invisible(NULL))
  }))
  expect_false(result$ok)
  expect_identical(uxfHeld(workflow), uxfKept)
})

test_that("lipid and metabolite design folder: a commit that fails leaves what the load filled", {
  skip_if_not(workflowOwnerCapable())
  for (omic in c("lipidomics", "metabolomics")) {
    fixture <- designImportRefusalFixture(omic)
    root <- withr::local_tempdir()
    fixture$write(root, fixture$payload)
    config <- validateOmicGuiConfig(omicGuiConfig(omic))
    config$design$design_import$qc_baseline <- function(...) invisible(NULL)
    config$design$record_provenance <- function(...) stop("the record could not be written")
    bus <- fixture$workflow
    bus$ruv_control_list <- c("g1", "g2")
    bus$session_control_list <- c("g1", "g2")
    failure <- tryCatch(uxfQuiet(shiny::withReactiveDomain(omicsOwnerSession(), {
      imported <- readOmicsDesignImport(root, config, fixture$paths$source_dir)
      commitOmicsDesignImport(bus, imported, fixture$paths$source_dir, config)
    })), error = conditionMessage)
    expect_match(failure, "the record could not be written", info = omic)
    expect_null(shiny::isolate(bus$new_data_at), info = omic)
  }
})
