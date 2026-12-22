# UX review 2026-12-22, package norm: A3, A4, A5, A35, A36, A37, A39. Each test fails on 813dd13eb.

uxNoRuv <- "No removal of unwanted variation"

test_that("A5: the refusal texts name the option that is on screen, per route", {
  withr::with_options(list(MultiScholaR.ruv_design_panel = NULL), {
    texts <- protNormRuvFailedTexts()
    for (text in c(texts, protNormRuvPendingText())) {
      expect_match(text, uxNoRuv, fixed = TRUE)
      expect_false(grepl("Skip RUV|No RUV'|normalisation tab", text))
    }
  })
  withr::with_options(list(MultiScholaR.ruv_design_panel = FALSE), {
    for (text in c(protNormRuvFailedTexts(), protNormRuvPendingText())) expect_match(text, "'Skip RUV'", fixed = TRUE)
  })
})

test_that("A4: with no removal of unwanted variation chosen the completion notice does not tell the user to compute RUV-III", {
  testthat::local_mocked_bindings(
    omicNormRuvDesignChoice = function(...) list(ruv_design = "none"),
    omicNormRuvInput = function(...) list(),
    omicNormRuvRunTable = function(...) list())
  mode <- protNormLimpaNoticeMode(list(), list(), list(ruv_mode = "covariates"))
  expect_identical(mode, "limpa_none")
  text <- buildProtNormCompletionNotification(mode)
  expect_match(text, "no RUV is computed", fixed = TRUE)
  expect_false(grepl("has not run yet", text, fixed = TRUE))
  testthat::local_mocked_bindings(omicNormRuvDesignChoice = function(...) list(ruv_design = "legacy"))
  expect_identical(protNormLimpaNoticeMode(list(), list(), list(ruv_mode = "covariates")), "covariates")
})

uxCorrelation <- function(selected) {
  bus <- list2env(list(state_manager = list(workflow_type = "DIA_LIMPA", current_state = "correlation_filtered"),
    ruv_correction_selected = selected))
  output <- new.env()
  notes <- character()
  testthat::local_mocked_bindings(
    readDIAStateMetadata = function(manager, reference = NULL) list(data = list(components = list(a = 1),
      metadata = list(proteins = 10L), dimensions = list(columns = c("id", "S1", "S2")), slots = list(protein_id_column = "id"))),
    commitDIAReferenceState = function(...) invisible(NULL),
    getDIAStateReference = function(...) "reference")
  suppressWarnings(suppressMessages(completeProtNormCorrelationWorkflow(finalS4ForDe = "final", workflowData = bus,
    output = output, normData = new.env(), correlationThreshold = 0.8, skipped = FALSE,
    successNotification = "Correlation filtering completed! Ready for differential expression analysis.",
    completionMessage = "done", messagePrefix = "Correlation",
    showNotificationFn = function(message, type, duration) notes[[length(notes) + 1L]] <<- message,
    renderTextFn = function(text) text, messageFn = function(...) NULL)))
  list(summary = output$correlation_filter_summary, notes = notes)
}

test_that("A3: after the correlation filter on DIA with limpa the text names the RUV step still to do", {
  chosen <- uxCorrelation(TRUE)
  expect_false(grepl("Ready for differential", chosen$summary, fixed = TRUE))
  expect_match(chosen$summary, "press 'Compute RUV-III Covariates'", fixed = TRUE)
  expect_match(chosen$notes[[1L]], "press 'Compute RUV-III Covariates'", fixed = TRUE)
  none <- uxCorrelation(FALSE)
  expect_match(none$summary, "Ready for differential expression analysis.", fixed = TRUE)
})

test_that("A3, A35: the correlation tab's texts match what the buttons do", {
  html <- function(slot) as.character(omicNormCorrelationFilterTab(identity, slot))
  limpa <- html("ruv_covariates_panel")
  expect_false(grepl("FINAL STEP|will be flagged|Skip Filtering", limpa))
  expect_match(limpa, "Samples with correlation below this threshold are removed", fixed = TRUE)
  expect_match(limpa, "Skip the correlation filter (keep all samples)", fixed = TRUE)
  expect_match(limpa, "Compute RUV-III Covariates", fixed = TRUE)
  expect_match(html(NULL), "FINAL STEP", fixed = TRUE)
})

test_that("A36: a skipped RUV stage says no RUV was chosen", {
  dir <- withr::local_tempdir()
  alt <- NULL
  shiny::testServer(function(input, output, session) {
    normData <- shiny::reactiveValues(plot_refresh_trigger = 0L, assay_names = "protein", normalization_complete = TRUE,
      normalized_protein_obj = list(1), ruv_normalized_obj = list(1))
    output$image <- omicNormQcImageRenderer(normData, list(qc = dir), qcDirKey = "qc", noRuvNote = TRUE)(1L, "pca", "ruv_corrected")
  }, {
    alt <<- output$image$alt
  })
  expect_identical(alt, "No RUV in this run, so there is no RUV view.")
})

test_that("A37: the RUV QC tab presents the control search as reference and the summary as what the run used", {
  config <- omicGuiConfig("proteomics")$norm
  expect_false(grepl("Parameter Optimization", config$ruv_heading, fixed = TRUE))
  expect_match(config$ruv_help, "reference only", fixed = TRUE)
  html <- as.character(omicNormRuvSingleResult(identity))
  expect_match(html, "What RUV used in this run", fixed = TRUE)
  expect_match(html, "Reference only", fixed = TRUE)
  summary <- buildProtNormRuvOptimizationSummary(list(best_percentage = 100, best_k = 2L, best_control_genes_index = c(TRUE, TRUE),
    separation_metric_used = "max_difference"), "covariates", "group")
  expect_match(summary, "Control proteins: 2", fixed = TRUE)
})

test_that("A39: the proteomics tab registers the Run button's busy state", {
  registered <- NULL
  testthat::local_mocked_bindings(
    registerOmicNormRunButtonState = function(session, omicType, runLabel = NULL) registered <<- omicType,
    registerOmicNormRuvDesign = function(...) NULL,
    registerOmicNormStageGrid = function(...) NULL,
    omicGuiFunction = function(name) function(...) NULL)
  workflow <- shiny::reactiveValues()
  shiny::testServer(mod_omic_norm_server, args = list(workflow_data = workflow, experiment_paths = list(), omic_type = "proteomics",
    experiment_label = "x", selected_tab = NULL, config = omicGuiConfig("proteomics")$norm), {
    expect_identical(registered, "proteomics")
  })
})

test_that("V-14: a skipped RUV run says RUV was not used, with no NA values or mode, and the toast does not point to the empty tab", {
  skipped <- buildProtNormSkippedRuvResult()
  text <- buildProtNormRuvOptimizationSummary(skipped, "manual", "group")
  expect_match(text, "RUV was not used in this run", fixed = TRUE)
  expect_false(grepl("NA|Manual selection", text))
  table <- prepareProtNormOptimizationResultsTable(skipped)
  expect_match(table$results$Message, "RUV was not used in this run", fixed = TRUE)
  drawn <- character()
  renderer <- renderProtNormRuvCanonicalCorrelationPlot(list(ruv_optimization_result = skipped), renderPlotFn = function(expr) eval(substitute(expr), parent.frame()),
    plotNewFn = function() NULL, textFn = function(x, y, label, ...) drawn <<- label)
  expect_match(drawn, "RUV was not used in this run", fixed = TRUE)
  for (mode in c("skip", "automatic", "covariates"))
    expect_false(grepl("Post-Normalisation QC", buildProtNormCompletionNotification(mode), fixed = TRUE))
})

test_that("V-15: the greyed method box on DIA with limpa is given the method used", {
  # The observer needs a running session; its call is the unit under test, so its source is read.
  src <- gsub("\\s+", " ", paste(deparse(registerProtNormServerObservers), collapse = " "))
  expect_match(src, 'updateSelectInput(session, "norm_method", selected =', fixed = TRUE)
})

test_that("the other omics' correlation tab and plot note are unchanged", {
  html <- as.character(omicNormCorrelationFilterTab(identity, NULL))
  expect_match(html, "Skip Filtering &amp; Proceed to DE", fixed = TRUE)
  expect_match(html, "Samples with correlation below this threshold will be flagged", fixed = TRUE)
  dir <- withr::local_tempdir()
  alt <- NULL
  shiny::testServer(function(input, output, session) {
    normData <- shiny::reactiveValues(plot_refresh_trigger = 0L, assay_names = "A", normalization_complete = TRUE,
      post_norm_obj = list(1), ruv_corrected_obj = list(1))
    output$image <- omicNormQcImageRenderer(normData, list(qc = dir), qcDirKey = "qc")(1L, "pca", "ruv_corrected")
  }, {
    alt <<- output$image$alt
  })
  expect_match(alt, "^Plot not produced for this route:")
})
