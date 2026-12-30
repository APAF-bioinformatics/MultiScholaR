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
    for (text in c(protNormRuvFailedTexts(), protNormRuvPendingText())) {
      expect_match(text, "'Skip RUV' in the options of the Normalisation tab", fixed = TRUE)
      expect_false(grepl("at the top", text, fixed = TRUE))
    }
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
  expect_match(text, "is optional: it only records this choice", fixed = TRUE)
  expect_false(grepl("has not run yet", text, fixed = TRUE))
  withr::with_options(list(MultiScholaR.ruv_design_panel = FALSE), expect_match(buildProtNormCompletionNotification("limpa_none"), "'Skip RUV' is chosen", fixed = TRUE))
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
    successNotification = "Correlation filtering completed! Ready for differential abundance analysis.",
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
  expect_match(none$summary, "Ready for differential abundance analysis.", fixed = TRUE)
})

test_that("A3, A35: the correlation tab's texts match what the buttons do", {
  html <- function(slot) as.character(omicNormCorrelationFilterTab(identity, slot))
  limpa <- html("ruv_covariates_panel")
  expect_false(grepl("FINAL STEP|will be flagged|Skip Filtering", limpa))
  bar <- as.character(omicNormActionBar(identity, omicGuiConfig("proteomics")$norm))
  expect_match(bar, "Skip the correlation filter (keep all samples)", fixed = TRUE)
  # G3-10: the route words the two help texts on the server.
  settings <- as.character(omicNormFilterSettings(identity, omicGuiConfig("proteomics")$norm))
  expect_match(settings, "correlation_help", fixed = TRUE)
  expect_match(omicNormCorrelationHelp("DIA_LIMPA")$filter, "Compute RUV-III Covariates", fixed = TRUE)
  expect_match(as.character(omicNormFilterSettings(identity, omicGuiConfig("lipidomics")$norm)),
    "removed from the rest of the analysis", fixed = TRUE)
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

test_that("A37: the RUV QC tab presents the control search apart from what the run used", {
  withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
  config <- omicGuiConfig("proteomics")$norm
  expect_false(grepl("Parameter Optimisation", config$ruv_heading, fixed = TRUE))
  expect_match(config$ruv_help, "search over several percentages", fixed = TRUE)
  expect_match(omicNormRuvSearchNote(list(design = "groups_all_features", k_rule = "num_sv_be"), "proteins"),
    "did not choose", fixed = TRUE)
  html <- as.character(omicNormRuvSingleResult(identity))
  expect_match(html, "What RUV used in this run", fixed = TRUE)
  expect_match(html, "The control search of earlier versions", fixed = TRUE)
  summary <- buildProtNormRuvOptimizationSummary(list(best_percentage = 100, best_k = 2L, best_control_genes_index = c(TRUE, TRUE),
    separation_metric_used = "max_difference"), "covariates", "group")
  expect_match(summary, "Control proteins: 2", fixed = TRUE)
})

test_that("V-14: a skipped RUV run says RUV was not used, with no NA values or mode, and the toast does not point to the empty tab", {
  skipped <- buildProtNormSkippedRuvResult()
  text <- buildProtNormRuvOptimizationSummary(skipped, "manual", "group")
  expect_match(text, "No RUV was used in this run", fixed = TRUE)
  expect_false(grepl("NA|Manual selection", text))
  table <- prepareProtNormOptimizationResultsTable(skipped)
  expect_match(table$results$Message, "No RUV was used in this run", fixed = TRUE)
  drawn <- character()
  renderer <- renderProtNormRuvCanonicalCorrelationPlot(list(ruv_optimization_result = skipped), renderPlotFn = function(expr, ...) eval(substitute(expr), parent.frame()),
    plotNewFn = function() NULL, textFn = function(x, y, label, ...) drawn <<- label)
  expect_match(drawn, "No RUV was used in this run", fixed = TRUE)
  for (mode in c("skip", "automatic", "covariates"))
    expect_false(grepl("Post-Normalisation QC", buildProtNormCompletionNotification(mode), fixed = TRUE))
})

test_that("the other omics' correlation tab and plot note are unchanged", {
  config <- omicGuiConfig("lipidomics")$norm
  expect_match(as.character(omicNormActionBar(identity, config)), "Skip the correlation filter (keep all samples)", fixed = TRUE)
  expect_match(as.character(omicNormFilterSettings(identity, config)), "removed from the rest of the analysis", fixed = TRUE)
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

uxAlt <- function(normData, pending = FALSE, stage = "ruv_corrected") {
  dir <- withr::local_tempdir()
  alt <- NULL
  shiny::testServer(function(input, output, session) {
    data <- do.call(shiny::reactiveValues, c(list(plot_refresh_trigger = 0L, assay_names = "protein", normalization_complete = TRUE), normData))
    output$image <- omicNormQcImageRenderer(data, list(qc = dir), qcDirKey = "qc", noRuvNote = TRUE, ruvPendingFn = function() pending)(1L, "pca", stage)
  }, {
    alt <<- output$image$alt
  })
  alt
}

test_that("B-1: the RUV view's note follows the run: pending on limpa, none after a declared None, drawing failure otherwise", {
  same <- list(normalized_protein_obj = list(1), ruv_normalized_obj = list(1))
  distinct <- list(normalized_protein_obj = list(1), ruv_normalized_obj = list(2))
  expect_identical(uxAlt(same, pending = TRUE), "Appears after you press 'Compute RUV-III Covariates'.")
  none <- c(distinct, list(ruv_optimization_result = list(ruv_skipped = TRUE)))
  expect_identical(uxAlt(none), "No RUV in this run, so there is no RUV view.")
  expect_match(uxAlt(distinct), "^Plot could not be drawn:")
  expect_match(uxAlt(distinct, pending = TRUE, stage = "post_norm"), "^Plot could not be drawn:")
})

test_that("B-2: the Run button's busy state follows the runner the omic's server installs", {
  rec <- new.env()
  rec$toggles <- logical()
  testthat::local_mocked_bindings(toggleState = function(id = NULL, condition = NULL, ...) {
    if (identical(id, "run_normalization")) rec$toggles <- c(rec$toggles, isTRUE(condition))
    invisible(NULL)
  }, .package = "shinyjs")
  testthat::local_mocked_bindings(updateActionButton = function(...) invisible(NULL), .package = "shiny")
  active <- shiny::reactiveVal(NULL)
  testthat::local_mocked_bindings(
    registerOmicNormRuvDesign = function(...) NULL,
    registerOmicNormStageGrid = function(...) NULL,
    # as the real server: the runner is installed when it runs, not before
    omicGuiFunction = function(name) function(input, output, session, context) {
      session$userData$workflow_omics_actions <- list(proteomics = list(step = list(active = function() active())))
    })
  shiny::testServer(mod_omic_norm_server, args = list(workflow_data = shiny::reactiveValues(), experiment_paths = list(),
    omic_type = "proteomics", experiment_label = "x", selected_tab = NULL, config = omicGuiConfig("proteomics")$norm), {
    session$flushReact()
    active("step")
    session$flushReact()
    active(NULL)
    session$flushReact()
    expect_identical(rle(rec$toggles)$values, c(TRUE, FALSE, TRUE))
  })
})

test_that("S-2: the summary box shows what was used and the headings are true under every option", {
  used <- list(best_percentage = 100, best_k = 2L, best_control_genes_index = c(TRUE, TRUE, FALSE), separation_metric_used = "max_difference",
    best_separation_score = 0.5, best_composite_score = 0.4, sweep_diagnostic = list(best_percentage = 50, best_k = 3L))
  text <- buildProtNormRuvOptimizationSummary(used, "covariates", "group")
  expect_match(text, "^RUV used in this run")
  expect_false(grepl("Automatic RUV", text, fixed = TRUE))
  expect_match(text, "Control proteins: 2", fixed = TRUE)
  withr::with_options(list(MultiScholaR.ruv_design_panel = TRUE), {
    config <- omicGuiConfig("proteomics")$norm
    # G3-08: the help names the search; whether it chose anything is said per run.
    expect_match(config$ruv_help, "search over several percentages of control proteins", fixed = TRUE)
    expect_identical(omicNormRuvSearchNote(list(design = "groups_all_features", k_rule = "sweep_bounded"), "proteins"),
      "In this run it chose the number of factors.")
    expect_match(as.character(omicNormRuvSingleResult(identity)), "What RUV used in this run", fixed = TRUE)
  })
  withr::with_options(list(MultiScholaR.ruv_design_panel = FALSE), {
    config <- omicGuiConfig("proteomics")$norm
    expect_identical(config$ruv_heading, "RUV Parameter Optimisation Results")
    expect_false(grepl("reference only", config$ruv_help, ignore.case = TRUE))
    expect_match(as.character(omicNormRuvSingleResult(identity)), "Optimisation Summary", fixed = TRUE)
  })
})

test_that("N-3: after the normalisation with no RUV result the RUV boxes say when it appears", {
  data <- list2env(list(normalization_complete = TRUE, ruv_optimization_result = NULL))
  text <- NULL
  renderProtNormRuvOptimizationSummary(data, renderTextFn = function(expr) text <<- eval(substitute(expr), parent.frame()))
  expect_match(text, "Compute RUV-III Covariates", fixed = TRUE)
  expect_false(grepl("Run normalisation", text, fixed = TRUE))
})

test_that("S-3 (V-15): the selector shows the method used by its code and goes back when the route changes", {
  calls <- list()
  testthat::local_mocked_bindings(updateSelectInput = function(session, inputId, label = NULL, choices = NULL, selected = NULL, ...)
    calls[[length(calls) + 1L]] <<- list(selected = selected, label = label), .package = "shiny")
  testthat::local_mocked_bindings(disable = function(...) NULL, enable = function(...) NULL, .package = "shinyjs")
  for (method in c("cyclicloess", "quantile", "none")) {
    testthat::local_mocked_bindings(diaLimpaNormMethod = function(manager) method)
    expect_true(updateProtNormMethodSelector(NULL, list(workflow_type = "DIA_LIMPA")))
    expect_identical(calls[[length(calls)]]$selected, method)
  }
  expect_match(calls[[length(calls) - 2L]]$label, "cyclic loess", fixed = TRUE)
  expect_false(updateProtNormMethodSelector(NULL, list(workflow_type = "DIA"), previousLimpa = TRUE))
  expect_identical(calls[[length(calls)]]$selected, "cyclicloess")
})

test_that("R-S1: through the tab's own wiring, the RUV view note follows a change of the RUV choice after the normalisation", {
  dir <- withr::local_tempdir()
  testthat::local_mocked_bindings(registerOmicNormRuvDesign = function(...) NULL, omicGuiFunction = function(name) function(...) NULL)
  workflow <- shiny::reactiveValues(state_manager = list(workflow_type = "DIA_LIMPA", current_state = "correlation_filtered"),
    ruv_correction_selected = TRUE)
  shiny::testServer(mod_omic_norm_server, args = list(workflow_data = workflow, experiment_paths = list(protein_qc_dir = dir),
    omic_type = "proteomics", experiment_label = "x", selected_tab = NULL, config = omicGuiConfig("proteomics")$norm), {
    normData <- session$returned
    normData$assay_names <- "protein"
    normData$normalized_protein_obj <- normData$ruv_normalized_obj <- list(1)
    normData$normalization_complete <- TRUE
    session$flushReact()
    expect_identical(output$pca_ruv_corrected_assay1$alt, "Appears after you press 'Compute RUV-III Covariates'.")
    workflow$ruv_correction_selected <- FALSE
    session$flushReact()
    expect_identical(output$pca_ruv_corrected_assay1$alt, "No RUV in this run, so there is no RUV view.")
    workflow$ruv_correction_selected <- TRUE
    session$flushReact()
    expect_match(output$pca_ruv_corrected_assay1$alt, "^Appears after you press")
  })
})

test_that("R-S2, O-1: the summary box labels the control search and still shows what was used when no search ran", {
  searched <- list(best_percentage = 100, best_k = 2L, best_control_genes_index = c(TRUE, TRUE, FALSE), separation_metric_used = "max_difference",
    best_separation_score = 0.5, best_composite_score = 0.4, k_penalty_weight = 0.5, adaptive_k_penalty_used = TRUE, sample_size = 12L,
    sweep_diagnostic = list(best_percentage = 50, best_k = 3L))
  text <- buildProtNormRuvOptimizationSummary(searched, "covariates", "group")
  expect_match(text, "^RUV used in this run")
  expect_match(text, "The control search (it set k only under the Separation rule without your own control list; otherwise shown for reference):", fixed = TRUE)
  for (line in c("Best percentage: 50.0%", "Best k value: 3", "Separation score: 0.5000", "Composite score: 0.4000",
    "Separation metric: max_difference", "K penalty weight: 0.5", "Adaptive penalty: TRUE", "Sample size: 12", "Control proteins: 2"))
    expect_match(text, line, fixed = TRUE, info = line)
  # DIA with limpa under a new design: no search, no metric, no percentage; the box must not be empty (O-1)
  limpa <- list(best_percentage = NA_real_, best_k = 2L, best_control_genes_index = c(TRUE, TRUE), best_separation_score = NA_real_)
  text <- buildProtNormRuvOptimizationSummary(limpa, "covariates", "group")
  expect_true(length(text) == 1L && nzchar(text))
  expect_match(text, "Number of factors (k): 2", fixed = TRUE)
  expect_false(grepl("NA%|control search", text))
})
