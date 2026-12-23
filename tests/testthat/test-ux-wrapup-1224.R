# UX review wrap-up (audit findings F-1 to F-5, R-1): texts that were false in a named combination. Each test fails on
# 04c504a5f.

test_that("F-1: after a failed RUV request the no-RUV notice says the press is needed, not optional", {
  testthat::local_mocked_bindings(
    omicNormRuvDesignChoice = function(...) list(ruv_design = "none"),
    omicNormRuvInput = function(...) list(),
    omicNormRuvRunTable = function(...) list())
  notice <- function(bus) buildProtNormCompletionNotification(protNormLimpaNoticeMode(list(), bus, list(ruv_mode = "covariates")))
  failed <- notice(list(ruv_run_failed = TRUE))
  expect_false(grepl("optional", failed, fixed = TRUE))
  expect_match(failed, "press \"Compute RUV-III Covariates\" to confirm your choice", fixed = TRUE)
  expect_match(notice(list()), "is optional: it only records this choice", fixed = TRUE)
})

wrapupPlaceholders <- function(result) {
  plotted <- NULL
  data <- list(ruv_optimization_result = result, normalization_complete = TRUE)
  renderProtNormRuvCanonicalCorrelationPlot(data, renderPlotFn = function(expr) eval(substitute(expr), parent.frame()),
    plotNewFn = function() NULL, textFn = function(x, y, labels, ...) plotted <<- labels)
  list(plot = plotted, table = prepareProtNormOptimizationResultsTable(result)$results$Message)
}

test_that("F-2: a held result with no search does not tell the user to run the normalisation", {
  none <- wrapupPlaceholders(list(best_percentage = NA_real_, best_k = 2L, k_sweep = NULL))
  expect_match(none$plot, "No control search ran in this run", fixed = TRUE)
  expect_identical(none$table, "No control search ran in this run, so there is nothing to show here.")
  separation <- wrapupPlaceholders(list(best_percentage = NA_real_, best_k = 2L, k_sweep = list(best_k = 2L)))
  expect_false(grepl("No control search|Run normalization", paste(separation$plot, separation$table)))
  expect_identical(separation$table, "The Separation rule's plot for this run is shown with the RUV design settings.")
  # without any result the earlier text stands
  expect_identical(wrapupPlaceholders(NULL)$table, "Run normalization to see optimization results")
})

test_that("F-3: the search block's label and the table's help allow for the user's own control list", {
  used <- list(best_percentage = 100, best_k = 2L, best_control_genes_index = c(TRUE, TRUE),
    sweep_diagnostic = list(best_percentage = 50, best_k = 3L), ruv_control_rule = "supplied_list")
  expect_match(buildProtNormRuvOptimizationSummary(used, "covariates", "group"),
    "under the Separation rule without your own control list", fixed = TRUE)
  withr::with_options(list(MultiScholaR.ruv_design_panel = TRUE),
    expect_match(as.character(omicNormRuvSingleResult(identity)),
      "with the Separation rule without your own control list", fixed = TRUE))
})

test_that("F-4, F-5: the limpa summary states a missing share truthfully and says where the Separation rule's plot is", {
  limpa <- list(best_percentage = NA_real_, best_k = 2L, best_control_genes_index = c(TRUE, TRUE, TRUE),
    ruv_applied = TRUE, ruv_k_rule = "sweep_bounded", k_sweep = list(best_k = 2L))
  text <- buildProtNormRuvOptimizationSummary(limpa, "covariates", "group")
  expect_match(text, "Share of proteins used as controls: not recorded", fixed = TRUE)
  expect_match(text, "The Separation rule set k", fixed = TRUE)
  estimated <- utils::modifyList(limpa, list(ruv_k_rule = "num_sv_be", k_sweep = NULL, best_control_genes_index = NULL))
  text <- buildProtNormRuvOptimizationSummary(estimated, "covariates", "group")
  expect_match(text, "Share of proteins used as controls: not applicable", fixed = TRUE)
  expect_false(grepl("Separation rule", text, fixed = TRUE))
})

test_that("R-1: the Undo question mentions a running step only while the tab's step is running", {
  manager <- structure(new.env(), class = c("DIAStateAdapter", "environment"))
  manager$.context <- list(snapshot = list(state_history = list("raw_data_s4", "qvalue_filtered")),
    store = list(execution_owner = NULL))
  asked <- character()
  testthat::local_mocked_bindings(modalDialog = function(title, text, ...) asked <<- c(asked, text),
    showModal = function(ui, ...) invisible(force(ui)), .package = "shiny")
  workflow <- shiny::reactiveValues(state_manager = manager)
  phase <- NULL
  shiny::testServer(function(input, output, session) {
    installWorkflowManagedStep(session, input, workflow, "peptide_qvalue_filter", publication = list(),
      ui = list(label = "q-value filter", notification = "q"), deliver = function(result) NULL)
    installQcUndoGuard(input, "revert_x", workflow, undo = function() NULL)
  }, {
    registered <- session$userData$qc_managed_steps[[session$ns("step")]]
    expect_true(is.function(registered$active))
    session$setInputs(revert_x = 1)
    session$userData$qc_managed_steps[[session$ns("step")]] <- list(active = function() list(phase = "running"))
    session$setInputs(revert_x = 2)
  })
  expect_false(grepl("still running", asked[[1L]], fixed = TRUE))
  expect_match(asked[[2L]], "A step that is still running is stopped.", fixed = TRUE)
})
