# G2-31: pressing an approach that cannot be chosen keeps the earlier choice.
test_that("an unavailable approach keeps the earlier choice", {
  withr::local_options(MultiScholaR.ruv_design_panel = NULL)
  design <- omicGuiConfig("lipidomics")$norm$ruv_design
  chosen <- character()
  testthat::local_mocked_bindings(updateRadioButtons = function(session, inputId, ..., selected = NULL) chosen <<- selected,
    showNotification = function(ui, ...) invisible(NULL), .package = "shiny")
  shiny::testServer(function(input, output, session) {
    registerOmicNormRuvDesign(input, session, list(state_manager = NULL, ruv_control_list = NULL, state_update_trigger = 0), design)
  }, {
    session$setInputs(ruv_design = "groups_all_features")
    session$setInputs(ruv_design = "technical_replicates")
    expect_identical(chosen, "groups_all_features")
  })
})

# G2-27: the RUV results table draws with and without a best percentage.
test_that("no row is highlighted without a best percentage", {
  styled <- 0L
  testthat::local_mocked_bindings(resolveProtNormRuvOptimizationTable = function(normData) NULL)
  for (best in list(NULL, NA_real_, 50)) {
    shiny::testServer(function(input, output, session) {
      renderProtNormRuvOptimizationTable(shiny::reactiveValues(ruv_optimization_result = list(best_percentage = best)),
        renderDataTableFn = function(expr, ...) expr,
        prepareOptimizationResultsTableFn = function(x) list(hasResults = TRUE, results = data.frame(percentage = 50),
          bestPercentage = best),
        formatStyleFn = function(table, ...) { styled <<- styled + 1L; table })
    }, {})
  }
  expect_identical(styled, 1L)
})
