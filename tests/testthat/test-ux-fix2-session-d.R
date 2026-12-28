library(testthat)

# Options that a session load filled in belong to the data they came with: after a new import they are the page's
# defaults again. A value the user has since changed by hand, and a list the user typed, are left alone. The import is
# each family's own commit.

# The Normalization tab of `omic` after a load filled `filled`, the user holding `shown`; then `import(bus)`.
# Returns the inputs that were put back to their defaults and the bus.
uxdNorm <- function(omic, filled, shown, import) {
  reset <- character()
  testthat::local_mocked_bindings(reset = function(id, ...) reset <<- c(reset, id), .package = "shinyjs")
  design <- omicGuiConfig(omic)$norm$ruv_design
  bus <- shiny::reactiveValues(state_update_trigger = 0, state_manager = NULL, ruv_control_list = c("g1", "g2"),
    session_control_list = c("g1", "g2"))
  norm <- shiny::reactiveValues()
  shiny::testServer(function(input, output, session) registerOmicNormRuvDesign(input, session, bus, design,
    normData = norm), {
    session$flushReact()
    do.call(session$setInputs, shown)
    norm$ruv_restore <- list(values = filled, at = Sys.time())
    session$flushReact()
    shiny::isolate(import(bus))
    session$flushReact()
    session$setInputs(new_data_caught_up = 1) # the browser's answer: its earlier changes have arrived
  })
  list(reset = reset, list = shiny::isolate(bus$ruv_control_list))
}

uxdFeatureImport <- function(omic) function(bus) {
  config <- omicGuiConfig(omic)
  table <- data.frame(id = c("g1", "g2"), s1 = c(1, 2))
  # The whole import, the reader stubbed: the loaded options end only when it is complete.
  config$import$process <- function(request, config) list(assays = list(a = table), data_format = "csv",
    column_mapping = list(), processing_log = list())
  processOmicImportFeatureTable(bus, list(), config, function(...) invisible(NULL),
    showNotification = function(...) NULL, removeNotification = function(...) NULL,
    logInfo = function(...) NULL)
}

filled <- list(ruv_k_rule = "user", ruv_k_user = 2, norm_method = "quantile")
# The method was changed by hand after the load.
shown <- list(ruv_k_rule = "user", ruv_k_user = 2, norm_method = "none")

test_that("lipidomics and metabolomics: a new import puts the loaded run's options back to the defaults", {
  for (omic in c("lipidomics", "metabolomics")) {
    after <- uxdNorm(omic, filled, shown, uxdFeatureImport(omic))
    expect_setequal(after$reset, c("ruv_k_rule", "ruv_k_user"))
    expect_null(after$list)
  }
})

test_that("RNA-seq: a new import puts the loaded run's options and test back to the defaults", {
  after <- uxdNorm("transcriptomics", filled, shown, uxdFeatureImport("transcriptomics"))
  expect_setequal(after$reset, c("ruv_k_rule", "ruv_k_user"))
  expect_null(after$list)

  other <- unname(daTestMethods()[[2L]])
  sent <- character()
  testthat::local_mocked_bindings(updateSelectInput = function(session, inputId, ..., selected = NULL) {
    if (identical(inputId, "da_test")) sent <<- c(sent, selected)
  }, .package = "shiny")
  bus <- shiny::reactiveValues(state_update_trigger = 0, state_manager = NULL, session_da_test = other)
  shiny::testServer(function(input, output, session) registerOmicDaTestRecommendation(input, session, bus), {
    session$setInputs(da_test = other)
    shiny::isolate(uxdFeatureImport("transcriptomics")(bus))
    session$flushReact()
    session$setInputs(new_data_test_caught_up = 1)
  })
  expect_identical(utils::tail(sent, 1L), unname(daTestMethods()[[1L]]))
})

test_that("proteomics: a new import puts the loaded run's options back to the defaults", {
  after <- uxdNorm("proteomics", filled, shown, function(bus) {
    bus$state_manager <- list(workflow_type = "DIA", setWorkflowType = function(type) invisible(NULL))
    result <- list(data = data.frame(Run = "s1", Protein.Group = "p1"), data_type = "peptide",
      column_mapping = list(run_col = "Run"))
    applyProtImportResultToWorkflow(bus, result, "diann", "x.fasta", logInfo = function(...) NULL,
      showNotification = function(...) NULL)
    completeProtImportSuccessState(bus, new.env(), result, "diann", complete = function(notify) NULL,
      removeModal = function() NULL, showNotification = function(...) NULL, messageFn = function(...) NULL)
  })
  expect_setequal(after$reset, c("ruv_k_rule", "ruv_k_user"))
  expect_null(after$list)
})

test_that("a list typed by hand is not a loaded one and stays", {
  after <- uxdNorm("lipidomics", list(), list(norm_method = "none"), function(bus) {
    bus$ruv_control_list <- "typed"
    uxdFeatureImport("lipidomics")(bus)
  })
  expect_identical(after$reset, character())
  expect_identical(after$list, "typed")
})
