library(testthat)

# After a successful session load the Summary shows no report link or copy status from before it, and the enrichment and
# summary step marks describe the loaded session. A load that does not go through leaves them as they were.

.uxl_bus <- function(status = list(differential_expression = "pending", enrichment_analysis = "complete",
    session_summary = "complete")) {
  shiny::reactiveValues(tab_status = status, state_manager = NULL, da_analysis_results_list = NULL,
    native_session_restored = NULL, analysis_restart = NULL, analysis_undone = NULL)
}

test_that("a load clears what the Summary holds and marks it not done; without a load it stays", {
  bus <- .uxl_bus()
  cleared <- 0L
  shiny::testServer(function(input, output, session) {
    onOmicAnalysisRestart(bus, function() cleared <<- cleared + 1L, "session_summary")
  }, {
    session$flushReact()
    bus$state_update_trigger <- 1
    session$flushReact()
    expect_identical(cleared, 0L)
    expect_identical(shiny::isolate(bus$tab_status$session_summary), "complete")
    bus$native_session_restored <- Sys.time()
    session$flushReact()
    expect_identical(cleared, 1L)
    expect_identical(shiny::isolate(bus$tab_status$session_summary), "pending")
    # the other marks are not this step's
    expect_identical(shiny::isolate(bus$tab_status$enrichment_analysis), "complete")
  })
})

test_that("the other steps' tabs are not cleared by a load", {
  bus <- .uxl_bus(list(differential_expression = "complete"))
  cleared <- 0L
  shiny::testServer(function(input, output, session) {
    onOmicAnalysisRestart(bus, function() cleared <<- cleared + 1L, "differential_expression")
  }, {
    session$flushReact()
    bus$native_session_restored <- Sys.time()
    session$flushReact()
    expect_identical(cleared, 0L)
    expect_identical(shiny::isolate(bus$tab_status$differential_expression), "complete")
  })
})

test_that("a session without enrichment results leaves none on the page and the step not done", {
  tab <- list2env(list(all_enrichment_results = list(a = 1), enrichment_results = 1, analysis_complete = TRUE,
    da_results_data = "earlier"))
  ran <- NULL
  bus <- .uxl_bus()
  shiny::isolate(showOmicEnrichLoadedSession(NULL, tab, bus, list(), function(value) ran <<- value))
  expect_false(tab$analysis_complete)
  expect_identical(tab$all_enrichment_results, list())
  expect_null(tab$enrichment_results)
  expect_null(tab$da_results_data)
  expect_identical(shiny::isolate(bus$tab_status$enrichment_analysis), "pending")
})

test_that("a session that brings enrichment results marks the step done", {
  testthat::local_mocked_bindings(holdOmicEnrichManifest = function(...) TRUE,
    restoreOmicEnrichRun = function(...) invisible(TRUE))
  bus <- .uxl_bus(list(enrichment_analysis = "pending"))
  shiny::isolate(bus$state_manager <- structure(list(.context = list(snapshot = list(enrichment_results = "run"))),
    class = "DIAStateAdapter"))
  shiny::isolate(showOmicEnrichLoadedSession(NULL, new.env(), bus, list(), function(value) NULL))
  expect_identical(shiny::isolate(bus$tab_status$enrichment_analysis), "complete")
})
