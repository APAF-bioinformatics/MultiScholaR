# AUDIT PROBE (throwaway branch): what the page says after events the lane's tests do not combine.
library(testthat)

start <- function(workflow) function(input, output, session) {
  tab <<- runOmicEnrichServer(input, output, session, "x", workflow,
    list(source_dir = tempdir(), pathway_dir = "/p"), omicGuiConfig("proteomics")$enrichment, NULL)
}
say <- function(output, label) {
  text <- gsub("[[:space:]]+", " ", gsub("<[^>]+>", " ", paste(c(output$bar_status$html, "||", output$enrich_card$html), collapse = " ")))
  message("PROBE ", label, ": ", text)
  text
}
base_inputs <- function(session) session$setInputs(organism_taxid = "9606", selected_contrast = "B_vs_A", up_cutoff = 0,
  down_cutoff = 0, q_cutoff = 0.05, correction_method = "gSCS")
two <- data.frame(directionality = c("positive", "negative"), term_id = c("a", "b"))
loaded <- function(with) function(session, tab, workflowData, config, ran) {
  restartOmicEnrichState(tab, ran)
  if (with) {
    tab$contrasts_available <- "B_vs_A"
    tab$da_results_data <- list()
    tab$all_enrichment_results <- list(B_vs_A = list(gprofiler_results = two))
    tab$analysis_complete <- TRUE
  }
}

for (event in c("undone", "restart", "loaded", "loaded_with_results")) local({
  event <- event
  test_that(paste("P1 a failed run, then:", event), {
    local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) NULL, omicEnrichResultsStale = function(...) FALSE,
      runOmicEnrichAnalysis = function(..., unfinished) unfinished("Not finished: OLD FAILURE."),
      showOmicEnrichLoadedSession = loaded(event == "loaded_with_results"))
    workflow <- shiny::reactiveValues()
    shiny::testServer(start(workflow), {
      base_inputs(session)
      tab$da_results_data <- list(); tab$contrasts_available <- "B_vs_A"
      session$setInputs(run_enrichment_analysis = 1L)
      say(output, paste(event, "before"))
      if (event == "undone") workflow$analysis_undone <- list(count = 1L, steps = c("differential_expression", "enrichment_analysis"))
      if (event == "restart") workflow$analysis_restart <- 1L
      if (startsWith(event, "loaded")) workflow$session_reloaded <- 1L
      session$flushReact()
      text <- say(output, event)
      message("PROBE ", event, " state: ", shiny::isolate(workflow$page_states)$enrichment_analysis$state)
      expect_no_match(text, "OLD FAILURE", info = event)
    })
  })
})

test_that("P2 a session with enrichment is loaded after a run in this window: whose time is shown", {
  local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) NULL, omicEnrichResultsStale = function(...) FALSE,
    showOmicEnrichLoadedSession = loaded(TRUE))
  workflow <- shiny::reactiveValues()
  shiny::testServer(start(workflow), {
    base_inputs(session)
    session$userData$omicEnrichDoneAt <- "1 Jan 2020, 10:00"
    workflow$session_reloaded <- 1L
    session$flushReact()
    expect_no_match(say(output, "loaded after a run"), "1 Jan 2020", fixed = TRUE)
  })
})

test_that("P3 a cancelled run, then another analysis", {
  local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) NULL, omicEnrichResultsStale = function(...) FALSE)
  background <- new.env(); background$active <- FALSE; background$cancelled <- TRUE
  local_mocked_bindings(omicEnrichBackgroundState = function(session) {
    shiny::withReactiveDomain(session, background$changed <- shiny::reactiveVal(0L)); background
  })
  workflow <- shiny::reactiveValues()
  shiny::testServer(start(workflow), {
    base_inputs(session)
    workflow$analysis_restart <- 1L
    session$flushReact()
    tab$da_results_data <- list(); tab$contrasts_available <- "D_vs_C"
    session$flushReact()
    expect_no_match(say(output, "new analysis after a cancelled run"), "was cancelled", fixed = TRUE)
  })
})

test_that("P4 a run whose results could not be saved", {
  local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) NULL, omicEnrichResultsStale = function(...) FALSE,
    omicEnrichManifestCurrent = function(...) TRUE,
    runWorkflowEnrichment = function(...) list(contrasts = list(B_vs_A = list(gprofiler_results = two)),
      selected = list(found = TRUE, gprofilerResults = two), results = NULL, saved = list(saved = FALSE),
      method = list(method = "gprofiler2", supported = TRUE)))
  workflow <- shiny::reactiveValues()
  shiny::testServer(start(workflow), {
    base_inputs(session)
    tab$da_results_data <- list(source = 1); tab$contrasts_available <- "B_vs_A"
    session$setInputs(run_enrichment_analysis = 1L)
    text <- say(output, "not saved")
    message("PROBE not saved: table on screen ", !is.null(tab$gprofiler_results), "; download off: ",
      output$download_enrichment_results_why)
    expect_no_match(text, "Not run yet|No result yet")
  })
})

test_that("P5 comparisons saved on Design after the run; P6 out of date with an empty organism box", {
  stale <- shiny::reactiveVal(FALSE)
  local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) NULL, omicEnrichResultsStale = function(...) stale())
  made <- data.frame(contrasts = "groupB-groupA", friendly_names = "B_vs_A")
  workflow <- shiny::reactiveValues(contrasts_tbl = made)
  shiny::testServer(start(workflow), {
    base_inputs(session)
    tab$da_results_data <- list(contrasts = made); tab$contrasts_available <- "B_vs_A"
    tab$all_enrichment_results <- list("groupB-groupA" = list(gprofiler_results = two)); tab$analysis_complete <- TRUE
    session$flushReact()
    expect_match(say(output, "P5 before"), "2 significant terms")
    workflow$contrasts_tbl <- data.frame(contrasts = "groupC-groupA", friendly_names = "C_vs_A")
    tab$enrichment_not_tested <- data.frame(comparison = character(), direction = character())
    session$flushReact()
    expect_match(say(output, "P5 other comparisons saved on Design"), "2 significant terms")
    stale(TRUE)
    session$setInputs(organism_taxid = "")
    say(output, "P6")
    message("PROBE P6 run off: ", output$run_enrichment_analysis_why, " state ",
      shiny::isolate(workflow$page_states)$enrichment_analysis$state)
  })
})
