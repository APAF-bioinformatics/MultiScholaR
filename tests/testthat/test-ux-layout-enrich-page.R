# The Enrichment page on the shared page parts: one reason per button; the card, bar, Run button and next line of each
# state.
library(testthat)

enrichPageConfig <- function() omicGuiConfig("proteomics")$enrichment

enrichPageTable <- function(direction) data.frame(term_id = paste0("t", seq_along(direction)), directionality = direction)

enrichPageFacts <- function(da_done = TRUE, enrich_done = FALSE, outdated = character()) {
  keys <- vapply(omicPageTabs("proteomics"), `[[`, character(1), "status_key")
  status <- stats::setNames(as.list(ifelse(seq_along(keys) <= if (da_done) 5L else 4L, "complete", "pending")), keys)
  if (enrich_done) status$enrichment_analysis <- "complete"
  list(tab_status = status, ruv = FALSE, ruv_failed = FALSE, ruv_open = FALSE, filter_open = FALSE, normalised = TRUE,
    no_samples = FALSE, comparisons = 2L, outdated = outdated)
}

test_that("each button of the action bar has exactly one sentence, and the way on to Summary stands on the page", {
  html <- as.character(mod_omic_enrich_ui("e", enrichPageConfig()))
  count <- function(pattern) lengths(regmatches(html, gregexpr(pattern, html, fixed = TRUE)))
  for (id in c("run_enrichment_analysis", "download_enrichment_results", "download_all_comparisons")) {
    expect_identical(count(sprintf("id=\"e-%s\"", id)), 1L, info = id)
    expect_identical(count(sprintf("data-omic-why=\"e-%s\"", id)), 1L, info = id)
  }
  expect_identical(count("class=\"omic-bar\""), 1L)
  expect_match(html, "Go to Summary and report", fixed = TRUE)
  expect_match(html, "a[data-value=&quot;", fixed = TRUE)
  for (part in c("1 Organism", "2 Which proteins are listed", "3 Method")) expect_match(html, part, fixed = TRUE)
  expect_no_match(html, "clusterProfileR|gprofiler2 (Analysis|Enrichment)")
})

test_that("a comparison is counted from its terms; lists that could not be tested are not 'no term found'", {
  shown <- function(table = NULL) list(gprofilerResults = table, clusterprofilerResults = NULL)
  found <- omicEnrichComparisonCounts(shown(enrichPageTable(c("positive", "positive", "negative"))), "B_vs_A", NULL, NULL)
  expect_identical(found[c("total", "up", "down", "nothing_tested")],
    list(total = 3L, up = 2L, down = 1L, nothing_tested = FALSE))
  expect_false(omicEnrichComparisonCounts(shown(), "B_vs_A", NULL, NULL)$nothing_tested)
  empty <- data.frame(comparison = "B_vs_A", direction = c("up", "down"))
  nothing <- omicEnrichComparisonCounts(shown(), "B_vs_A", NULL, empty)
  expect_true(nothing$nothing_tested)
  expect_length(nothing$notes, 2L)
})

test_that("the term table starts with the term and its list, and keeps every column", {
  table <- data.frame(term_id = "a", p.adjust = 0.01, directionality = "positive", term_name = "n", other = 1)
  shown <- omicEnrichTermTable(table)
  expect_identical(names(shown), c("term_name", "directionality", "p.adjust", "term_id", "other"))
  expect_identical(shown$directionality, "Up")
  expect_identical(omicEnrichTermHeadings(names(shown)), c("Term", "List", "Adjusted p-value", "Term ID", "other"))
})

test_that("limpa with an open filter: the card names the filter and then the covariates", {
  way <- "First, on the Normalisation tab, press 'Apply Correlation Filter'; then press 'Compute RUV-III Covariates'."
  text <- omicEnrichNoDaText(NULL, way)
  expect_match(text, way, fixed = TRUE)
})

test_that("each state has its own bar, card, Run button and next line", {
  enabled <- NULL
  testthat::local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) enabled <<- on)
  stale <- shiny::reactiveVal(FALSE)
  testthat::local_mocked_bindings(omicEnrichResultsStale = function(...) stale())
  workflow <- shiny::reactiveValues()
  shiny::testServer(function(input, output, session) {
    tab <<- runOmicEnrichServer(input, output, session, "x", workflow,
      list(source_dir = withr::local_tempdir(), pathway_dir = "/p"), enrichPageConfig(), NULL)
  }, {
    # What the shell reads, and the line it makes of it: it names this page's button, or the step that is owed.
    line <- function(facts) {
      page <- shiny::isolate(workflow$page_states)$enrichment_analysis
      omicNextStep("proteomics", "DIA", c(facts, list(page = "enrichment_analysis"), page))$text
    }
    shows <- function(card, bar, run, why = NULL) {
      session$flushReact()
      text <- paste(output$enrich_card$html, collapse = "")
      expect_match(text, card, fixed = TRUE, info = card)
      expect_match(paste(output$bar_status$html, collapse = ""), bar, fixed = TRUE, info = card)
      expect_identical(enabled, run, info = card)
      if (!is.null(why)) expect_match(output$run_enrichment_analysis_why, why, fixed = TRUE, info = card)
    }
    session$setInputs(organism_taxid = "9606", selected_contrast = "B_vs_A", up_cutoff = 0, down_cutoff = 0,
      q_cutoff = 0.05, correction_method = "gSCS")
    shows("No result yet", "Not ready", FALSE, "There is no differential analysis to test yet.")
    expect_match(line(enrichPageFacts(da_done = FALSE)), "go to Differential abundance", fixed = TRUE)
    expect_match(output$download_enrichment_results_why, "The two downloads are off. There is no result yet",
      fixed = TRUE)
    expect_match(output$download_all_comparisons_why, "There is no result yet", fixed = TRUE)

    tab$da_results_data <- list()
    tab$contrasts_available <- c("B_vs_A", "C_vs_A")
    shows("Both comparisons will be analysed: B vs A, C vs A.", "Not run yet.", TRUE)
    expect_match(line(enrichPageFacts()), "press Run Enrichment Analysis. Or open Summary", fixed = TRUE)

    session$setInputs(up_cutoff = -1)
    shows("No result yet", "Not ready", FALSE, "A fold change cutoff is negative.")
    session$setInputs(up_cutoff = 0, organism_taxid = "")
    shows("No result yet", "Not ready", FALSE, "No organism is entered.")
    expect_match(line(enrichPageFacts()), "enter the taxonomy number", fixed = TRUE)
    expect_match(output$data_sent$html, "once the organism is entered", fixed = TRUE)
    session$setInputs(organism_taxid = "abc")
    expect_match(output$data_sent$html, "once the organism is entered", fixed = TRUE)
    expect_null(output$annotation_note$html)
    session$setInputs(organism_taxid = "9606")
    expect_match(output$analysis_method_display, "This run will use: g:Profiler, for Homo sapiens.", fixed = TRUE)
    expect_match(output$data_sent$html, "This connection is not encrypted.", fixed = TRUE)

    tab$all_enrichment_results <- list(B_vs_A = list(gprofiler_results = enrichPageTable(c("positive", "negative"))),
      C_vs_A = list())
    tab$analysis_complete <- TRUE
    shows("B vs A: 2 significant terms, 1 for the up list and 1 for the down list", "analysed: B vs A, C vs A.", TRUE)
    card <- output$enrich_card$html
    expect_match(card, "Significant terms up", fixed = TRUE)
    expect_match(card, "Tables and plots are in /p.", fixed = TRUE)
    expect_identical(line(enrichPageFacts(enrich_done = TRUE)), "Next: open Summary and report.")

    session$setInputs(selected_contrast = "C_vs_A")
    shows("C vs A: no significant term was found", "Done", TRUE)

    tab$all_enrichment_results <- list(B_vs_A = list(), C_vs_A = list())
    tab$enrichment_no_list <- expand.grid(comparison = c("B_vs_A", "C_vs_A"), direction = c("up", "down"),
      stringsAsFactors = FALSE)
    shows("C vs A: nothing could be tested", "Finished, but nothing was tested.", TRUE)
    expect_match(line(enrichPageFacts(enrich_done = TRUE)), "lower the fold change cutoffs", fixed = TRUE)

    stale(TRUE)
    shows("Out of date", "cannot be downloaded", TRUE)
    expect_match(output$download_enrichment_results_why, "out of date", fixed = TRUE)
    expect_match(line(enrichPageFacts(enrich_done = TRUE, outdated = "enrichment_analysis")),
      "use the new differential analysis", fixed = TRUE)
  })
})

test_that("running, failed and cancelled have their own bar, card and next line; an Undo takes the result away", {
  testthat::local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) NULL)
  testthat::local_mocked_bindings(omicEnrichResultsStale = function(...) FALSE)
  background <- new.env()
  background$active <- FALSE
  background$cancelled <- FALSE
  testthat::local_mocked_bindings(omicEnrichBackgroundState = function(session) {
    shiny::withReactiveDomain(session, background$changed <- shiny::reactiveVal(0L))
    background
  })
  testthat::local_mocked_bindings(runOmicEnrichAnalysis = function(input, tab, workflowData, experimentPaths, config,
      ran, session = NULL, background = NULL, unfinished = NULL) {
    unfinished("Nothing was tested: g:Profiler did not answer.")
  })
  workflow <- shiny::reactiveValues()
  shiny::testServer(function(input, output, session) {
    tab <<- runOmicEnrichServer(input, output, session, "x", workflow,
      list(source_dir = withr::local_tempdir(), pathway_dir = "/p"), enrichPageConfig(), NULL)
  }, {
    html <- function(value) paste(value$html, collapse = "")
    line <- function() {
      page <- shiny::isolate(workflow$page_states)$enrichment_analysis
      omicNextStep("proteomics", "DIA", c(enrichPageFacts(), list(page = "enrichment_analysis"), page))$text
    }
    move <- function(active, cancelled = FALSE) {
      background$active <- active
      background$cancelled <- cancelled
      background$changed(shiny::isolate(background$changed()) + 1L)
      session$flushReact()
    }
    session$setInputs(organism_taxid = "9606", selected_contrast = "B_vs_A", up_cutoff = 0, down_cutoff = 0,
      q_cutoff = 0.05, correction_method = "gSCS")
    tab$da_results_data <- list()
    tab$contrasts_available <- "B_vs_A"
    session$flushReact()

    move(TRUE)
    expect_match(html(output$bar_status), "Running the enrichment analysis", fixed = TRUE)
    expect_match(html(output$enrich_card), "Running the enrichment analysis", fixed = TRUE)
    expect_match(output$run_enrichment_analysis_why, "The enrichment analysis is running.", fixed = TRUE)
    expect_identical(shiny::isolate(workflow$page_states)$enrichment_analysis$state, "running")

    move(FALSE, cancelled = TRUE)
    expect_match(html(output$bar_status), "The run was cancelled. No result was kept.", fixed = TRUE)
    expect_match(html(output$enrich_card), "No result yet", fixed = TRUE)
    expect_match(line(), "press Run Enrichment Analysis", fixed = TRUE)

    session$setInputs(run_enrichment_analysis = 1L)
    expect_match(html(output$bar_status), "Nothing was saved. The reason is below.", fixed = TRUE)
    expect_match(html(output$enrich_card), "g:Profiler did not answer.", fixed = TRUE)
    expect_identical(shiny::isolate(workflow$page_states)$enrichment_analysis$state, "refused")
    expect_match(line(), "read the reason below", fixed = TRUE)
  })

  # an Undo upstream takes the result away (the tab is restarted), so the page shows no result, not an old one
  shiny::testServer(function(input, output, session) {
    tab <<- runOmicEnrichServer(input, output, session, "x", workflow,
      list(source_dir = withr::local_tempdir(), pathway_dir = "/p"), enrichPageConfig(), NULL)
  }, {
    session$setInputs(organism_taxid = "9606", selected_contrast = "B_vs_A", up_cutoff = 0, down_cutoff = 0,
      q_cutoff = 0.05, correction_method = "gSCS")
    tab$analysis_complete <- TRUE
    session$flushReact()
    workflow$analysis_undone <- list(count = 1L, steps = c("differential_expression", "enrichment_analysis"))
    session$flushReact()
    expect_false(tab$analysis_complete)
    expect_match(paste(output$enrich_card$html, collapse = ""), "No result yet", fixed = TRUE)
    expect_match(output$download_enrichment_results_why, "There is no result yet", fixed = TRUE)
  })
})

test_that("the dashed line of both plots stands at the run's cutoff", {
  dashed <- function(plot) {
    shapes <- plotly::plotly_build(plot)$x$data
    lines <- Filter(function(d) identical(d$line$dash, "dash"), shapes)
    unique(unlist(lapply(lines, function(d) d$y[!is.na(d$y)])))
  }
  gost <- list(result = data.frame(term_id = c("a", "b"), term_name = c("one", "two"), source = c("GO:BP", "KEGG"),
    p_value = c(0.001, 0.02), term_size = c(20L, 40L), intersection_size = c(4L, 5L)),
    meta = list(query_metadata = list(user_threshold = 0.05)))
  expect_equal(dashed(buildEnrichmentPlot(gost, "B_vs_A", "up")$interactive), -log10(0.05))
  methods::setClass("enrichPagePlotResult", methods::representation(result = "data.frame", pvalueCutoff = "numeric"),
    where = environment())
  cp <- methods::new(methods::getClass("enrichPagePlotResult", where = environment()), pvalueCutoff = 0.01,
    result = data.frame(ID = c("GO:1", "GO:2"), Description = c("one", "two"), qvalue = c(0.001, 0.5),
      Count = c(4L, 5L), GeneRatio = c("4/10", "5/10"), BgRatio = c("20/100", "40/100")))
  expect_equal(dashed(buildEnrichmentPlot(cp, "B_vs_A", "up")$interactive), -log10(0.01))
})

# ------------------------------------------------------------------------------------------------
# Audit of b82d2eb6: what the page says must belong to the analysis that is open now.
# ------------------------------------------------------------------------------------------------

enrichPageServer <- function(workflow) function(input, output, session) {
  tab <<- runOmicEnrichServer(input, output, session, "x", workflow,
    list(source_dir = tempdir(), pathway_dir = "/p"), enrichPageConfig(), NULL)
}

enrichPageInputs <- function(session) session$setInputs(organism_taxid = "9606", selected_contrast = "B_vs_A",
  up_cutoff = 0, down_cutoff = 0, q_cutoff = 0.05, correction_method = "gSCS")

enrichPageWords <- function(output) paste(c(output$bar_status$html, output$enrich_card$html), collapse = " ")

# What a loaded session does to the tab: it lets go of everything, then takes what the session brought.
enrichPageLoaded <- function(with) function(session, tab, workflowData, config, ran) {
  restartOmicEnrichState(tab, ran)
  if (with) {
    tab$contrasts_available <- "B_vs_A"
    tab$da_results_data <- list()
    tab$all_enrichment_results <- list(B_vs_A = list(gprofiler_results = enrichPageTable(c("positive", "negative"))))
    tab$analysis_complete <- TRUE
  }
}

for (event in c("undo", "new import", "loaded session", "loaded session with results", "new differential analysis")) {
  local({
    event <- event
    test_that(paste("a failed run's words and a cancelled run's words go with their analysis:", event), {
      testthat::local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) NULL,
        omicEnrichResultsStale = function(...) FALSE,
        runOmicEnrichAnalysis = function(..., unfinished) unfinished("Not finished: OLD FAILURE. No results were saved."),
        showOmicEnrichLoadedSession = enrichPageLoaded(event == "loaded session with results"),
        holdOmicEnrichManifest = function(...) FALSE)
      background <- new.env()
      background$active <- FALSE
      background$cancelled <- FALSE
      testthat::local_mocked_bindings(omicEnrichBackgroundState = function(session) {
        shiny::withReactiveDomain(session, background$changed <- shiny::reactiveVal(0L))
        background
      })
      workflow <- shiny::reactiveValues()
      shiny::testServer(enrichPageServer(workflow), {
        happen <- function() {
          if (event == "undo") {
            workflow$analysis_undone <- list(count = 1L, steps = c("differential_expression", "enrichment_analysis"))
          }
          if (event == "new import") workflow$analysis_restart <- 1L
          if (startsWith(event, "loaded")) workflow$session_reloaded <- 1L
          if (event == "new differential analysis") workflow$da_analysis_results_list <- list(made = "again")
          session$flushReact()
        }
        enrichPageInputs(session)
        tab$da_results_data <- list()
        tab$contrasts_available <- "B_vs_A"
        session$userData$omicEnrichDoneAt <- "1 Jan 2020, 10:00"
        session$setInputs(run_enrichment_analysis = 1L)
        expect_match(enrichPageWords(output), "OLD FAILURE", fixed = TRUE)
        happen()
        words <- enrichPageWords(output)
        expect_no_match(words, "OLD FAILURE|Nothing was saved|results below are from the earlier run")
        if (startsWith(event, "loaded")) expect_no_match(words, "1 Jan 2020", fixed = TRUE)
        expect_false(identical(shiny::isolate(workflow$page_states)$enrichment_analysis$state, "refused"))
      })

      background$cancelled <- TRUE
      workflow <- shiny::reactiveValues()
      shiny::testServer(enrichPageServer(workflow), {
        enrichPageInputs(session)
        tab$da_results_data <- list()
        tab$contrasts_available <- "B_vs_A"
        session$flushReact()
        if (event == "undo") {
          workflow$analysis_undone <- list(count = 1L, steps = "enrichment_analysis")
        } else if (event == "new import") {
          workflow$analysis_restart <- 1L
        } else if (startsWith(event, "loaded")) {
          workflow$session_reloaded <- 1L
        } else workflow$da_analysis_results_list <- list(made = "again")
        session$flushReact()
        tab$da_results_data <- list()
        tab$contrasts_available <- "D_vs_C"
        session$flushReact()
        expect_no_match(enrichPageWords(output), "was cancelled", fixed = TRUE)
      })
    })
  })
}

test_that("after a new differential analysis a failed rerun gives way to Out of date, with the time of the results", {
  stale <- shiny::reactiveVal(FALSE)
  testthat::local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) NULL,
    omicEnrichResultsStale = function(...) stale(), holdOmicEnrichManifest = function(...) FALSE,
    runOmicEnrichAnalysis = function(..., unfinished) unfinished("Not finished: OLD FAILURE. No results were saved."))
  workflow <- shiny::reactiveValues()
  shiny::testServer(enrichPageServer(workflow), {
    enrichPageInputs(session)
    tab$da_results_data <- list()
    tab$contrasts_available <- "B_vs_A"
    tab$analysis_complete <- TRUE
    session$userData$omicEnrichDoneAt <- "28 Dec 2026, 13:27"
    session$setInputs(run_enrichment_analysis = 1L)
    stale(TRUE)
    workflow$da_analysis_results_list <- list(made = "again")
    session$flushReact()
    words <- enrichPageWords(output)
    expect_match(words, "Out of date", fixed = TRUE)
    expect_match(words, "28 Dec 2026, 13:27", fixed = TRUE)
    expect_no_match(words, "OLD FAILURE", fixed = TRUE)
  })
})

test_that("a run that could not be saved says so, and both downloads are off with that reason", {
  testthat::local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) NULL,
    omicEnrichResultsStale = function(...) FALSE, omicEnrichManifestCurrent = function(...) TRUE,
    runWorkflowEnrichment = function(...) {
      two <- enrichPageTable(c("positive", "negative"))
      list(contrasts = list(B_vs_A = list(gprofiler_results = two)), selected = list(found = TRUE, gprofilerResults = two),
        results = NULL, saved = list(saved = FALSE), method = list(method = "gprofiler2", supported = TRUE))
    })
  workflow <- shiny::reactiveValues()
  shiny::testServer(enrichPageServer(workflow), {
    enrichPageInputs(session)
    tab$da_results_data <- list(source = 1)
    tab$contrasts_available <- "B_vs_A"
    session$setInputs(run_enrichment_analysis = 1L)
    words <- enrichPageWords(output)
    expect_no_match(words, "Not run yet|No result yet")
    expect_match(words, "were not saved", fixed = TRUE)
    expect_match(output$download_enrichment_results_why, "was not saved", fixed = TRUE)
    expect_match(output$download_all_comparisons_why, "was not saved", fixed = TRUE)
    state <- shiny::isolate(workflow$page_states)$enrichment_analysis
    expect_identical(state$state, "refused")
  })
})

test_that("the terms counted are those of the run's comparisons, not of what Design holds now", {
  testthat::local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) NULL,
    omicEnrichResultsStale = function(...) FALSE)
  made <- data.frame(contrasts = "groupB-groupA", friendly_names = "B_vs_A")
  workflow <- shiny::reactiveValues(contrasts_tbl = made)
  shiny::testServer(enrichPageServer(workflow), {
    enrichPageInputs(session)
    tab$da_results_data <- list(contrasts = made)
    tab$contrasts_available <- "B_vs_A"
    tab$all_enrichment_results <- list("groupB-groupA" = list(gprofiler_results = enrichPageTable(c("positive", "negative"))))
    tab$analysis_complete <- TRUE
    session$flushReact()
    expect_match(enrichPageWords(output), "2 significant terms", fixed = TRUE)
    workflow$contrasts_tbl <- data.frame(contrasts = "groupC-groupA", friendly_names = "C_vs_A")
    tab$enrichment_not_tested <- data.frame(comparison = character(), direction = character())
    session$flushReact()
    expect_match(enrichPageWords(output), "2 significant terms", fixed = TRUE)
    expect_no_match(enrichPageWords(output), "no significant term was found", fixed = TRUE)
  })
})

test_that("during a first run the downloads do not ask for a run, and a failed run speaks plainly first", {
  testthat::local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) NULL,
    omicEnrichResultsStale = function(...) FALSE,
    runOmicEnrichAnalysis = function(..., unfinished) unfinished(omicEnrichUnfinishedText(
      simpleError("organism_taxid must be a single positive integer NCBI taxonomy ID."))))
  background <- new.env()
  background$active <- TRUE
  background$cancelled <- FALSE
  testthat::local_mocked_bindings(omicEnrichBackgroundState = function(session) {
    shiny::withReactiveDomain(session, background$changed <- shiny::reactiveVal(0L))
    background
  })
  workflow <- shiny::reactiveValues()
  shiny::testServer(enrichPageServer(workflow), {
    enrichPageInputs(session)
    tab$da_results_data <- list()
    tab$contrasts_available <- "B_vs_A"
    session$flushReact()
    expect_match(output$download_enrichment_results_why, "still running", fixed = TRUE)
    expect_no_match(output$download_enrichment_results_why, "run the enrichment first", fixed = TRUE)

    background$active <- FALSE
    background$changed(1L)
    session$setInputs(run_enrichment_analysis = 1L)
    card <- paste(output$enrich_card$html, collapse = "")
    plain <- sub("<details.*", "", card)
    expect_match(plain, "The organism must be a positive whole NCBI taxonomy number", fixed = TRUE)
    expect_no_match(plain, "organism_taxid", fixed = TRUE)
    expect_match(card, "<summary>Details</summary>", fixed = TRUE)
    expect_match(card, "organism_taxid must be a single positive integer", fixed = TRUE)
  })
})

# ------------------------------------------------------------------------------------------------
# Audit of 71e17452.
# ------------------------------------------------------------------------------------------------

# A background state the test moves: active, cancelled and the value that says it changed.
enrichPageBackground <- function() {
  background <- new.env()
  background$active <- FALSE
  background$cancelled <- FALSE
  background
}

enrichPageMockBackground <- function(background, env = parent.frame()) {
  testthat::local_mocked_bindings(omicEnrichBackgroundState = function(session) {
    shiny::withReactiveDomain(session, background$changed <- shiny::reactiveVal(0L))
    background
  }, .env = asNamespace("MultiScholaR"), .local_envir = env)
}

enrichPageCounted <- function(tab) {
  tab$da_results_data <- list()
  tab$contrasts_available <- "B_vs_A"
  tab$all_enrichment_results <- list(B_vs_A = list(gprofiler_results =
    enrichPageTable(c("positive", "positive", "negative"))))
  tab$analysis_complete <- TRUE
}

enrichPageLine <- function(workflow) {
  page <- shiny::isolate(workflow$page_states)$enrichment_analysis
  omicNextStep("proteomics", "DIA", c(enrichPageFacts(), list(page = "enrichment_analysis"), page))$text
}

test_that("the same differential analysis repeated takes the failed and the cancelled run's words away", {
  testthat::local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) NULL,
    omicEnrichResultsStale = function(...) FALSE, holdOmicEnrichManifest = function(...) FALSE,
    runOmicEnrichAnalysis = function(..., unfinished) unfinished("Not finished: OLD FAILURE. No results were saved."))
  background <- enrichPageBackground()
  enrichPageMockBackground(background)
  same <- list(made = "as before")
  workflow <- shiny::reactiveValues(da_analysis_results_list = same, results_made = 1L)
  shiny::testServer(enrichPageServer(workflow), {
    enrichPageInputs(session)
    tab$da_results_data <- list()
    tab$contrasts_available <- "B_vs_A"
    session$setInputs(run_enrichment_analysis = 1L)
    expect_match(enrichPageWords(output), "OLD FAILURE", fixed = TRUE)
    workflow$da_analysis_results_list <- same
    workflow$results_made <- 2L
    session$flushReact()
    expect_no_match(enrichPageWords(output), "OLD FAILURE|Nothing was saved")

    background$cancelled <- TRUE
    background$changed(1L)
    session$flushReact()
    expect_match(enrichPageWords(output), "was cancelled", fixed = TRUE)
    workflow$results_made <- 3L
    session$flushReact()
    expect_no_match(enrichPageWords(output), "was cancelled", fixed = TRUE)
  })
})

test_that("a cancelled run over an earlier result says so, and when the results are from", {
  testthat::local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) NULL,
    omicEnrichResultsStale = function(...) FALSE)
  background <- enrichPageBackground()
  enrichPageMockBackground(background)
  shiny::testServer(enrichPageServer(shiny::reactiveValues()), {
    enrichPageInputs(session)
    enrichPageCounted(tab)
    session$userData$omicEnrichDoneAt <- "28 Dec 2026, 13:27"
    session$flushReact()
    background$cancelled <- TRUE
    background$changed(1L)
    session$flushReact()
    expect_match(paste(output$bar_status$html, collapse = ""),
      "The last run was cancelled. The results are from 28 Dec 2026, 13:27.", fixed = TRUE)
  })
})

test_that("results made on an earlier table: the state, the reason and the next line say so", {
  testthat::local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) NULL,
    omicEnrichResultsStale = function(...) FALSE, omicEnrichPageEarlierTable = function(...) TRUE)
  workflow <- shiny::reactiveValues()
  shiny::testServer(enrichPageServer(workflow), {
    enrichPageInputs(session)
    enrichPageCounted(tab)
    session$flushReact()
    expect_match(enrichPageWords(output), "Out of date", fixed = TRUE)
    expect_match(output$run_enrichment_analysis_why, "made on an earlier table", fixed = TRUE)
    state <- shiny::isolate(workflow$page_states)$enrichment_analysis
    expect_identical(state[c("state", "variant")], list(state = "not_ready", variant = "table"))
    expect_match(enrichPageLine(workflow), "run it on the current table", fixed = TRUE)
  })
})

test_that("another running step and a missing annotation file each turn Run off with their reason", {
  enabled <- NULL
  busy <- shiny::reactiveVal(NULL)
  testthat::local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) enabled <<- on,
    omicEnrichResultsStale = function(...) FALSE, workflowSessionRunningStep = function(session) busy())
  shiny::testServer(enrichPageServer(shiny::reactiveValues()), {
    enrichPageInputs(session)
    tab$da_results_data <- list()
    tab$contrasts_available <- "B_vs_A"
    session$flushReact()
    expect_true(enabled)
    step <- list(label = "Normalisation", operation = "normalise")
    busy(step)
    session$flushReact()
    expect_false(enabled)
    expect_match(output$run_enrichment_analysis_why, omicDaReasonWords(workflowDaBusyText(step)), fixed = TRUE)
    busy(NULL)
    session$setInputs(annotation_source = "file")
    session$flushReact()
    expect_false(enabled)
    expect_match(output$run_enrichment_analysis_why, "Choose your annotation file", fixed = TRUE)
  })
})

test_that("the results box and the method's two boxes are shown and hidden, also again when a tab is opened", {
  sent <- list()
  testthat::local_mocked_bindings(toggle = function(id = NULL, condition = NULL, ...) sent[[id]] <<- c(sent[[id]], condition),
    .package = "shinyjs")
  testthat::local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) NULL,
    omicEnrichResultsStale = function(...) FALSE, selectOmicEnrichTab = function(...) NULL)
  opened <- shiny::reactiveVal("differential_analysis")
  tool <- "gprofiler2"
  testthat::local_mocked_bindings(createProtEnrichCurrentAnalysisMethodReactive = function(input, ...) {
    shiny::reactive(list(method = if (identical(input$organism_taxid, "9606")) "gprofiler2" else "clusterprofiler",
      species_name = "a species", supported = TRUE))
  })
  shiny::testServer(function(input, output, session) {
    tab <<- runOmicEnrichServer(input, output, session, "x", shiny::reactiveValues(),
      list(source_dir = tempdir(), pathway_dir = "/p"), enrichPageConfig(), opened)
  }, {
    last <- function(id) utils::tail(sent[[id]], 1L)
    enrichPageInputs(session)
    session$flushReact()
    expect_false(last("results_box"))
    expect_true(last("correction_box"))
    expect_false(last("rule_box"))
    times <- length(sent$results_box)
    opened("enrichment_analysis")
    session$flushReact()
    expect_gt(length(sent$results_box), times)
    expect_false(last("results_box"))
    session$setInputs(organism_taxid = "4932")
    expect_false(last("correction_box"))
    expect_true(last("rule_box"))
    enrichPageCounted(tab)
    session$flushReact()
    expect_true(last("results_box"))
  })
})

test_that("the card: up and down, the run's cutoffs, what was changed since, and the tab of the tool that ran", {
  opened <- NULL
  testthat::local_mocked_bindings(updateTabsetPanel = function(session, inputId, selected = NULL) opened <<- selected,
    .package = "shiny")
  testthat::local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) NULL,
    omicEnrichResultsStale = function(...) FALSE, omicEnrichRunMethod = function(used, config, supported) {
      list(method = "gprofiler2", species_name = "Homo sapiens")
    }, runOmicEnrichAnalysis = function(input, tab, workflowData, experimentPaths, config, ran, ...) {
      enrichPageCounted(tab)
      ran(list(organism_taxid = "9606", up_cutoff = 0, down_cutoff = 0, q_cutoff = 0.01, correction_method = "gSCS"))
    })
  shiny::testServer(enrichPageServer(shiny::reactiveValues()), {
    enrichPageInputs(session)
    session$setInputs(q_cutoff = 0.01)
    session$setInputs(run_enrichment_analysis = 1L)
    card <- function() paste(output$enrich_card$html, collapse = "")
    expect_identical(opened, "gprofiler2")
    expect_match(card(), "3 significant terms, 2 for the up list and 1 for the down list", fixed = TRUE)
    expect_match(card(), "cutoff 0.01", fixed = TRUE)
    expect_no_match(card(), "You changed the organism|not those of this run")
    session$setInputs(q_cutoff = 0.05)
    expect_match(card(), "The cutoffs on the page are not those of this run.", fixed = TRUE)
    expect_match(card(), "cutoff 0.01", fixed = TRUE)
    session$setInputs(q_cutoff = 0.01, up_cutoff = 1)
    expect_match(card(), "not those of this run", fixed = TRUE)
    session$setInputs(up_cutoff = 0, organism_taxid = "4932")
    expect_match(card(), "You changed the organism after this run.", fixed = TRUE)
  })
})

test_that("when nothing could be tested the card does not say Finished", {
  testthat::local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) NULL,
    omicEnrichResultsStale = function(...) FALSE)
  shiny::testServer(enrichPageServer(shiny::reactiveValues()), {
    enrichPageInputs(session)
    enrichPageCounted(tab)
    session$flushReact()
    expect_match(enrichPageWords(output), "Finished. Tables and plots are in /p.", fixed = TRUE)
    tab$all_enrichment_results <- list(B_vs_A = list())
    tab$enrichment_no_list <- expand.grid(comparison = "B_vs_A", direction = c("up", "down"), stringsAsFactors = FALSE)
    session$flushReact()
    expect_match(enrichPageWords(output), "nothing could be tested", fixed = TRUE)
    expect_no_match(enrichPageWords(output), "Tables and plots are in", fixed = TRUE)
  })
})

test_that("out of date with an empty organism box: the next line asks for the organism", {
  testthat::local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) NULL,
    omicEnrichResultsStale = function(...) TRUE)
  workflow <- shiny::reactiveValues()
  shiny::testServer(enrichPageServer(workflow), {
    enrichPageInputs(session)
    enrichPageCounted(tab)
    session$setInputs(organism_taxid = "")
    session$flushReact()
    expect_match(enrichPageWords(output), "Out of date", fixed = TRUE)
    expect_match(enrichPageLine(workflow), "enter the taxonomy number", fixed = TRUE)
    session$setInputs(organism_taxid = "9606")
    session$flushReact()
    expect_match(enrichPageLine(workflow), "use the new differential analysis", fixed = TRUE)
  })
})

test_that("the error notice names the organism in plain words", {
  expect_identical(omicEnrichErrorNotice("organism_taxid must be a single positive integer NCBI taxonomy ID."),
    "Error in enrichment analysis: The organism must be a positive whole NCBI taxonomy number, for example 9606.")
  expect_identical(omicEnrichErrorNotice("boom"), "Error in enrichment analysis: boom")
})
