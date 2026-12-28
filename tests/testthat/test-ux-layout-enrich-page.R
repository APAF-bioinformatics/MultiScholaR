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

test_that("running, failed, cancelled and undone each have their own bar, card and next line", {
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

  # an Undo upstream: the signal the shell sends, after a run of this session
  shiny::testServer(function(input, output, session) {
    tab <<- runOmicEnrichServer(input, output, session, "x", workflow,
      list(source_dir = withr::local_tempdir(), pathway_dir = "/p"), enrichPageConfig(), NULL)
  }, {
    session$setInputs(organism_taxid = "9606", selected_contrast = "B_vs_A", up_cutoff = 0, down_cutoff = 0,
      q_cutoff = 0.05, correction_method = "gSCS")
    session$userData$omicEnrichDoneAt <- "28 Dec 2026, 13:27"
    tab$analysis_complete <- TRUE
    session$flushReact()
    workflow$analysis_undone <- list(count = 1L, steps = c("differential_expression", "enrichment_analysis"))
    session$flushReact()
    expect_false(tab$analysis_complete)
    expect_match(paste(output$enrich_card$html, collapse = ""), "Undone.", fixed = TRUE)
    expect_match(paste(output$bar_status$html, collapse = ""), "The earlier enrichment result was set aside.",
      fixed = TRUE)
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
