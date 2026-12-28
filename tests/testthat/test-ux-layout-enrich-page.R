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
    for (id in c("download_enrichment_results_why", "download_all_comparisons_why")) {
      expect_match(output[[id]], "There is no result yet", fixed = TRUE, info = id)
    }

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
    expect_match(output$data_sent$html, "This run will use: g:Profiler", fixed = TRUE)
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
