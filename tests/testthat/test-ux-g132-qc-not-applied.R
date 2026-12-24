# G1-32 (S-8): every quality-control step that was not applied is named, no step is refused, and the user is asked
# once when no filter was applied and, on DIA, before going on without the Q-value limit.

test_that("each left-out step of every omic and route is named once", {
  expect_identical(qcStepsNotApplied(c("initial", "lipid_intensity_filtered"), "lipidomics"), "Duplicate Resolution")
  expect_identical(qcStepsNotApplied("initial", "metabolomics"), c("Intensity Filter", "Duplicate Resolution"))
  expect_identical(qcStepsNotApplied("initial", "transcriptomics"), c("Duplicate Genes", "Expression Filter"))
  for (route in c("DIA", "DIA_LIMPA", "TMT", "LFQ")) {
    titles <- qcStepTitles("proteomics", route)
    for (i in seq_along(titles)) {
      expect_identical(qcStepsNotApplied(names(titles)[-i], "proteomics", route), unname(titles[i]), info = route)
    }
    expect_null(qcNotAppliedSentence(names(titles), "proteomics", route), info = route)
  }
})

test_that("the closing text of the shared quality control names the filters and the steps left out", {
  config <- omicGuiConfig("metabolomics")
  text <- omicQcFinalizeText(10L, 1L, c("initial", "metab_qc_complete"), config, "metabolomics")
  expect_match(text, "Filters applied: none.", fixed = TRUE)
  expect_match(text, "Not applied in this analysis: Intensity Filter, Duplicate Resolution.", fixed = TRUE)
})

test_that("Finalize QC without a filter asks before it finishes", {
  ran <- 0L
  testthat::local_mocked_bindings(runOmicQcFinalize = function(...) ran <<- ran + 1L)
  history <- "initial"
  data <- shiny::reactiveValues(state_manager = list(getHistory = function() history))
  shiny::testServer(function(input, output, session) {
    registerOmicQcFinalize(input, output, data, "lipidomics", omicGuiConfig("lipidomics"), session)
  }, {
    session$setInputs(finalize_qc = 0)
    session$setInputs(finalize_qc = 1)
    expect_identical(ran, 0L)
    session$setInputs(finalize_without_filter = 1)
    expect_identical(ran, 1L)
    history <<- c("initial", "lipid_intensity_filtered")
    session$setInputs(finalize_qc = 2)
    expect_identical(ran, 2L)
  })
})

test_that("only DIA without the Q-value filter asks before the next step", {
  ask <- function(type, history) {
    session <- shiny::MockShinySession$new()
    shiny::withReactiveDomain(session, qcQvalueLimitApplied(session,
      list(state_manager = list(workflow_type = type, getHistory = function() history)), "go"))
  }
  expect_false(ask("DIA", "initial"))
  expect_false(ask("DIA_LIMPA", "initial"))
  expect_true(ask("DIA", c("initial", "qvalue_filtered")))
  expect_true(ask("TMT", "initial"))
})

test_that("the report names the steps left out", {
  path <- withr::local_tempfile(fileext = ".json")
  jsonlite::write_json(list(omic_type = "proteomics", workflow = "LFQ",
    steps = list(list(state = "protein_accession_cleaned"), list(state = "protein_replicate_filtered"))), path, auto_unbox = TRUE)
  expect_match(qcStepsReportSentence(path), "Not applied in this analysis: Protein Intensity Filter, Duplicate Removal.",
    fixed = TRUE)
})
