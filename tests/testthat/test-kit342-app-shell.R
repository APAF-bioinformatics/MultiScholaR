# KIT-342 (P-A): the app sets the upload limit unless the user has set it.
test_that("run_app sets shiny.maxRequestSize to 20 GB when it is unset", {
  withr::local_options(shiny.maxRequestSize = NULL)
  app <- run_app()
  expect_s3_class(app, "shiny.appobj")
  expect_equal(getOption("shiny.maxRequestSize"), 20 * 1024^3)
})

test_that("run_app keeps a limit the user has set", {
  withr::local_options(shiny.maxRequestSize = 100 * 1024^2)
  run_app()
  expect_equal(getOption("shiny.maxRequestSize"), 100 * 1024^2)
})

html_of <- function(tag) as.character(htmltools::renderTags(tag)$html)

test_that("M10: an unrecognised format is a notice, not a red percentage", {
  html <- html_of(omicImportFormatStatus("unknown", c(msdial = "MS-DIAL"), character()))
  expect_match(html, "alert-warning", fixed = TRUE)
  expect_no_match(html, "Confidence")
  expect_no_match(html, "alert-danger", fixed = TRUE)
  expect_match(html_of(omicImportFormatStatus("msdial", c(msdial = "MS-DIAL"), "S1")), "MS-DIAL", fixed = TRUE)
})

test_that("M10/T24: the check names both assays and the zero-or-missing figure", {
  import <- list(validation_noun = "Metabolites", count_key = "n_metabolites")
  one <- function(n) list(valid = TRUE, warnings = character(), errors = character(),
    summary = list(n_metabolites = n, n_samples = 12L, pct_missing = 0.8))
  html <- html_of(omicImportValidationSummary(one(118L), import,
    second = list(name = "LCMS", validation = one(170L), first = list(name = "GCMS", validation = one(118L)))))
  expect_match(html, "GCMS, metabolites: 118", fixed = TRUE)
  expect_match(html, "LCMS, metabolites: 170 (preview check)", fixed = TRUE)
  expect_match(html, "Missing or zero values: 0.8%", fixed = TRUE)
  expect_no_match(html_of(omicImportValidationSummary(one(118L), import)), "Missing values:", fixed = TRUE)
})

test_that("T34: the import line names the format, not its code", {
  workflow <- list(tab_status = list(setup_import = "complete"),
    processing_log = list(setup_import = list(detected_format = "trx_counts", n_assays = 1L, n_samples = 12L)))
  html <- html_of(omicImportStatusDisplay(workflow, c(trx_counts = "Count table")))
  expect_match(html, "Format: Count table", fixed = TRUE)
})

test_that("KIT-385: the finished-import box names the next step; before completion there is no box", {
  workflow <- list(tab_status = list(setup_import = "complete"),
    processing_log = list(setup_import = list(detected_format = "trx_counts", n_assays = 1L, n_samples = 12L)))
  html <- html_of(omicImportStatusDisplay(workflow, c(trx_counts = "Count table")))
  expect_match(html, "After the import, the next step is the Design Matrix tab.", fixed = TRUE)
  expect_match(html, "each later step has its own button", fixed = TRUE)
  for (status in list("not_started", "in_progress", NULL)) {
    pending <- list(tab_status = list(setup_import = status), processing_log = workflow$processing_log)
    expect_null(omicImportStatusDisplay(pending, c(trx_counts = "Count table")))
  }
})

test_that("T12: a nested folder path reaches shinyFiles as one character vector", {
  input <- list(`f-modal` = list(path = list(list("", "home"), "data"), root = "Computer"), f = 1L)
  flat <- omicImportFlatModalInput(input)
  expect_identical(flat[["f-modal"]]$path, c("", "home", "data"))
  expect_identical(flat[["f-modal"]]$root, "Computer")
  expect_identical(flat[["f"]], 1L)
  expect_null(flat[["absent"]])
})

test_that("M23: the design import dialog names one set of required files", {
  config <- omicGuiConfig("transcriptomics")
  html <- html_of(buildOmicsDesignImportModal(shiny::NS("d"), config, testMode = TRUE))
  expect_match(html, "with assay_manifest.txt and the data_cln_*.tab files, is restored as it was saved", fixed = TRUE)
  expect_no_match(html, "Required files:", fixed = TRUE)
})

test_that("T13: the shell switches Home and the workflow pages together", {
  html <- html_of(app_ui(NULL))
  expect_match(html, "show.bs.tab", fixed = TRUE)
  expect_match(html, "#dynamic_menu > li > a", fixed = TRUE)
  expect_match(html, "shiny-tab-", fixed = TRUE)
  expect_no_match(html, ".tab-content .tab-pane", fixed = TRUE)
})
