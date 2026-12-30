library(testthat)

# A figure listed by two of the set-aside's sources moves once, in each family; a refused correlation filter says why.
for (file in c("test-ux-fix-export.R", "test-ux-fix-export-audit.R", "test-ux-fix2-session-prot.R")) {
  for (e in parse(testthat::test_path(file))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
  }
}

test_that("a file listed twice is set aside once", {
  root <- normalizePath(withr::local_tempdir(), winslash = "/")
  figure <- file.path(root, "step_combined_plots.png")
  writeLines("figure", figure)
  aside <- setAsideOmicsSessionFiles(stats::setNames(c("lipid_qc/step_combined_plots.png", "run/step_combined_plots.png"),
    c(figure, figure)), root)
  expect_false(file.exists(figure))
  expect_identical(list.files(aside$folder, recursive = TRUE), "lipid_qc/step_combined_plots.png")
  aside$rollback()
  expect_identical(readLines(figure), "figure")
})

for (omic in c("lipidomics", "metabolomics", "transcriptomics")) local({
  omic <- omic
  area <- c(lipidomics = "lipid_qc", metabolomics = "metabolite_qc", transcriptomics = "gene_qc")[[omic]]

  test_that(paste(omic, "- Load and replace moves a combined-plots figure of the run folder once"), {
    root <- normalizePath(withr::local_tempdir(), winslash = "/")
    paths <- list(source_dir = file.path(root, "scripts"), da_output_dir = file.path(root, "da"))
    paths[[paste0(area, "_dir")]] <- file.path(root, area)
    paths$time_dir <- file.path(root, area, "20261226_000000")
    for (directory in paths) dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    writeLines("figure", file.path(paths$time_dir, "step_combined_plots.png"))
    store <- normalizePath(withr::local_tempdir(), winslash = "/")
    archived <- file.path(store, "archived-config.ini")
    writeLines("[a]", archived)
    imported <- list(manager = list(.context = list(store = list(directory = store))),
      dependencies = list(list(destination = "source/config.ini", path = archived)))
    restored <- restoreTrxSessionFiles(imported, paths, replace = TRUE, omic_type = omic, saved = Sys.time() - 3600)
    expect_false(file.exists(file.path(paths$time_dir, "step_combined_plots.png")))
    expect_length(list.files(restored$folder, "combined_plots", recursive = TRUE), 1L)
  })
})

test_that("proteomics - an earlier session loads with Load and replace, and again in a new window, past such a figure", {
  uxfShiny()
  fixture <- uxpExported()
  paths <- fixture$paths
  paths$time_dir <- file.path(paths$protein_qc_dir, "20261226_000000")
  dir.create(paths$time_dir)
  archive <- uxpHeld(fixture)
  for (window in c("first", "new window")) {
    figure <- file.path(paths$time_dir, "step_combined_plots.png")
    writeLines(paste("a figure made after the export,", window), figure)
    Sys.setFileTime(figure, Sys.time() + 3600)
    # A table the session does not hold: without it the load only adds to the files and asks nothing.
    table <- file.path(paths$protein_qc_dir, "later_table.tsv")
    writeLines("a table made after the export", table)
    Sys.setFileTime(table, Sys.time() + 3600)
    asked <- uxpOpen(paths, archive)
    expect_identical(asked$status, "asked", info = asked$message)
    loaded <- uxpOpen(paths, archive, replace = TRUE)
    expect_identical(loaded$status, "loaded", info = loaded$message)
    expect_false(file.exists(figure))
  }
})

test_that("a correlation filter with no normalised data says why", {
  testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL),
    removeNotification = function(...) invisible(NULL), .package = "shiny")
  said <- character()
  result <- applyOmicNormCorrelation(list(min_pearson_correlation_threshold = 0.5),
    list(state_manager = WorkflowState$new(audit_enabled = FALSE)),
    list2env(list(ruv_complete = FALSE, normalization_complete = TRUE, ruv_run_inputs = list())),
    function(line) said <<- c(said, line), list(binding = list(binding = list(omic_type = "lipidomics", prefix = "lipid"))))
  expect_false(result)
  errors <- grep("^ERROR in correlation filtering:", said, value = TRUE)
  expect_length(errors, 1L)
  expect_match(errors, "holds no normalised data", fixed = TRUE)
})

test_that("a loaded .rds gives its own protein counts, never those of the analysis held before", {
  for (e in parse(testthat::test_path("test-prot-07b-da-handlers-compat.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
  }
  testthat::local_mocked_bindings(withProgress = function(message, value, expr) force(expr),
    incProgress = function(...) invisible(NULL), showNotification = function(...) invisible(NULL),
    updateTextAreaInput = function(...) invisible(NULL), .package = "shiny")
  obj <- make_mock_protein_da_object(args = list(deAnalysisParameters = list(formula_string = "~ 0 + group")))
  session_data <- list(export_timestamp = as.POSIXct("2026-04-23 10:00:00", tz = "UTC"),
    r6_current_state_name = "correlation_filtered", final_protein_count = 2L, final_sample_count = 2L,
    r6_complete_states = list(correlation_filtered = obj), r6_state_history = "correlation_filtered",
    contrasts_tbl = data.frame(contrasts = "groupA-groupB", full_format = "A_vs_B=groupA-groupB"),
    design_matrix = obj@design_matrix, config_list = list(globalParameters = list(workflow_type = "DIA")),
    current_s4_object = obj)
  # With the file's counts, and with a file that holds none.
  for (counts in list(list(after_ruv_filtering = 2L), NULL)) {
    source_dir <- withr::local_tempdir()
    session_data$protein_counts <- counts
    saveRDS(session_data, file.path(source_dir, "filtered_session_data_latest.rds"))
    state_manager <- new.env(parent = emptyenv())
    state_manager$states <- list()
    state_manager$state_history <- character()
    workflow_data <- shiny::reactiveValues(state_manager = state_manager, protein_counts = list(after_ruv_filtering = 99L),
      tab_status = list(normalization = "pending", differential_expression = "locked"))
    shiny::testServer(make_prot_da_load_session_module(shiny::reactiveValues(), workflow_data,
      list(source_dir = source_dir)), {
      session$setInputs(load_filtered_session = 1)
      session$flushReact()
    })
    expect_identical(shiny::isolate(workflow_data$protein_counts), counts)
  }
})

test_that("an .rds load records its design: data imported afterwards are not compared with themselves", {
  for (e in parse(testthat::test_path("test-prot-07b-da-handlers-compat.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
  }
  testthat::local_mocked_bindings(withProgress = function(message, value, expr) force(expr),
    incProgress = function(...) invisible(NULL), showNotification = function(...) invisible(NULL),
    updateTextAreaInput = function(...) invisible(NULL), .package = "shiny")
  testthat::local_mocked_bindings(resolveDIAOwnedExport = function(...) NULL,
    ingestDIANativeLegacySession = function(...) FALSE, restoreDIAStateSession = function(...) invisible(NULL),
    validateProtDaFilteredSession = function(...) invisible(TRUE), .package = "MultiScholaR")
  obj <- make_mock_protein_da_object(args = list(deAnalysisParameters = list(formula_string = "~ 0 + group")))
  source_dir <- withr::local_tempdir()
  saveRDS(list(export_timestamp = as.POSIXct("2026-04-23 10:00:00", tz = "UTC"),
    r6_current_state_name = "correlation_filtered", r6_complete_states = list(correlation_filtered = obj),
    r6_state_history = "correlation_filtered", design_matrix = obj@design_matrix,
    config_list = list(globalParameters = list(workflow_type = "DIA")), current_s4_object = obj),
    file.path(source_dir, "filtered_session_data_latest.rds"))
  # A window that has saved a design of its own before the load.
  manager <- structure(list(.context = new.env(parent = emptyenv())), class = "DIAStateAdapter")
  manager$.context$kit247_design_compared <- list(design_matrix = obj@design_matrix, data = data.frame(a = 1))
  workflow_data <- shiny::reactiveValues(state_manager = manager,
    tab_status = list(normalization = "pending", differential_expression = "locked"))
  shiny::testServer(make_prot_da_load_session_module(shiny::reactiveValues(), workflow_data,
    list(source_dir = source_dir)), {
    session$setInputs(load_filtered_session = 1)
    session$flushReact()
  })
  recorded <- manager$.context$kit247_design_compared
  expect_identical(recorded$design_matrix, obj@design_matrix)
  expect_null(recorded$data)
})

test_that("the dialog of one older file is titled in the singular", {
  shown <- new.env()
  testthat::local_mocked_bindings(showModal = function(ui, ...) shown$html <- as.character(ui), .package = "shiny")
  session <- list(ns = identity)
  omicSummaryOfferSetAside(session, new.env(), "a.tsv", "copy")
  expect_match(shown$html, "An older results file is in the results folder", fixed = TRUE)
  omicSummaryOfferSetAside(session, new.env(), c("a.tsv", "b.tsv"), "copy")
  expect_match(shown$html, "Older results files are in the results folder", fixed = TRUE)
})

test_that("a correlation filter on a loaded table that cannot be normalised again names the import, not a new run", {
  testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL),
    removeNotification = function(...) invisible(NULL), .package = "shiny")
  testthat::local_mocked_bindings(assertOmicNormHeadIsResult = function(...) invisible(TRUE),
    omicNormHeadNormalised = function(...) TRUE, omicNormPreNormalisationStep = function(...) NULL,
    .package = "MultiScholaR")
  said <- character()
  result <- applyOmicNormCorrelation(list(min_pearson_correlation_threshold = 0.5),
    list(state_manager = structure(list(), class = "DIAStateAdapter")),
    list2env(list(ruv_complete = FALSE, normalization_complete = TRUE, ruv_run_inputs = list())),
    function(line) said <<- c(said, line), list(binding = list(binding = list(omic_type = "lipidomics", prefix = "lipid"))))
  expect_false(isTRUE(result))
  errors <- grep("^ERROR in correlation filtering:", said, value = TRUE)
  expect_match(errors, "import the data again", fixed = TRUE)
  expect_no_match(errors, "Run the normalisation again", fixed = TRUE)
})
