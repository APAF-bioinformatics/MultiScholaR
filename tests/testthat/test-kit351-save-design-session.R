# KIT-351: a Windows tester pressed "Save Design" and the session ended (the page went grey). An error on the save path
# reached Shiny's observer unhandled. D1: the save observers show the error and keep the session alive. D2: a caught save
# error closes the "Processing" modal. D3: a project folder changed after an omic's server has started is refused.
# These tests fail on bb158bdad (the error escapes, the modal stays, the folder changes).
library(testthat)

kit351Seen <- function() {
  seen <- new.env(parent = emptyenv())
  seen$notes <- character()
  seen$types <- character()
  seen$modals_removed <- 0L
  seen$logged <- character()
  seen
}

kit351MockUi <- function(seen, envir = parent.frame()) {
  testthat::local_mocked_bindings(
    showNotification = function(ui, ..., type = "default") {
      seen$notes <- c(seen$notes, paste(as.character(ui), collapse = " "))
      seen$types <- c(seen$types, type)
      invisible(NULL)
    },
    removeModal = function(...) {
      seen$modals_removed <- seen$modals_removed + 1L
      invisible(NULL)
    },
    showModal = function(...) invisible(NULL),
    .package = "shiny", .env = envir
  )
  testthat::local_mocked_bindings(
    log_error = function(...) {
      seen$logged <- c(seen$logged, paste(..., collapse = " "))
      invisible(NULL)
    },
    log_info = function(...) invisible(NULL),
    log_warn = function(...) invisible(NULL),
    .package = "logger", .env = envir
  )
}

test_that("D1 an error thrown inside adapter$save leaves the session alive, shows a notification and removes the modal", {
  seen <- kit351Seen()
  kit351MockUi(seen)
  real_adapter <- omicsDesignBuilderAdapter
  testthat::local_mocked_bindings(
    omicsDesignBuilderAdapter = function(config) {
      adapter <- real_adapter(config)
      adapter$save <- function(...) stop("boom in save")
      adapter
    },
    omicsDesignBatchMissingRuns = function(...) character()
  )
  runs <- module_ci_lipid_design_samples()
  suppressMessages(shiny::testServer(mod_omic_design_builder_server,
    args = list(
      data_tbl = function() module_ci_lipid_design_assays(layout = "single", samples = runs),
      config_list = shiny::reactive(list(deAnalysisParameters = list(formula_string = "~ 0 + group"))),
      column_mapping = shiny::reactive(module_ci_lipid_design_column_mapping(runs)),
      config = omicGuiConfig("lipidomics")
    ), {
      session$flushReact()
      session$setInputs(save_results = 1L)
      session$flushReact()
      # The session is alive: a second click is handled by the same observer.
      session$setInputs(save_results = 2L)
      session$flushReact()
      expect_null(session$returned())
    }))
  expect_identical(sum(seen$types == "error"), 2L)
  expect_match(seen$notes[[1L]], "boom in save", fixed = TRUE)
  expect_identical(seen$modals_removed, 2L)
  expect_match(seen$logged[[1L]], "boom in save", fixed = TRUE)
})

test_that("D1 an error in the proteomics results observer is shown and does not escape", {
  seen <- kit351Seen()
  kit351MockUi(seen)
  results_rv <- shiny::reactiveVal(NULL)
  shiny::testServer(function(input, output, session) {
    registerProtDesignBuilderResultsObserver(
      builderResultsRv = results_rv,
      workflowData = list(state_manager = NULL),
      experimentPaths = list(),
      session = session,
      runBuilderObserverShell = function(...) stop("boom in commit")
    )
  }, {
    session$flushReact()
    results_rv(list(design_matrix = data.frame(Run = "S1")))
    session$flushReact()
    results_rv(list(design_matrix = data.frame(Run = "S2")))
    session$flushReact()
  })
  expect_identical(sum(seen$types == "error"), 2L)
  expect_match(seen$notes[[1L]], "boom in commit", fixed = TRUE)
  expect_identical(seen$modals_removed, 2L)
})

test_that("D2 a caught proteomics save error removes the Processing modal", {
  seen <- kit351Seen()
  kit351MockUi(seen)
  source_dir <- withr::local_tempdir()
  testthat::local_mocked_bindings(
    validateOmicsDesignContrasts = function(...) list(valid = TRUE),
    persistProtDesignBuilderArtifacts = function(...) stop("disk write failed")
  )
  saved <- shiny::withReactiveDomain(shiny::MockShinySession$new(), runProtDesignBuilderSaveFlow(
    results = list(design_matrix = data.frame(Run = "S1"), config_list = list(), contrasts_tbl = NULL),
    workflowData = NULL, experimentPaths = list(source_dir = source_dir), session = NULL
  ))
  expect_false(saved)
  expect_identical(seen$modals_removed, 1L)
  expect_identical(seen$types, "error")
  expect_match(seen$notes, "disk write failed", fixed = TRUE)
})

test_that("D3 a project folder changed after the proteomics server has started is refused", {
  seen <- kit351Seen()
  setup_calls <- 0L
  base_a <- withr::local_tempdir()
  base_b <- withr::local_tempdir()
  workflow_data <- shiny::reactiveValues(
    tab_status = list(setup_import = "pending"), state_manager = list(workflow_type = "LFQ"),
    active_tab = function() "setup", processing_log = list()
  )
  testthat::local_mocked_bindings(
    setup_shiny_logger = function() invisible(NULL),
    setupDirectories = function(base_dir, omic_types, label = NULL, force = FALSE, reuse_existing = FALSE) {
      setup_calls <<- setup_calls + 1L
      list(proteomics = list(base_dir = file.path(base_dir, "proteomics"),
        source_dir = file.path(base_dir, "scripts", "proteomics"),
        results_dir = file.path(base_dir, "results", "proteomics")))
    },
    mod_proteomics_ui = function(id) shiny::div(id = id),
    mod_proteomics_server = function(...) workflow_data
  )
  kit351MockUi(seen)
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    session$setInputs(selected_omics = "proteomics")
    session$setInputs(start_analysis = 1)
    session$flushReact()
    session$setInputs(experiment_label = "demo_project", project_dir = base_a)
    session$setInputs(confirm_setup = 1)
    session$flushReact()
    expect_identical(values$initialized_omics, "proteomics")
    started_base <- values$project_base_dir
    calls_at_start <- setup_calls

    session$setInputs(project_dir = base_b)
    session$setInputs(confirm_setup = 2)
    session$flushReact()
    # Refused: the folder and the directories the started server uses are untouched.
    expect_identical(values$project_base_dir, started_base)
    expect_identical(setup_calls, calls_at_start)
  }))
})

# ---- D4 and D5 (owner, 2026-12-10): the UniProt lookup after Save Design -------------------------------------------

kit351Tsv <- function(entries) {
  header <- paste("Entry", "Entry Name", "Protein names", "Gene Names", "Organism", "Length", "Gene Ontology IDs",
    "Reviewed", "Protein existence", "Annotation", sep = "\t")
  rows <- if (length(entries)) paste(entries, paste0("N_", entries), paste("Protein", entries), paste0("G", entries),
    "Homo sapiens (Human)", "100", "GO:0005575", "reviewed", "Evidence at protein level", "5.0", sep = "\t")
  paste(c(header, rows), collapse = "\n")
}

# A UniProt double: answers each request with the requested accessions in reverse order (UniProt orders an answer by
# its own score); the log holds every request's query and `size`.
kit351UniprotDouble <- function(envir = parent.frame()) {
  log <- new.env(parent = emptyenv())
  log$queries <- character()
  log$sizes <- character()
  withr::local_envvar(http_proxy = "http://127.0.0.1:9", https_proxy = "http://127.0.0.1:9",
    HTTP_PROXY = "http://127.0.0.1:9", HTTPS_PROXY = "http://127.0.0.1:9", .local_envir = envir)
  httr2::local_mocked_responses(function(req) {
    parsed <- httr2::url_parse(req$url)$query
    log$queries <- c(log$queries, parsed$query)
    log$sizes <- c(log$sizes, parsed$size %||% NA_character_)
    asked <- regmatches(parsed$query, gregexpr("accession:[A-Z0-9]+", parsed$query))[[1L]]
    httr2::response(status_code = 200L, url = req$url, method = "GET", headers = list(`x-uniprot-release` = "2026_04"),
      body = charToRaw(kit351Tsv(rev(sub("accession:", "", asked)))))
  }, env = envir)
  log
}

kit351Download <- function(ids, ..., organism_filter = TRUE) {
  utils::capture.output(suppressMessages(value <- directUniprotDownload(
    input_tbl = data.frame(Protein.Ids = ids, stringsAsFactors = FALSE), output_path = withr::local_tempfile(fileext = ".tsv"),
    taxon_id = 9606, timeout = 60, api_delay = 0, organism_filter = organism_filter, ...)))
  value
}

test_that("D4 the organism filter is off only for a mixed species FASTA", {
  ids <- sprintf("P%05d", 10000L + 1:30)
  log <- kit351UniprotDouble()
  kit351Download(ids, batch_size = 100L)
  expect_match(log$queries, "AND organism_id:9606", fixed = TRUE)
  log <- kit351UniprotDouble()
  kit351Download(ids, batch_size = 100L, organism_filter = FALSE)
  expect_no_match(log$queries, "organism_id", fixed = TRUE)
  expect_match(log$queries, "accession:P10001 OR accession:P10002", fixed = TRUE)

  # The Save Design seam passes the flag from the import's mixed species setting.
  seen <- new.env(parent = emptyenv())
  seen$flags <- list()
  testthat::local_mocked_bindings(
    retrieveProtDesignUniprotAnnotations = function(..., organismFilter = TRUE) {
      seen$flags[[length(seen$flags) + 1L]] <- organismFilter
      data.frame(Entry = "P10001", stringsAsFactors = FALSE)
    }
  )
  seam <- function(mixed) {
    workflow_data <- new.env(parent = emptyenv())
    workflow_data$column_mapping <- list(protein_col = "Protein.Group")
    workflow_data$taxon_id <- 9606
    workflow_data$tab_status <- list(design_matrix = "pending")
    if (!is.null(mixed)) workflow_data$mixed_species_analysis <- list(enabled = mixed)
    session <- shiny::MockShinySession$new()
    utils::capture.output(suppressMessages(shiny::withReactiveDomain(session,
      completeProtDesignPostCheckpoint(workflow_data, list(), session, successMessage = "saved"))))
  }
  kit351MockUi(kit351Seen())
  seam(NULL)
  seam(FALSE)
  seam(TRUE)
  expect_identical(unlist(seen$flags), c(TRUE, TRUE, FALSE))
})

test_that("D4 a cache fetched with the other organism setting is not reused", {
  cache_dir <- withr::local_tempdir()
  calls <- 0L
  testthat::local_mocked_bindings(
    directUniprotDownload = function(..., organism_filter = TRUE) {
      calls <<- calls + 1L
      data.frame(Entry = "P10001", Gene.Ontology.IDs = "", Protein.names = "Protein 1", Protein.existence = "1",
        Annotation.score = "5", stringsAsFactors = FALSE)
    },
    uniprotGoIdToTerm = function(.data, ...) transform(.data, Go.Term = "Term 1"),
    goIdsNotInGoDb = function(...) list()
  )
  annotate <- function(filter) utils::capture.output(suppressMessages(getUniprotAnnotations(
    data.frame(Protein.Ids = "P10001", stringsAsFactors = FALSE), cache_dir = cache_dir, taxon_id = 9606,
    api_delay = 0, organism_filter = filter)))
  annotate(TRUE)
  annotate(TRUE)
  expect_identical(calls, 1L)
  annotate(FALSE)
  expect_identical(calls, 2L)
  annotate(FALSE)
  expect_identical(calls, 2L)
})

test_that("D5 larger batches give the same annotation table as the batches of 25, in fewer requests", {
  ids <- sprintf("P%05d", 10000L + 1:260)
  small_log <- kit351UniprotDouble()
  small <- kit351Download(ids, batch_size = 25L)
  large_log <- kit351UniprotDouble()
  large <- kit351Download(ids, batch_size = 100L)
  expect_identical(large, small)
  expect_identical(sort(large$Entry), sort(ids))
  expect_identical(large$Entry, ids)
  expect_length(small_log$queries, 11L)
  expect_length(large_log$queries, 3L)
  # Each request asks for as many entries as it names accessions (UniProt's page size is 25 unless `size` is set).
  expect_identical(large_log$sizes, c("100", "100", "100"))
  expect_identical(formals(getUniprotAnnotationsFull)$chunk_size, 100)
  expect_lte(formals(getUniprotAnnotationsFull)$api_delay, 0.1)
})
