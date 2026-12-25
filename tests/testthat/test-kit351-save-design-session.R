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
  # One plain text is shown; the message, class, call and frames are in the log (K351-04, K351-10).
  expect_identical(seen$notes[[1L]], omicsDesignSaveFailureText())
  expect_no_match(seen$notes[[1L]], "boom in save", fixed = TRUE)
  expect_identical(seen$modals_removed, 2L)
  expect_match(seen$logged[[1L]], "boom in save", fixed = TRUE)
  expect_match(seen$logged[[1L]], "[class: simpleError, error, condition]", fixed = TRUE)
  expect_match(seen$logged[[1L]], "Traceback (innermost last):", fixed = TRUE)
})

test_that("K351-05 outside a session the guard raises the original error", {
  expect_error(runOmicsDesignGuardedSave(function() stop("the original error")), "the original error", fixed = TRUE)
  # A silent condition passes through the guard inside a session too.
  shiny::withReactiveDomain(shiny::MockShinySession$new(),
    expect_error(runOmicsDesignGuardedSave(function() shiny::req(FALSE)), class = "shiny.silent.error"))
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
  expect_identical(seen$notes[[1L]], omicsDesignSaveFailureText())
  expect_match(seen$logged[[1L]], "boom in commit", fixed = TRUE)
  expect_identical(seen$modals_removed, 2L)
})

test_that("K351-03 an error entering the owner's scope is caught by the guard", {
  seen <- kit351Seen()
  kit351MockUi(seen)
  results_rv <- shiny::reactiveVal(NULL)
  testthat::local_mocked_bindings(withDIAStateScope = function(...) stop("scope entry failed"))
  shiny::testServer(function(input, output, session) {
    registerProtDesignBuilderResultsObserver(builderResultsRv = results_rv, workflowData = list(state_manager = NULL),
      experimentPaths = list(), session = session, runBuilderObserverShell = function(...) invisible(NULL))
  }, {
    session$flushReact()
    results_rv(list(design_matrix = data.frame(Run = "S1")))
    session$flushReact()
  })
  expect_identical(seen$types, "error")
  expect_match(seen$logged[[1L]], "scope entry failed", fixed = TRUE)
})

test_that("K351-06 the shared commit and the proteomics commit shell show the plain text on any error", {
  seen <- kit351Seen()
  kit351MockUi(seen)
  testthat::local_mocked_bindings(commitOmicsDesign = function(...) stop("plain failure in the commit"))
  shiny::withReactiveDomain(shiny::MockShinySession$new(), {
    committed <- runOmicsDesignCommitNow(list(), new.env(), list(source_dir = "x"), NULL, omicGuiConfig("lipidomics"))
    expect_null(committed)
    runProtDesignBuilderObserverShell(list(), list(state_manager = NULL), list(), session = NULL,
      showProcessingModal = function() invisible(NULL),
      hydrateBuilderResults = function(...) stop("hydrate failed"), saveRefusal = function(...) NULL)
  })
  expect_identical(seen$notes, rep(omicsDesignSaveFailureText(), 2L))
  expect_identical(seen$modals_removed, 2L)
  expect_match(seen$logged[[1L]], "plain failure in the commit", fixed = TRUE)
  expect_match(seen$logged[[2L]], "hydrate failed", fixed = TRUE)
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
  expect_identical(seen$notes, omicsDesignSaveFailureText())
  expect_match(seen$logged[[1L]], "disk write failed", fixed = TRUE)
})

test_that("K351-01 a refused proteomics save (no source folder, invalid contrast) closes the Processing modal", {
  seen <- kit351Seen()
  kit351MockUi(seen)
  results <- list(design_matrix = data.frame(Run = "S1"), config_list = list(), contrasts_tbl = NULL)
  shiny::withReactiveDomain(shiny::MockShinySession$new(), {
    expect_false(runProtDesignBuilderSaveFlow(results, NULL, list(source_dir = file.path(withr::local_tempdir(), "none")),
      session = NULL))
    expect_identical(seen$modals_removed, 1L)
    testthat::local_mocked_bindings(
      validateOmicsDesignContrasts = function(...) list(valid = FALSE, errors = "a contrast names no model term"))
    expect_false(runProtDesignBuilderSaveFlow(results, NULL, list(source_dir = withr::local_tempdir()), session = NULL))
    expect_identical(seen$modals_removed, 2L)
  })
  expect_identical(seen$types, c("error", "error"))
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
      dir.create(file.path(base_dir, "results", "proteomics"), recursive = TRUE, showWarnings = FALSE)
      list(proteomics = list(base_dir = file.path(base_dir, "proteomics"),
        source_dir = file.path(base_dir, "scripts", "proteomics"),
        results_dir = file.path(base_dir, "results", "proteomics")))
    },
    mod_proteomics_ui = function(id) shiny::div(id = id),
    mod_proteomics_server = function(...) workflow_data
  )
  kit351MockUi(seen)
  # app_server calls the imported `showNotification`, so it is mocked in the package's own namespace (K351-02).
  testthat::local_mocked_bindings(showNotification = function(ui, ..., type = "default") {
    seen$notes <- c(seen$notes, paste(as.character(ui), collapse = " "))
    seen$types <- c(seen$types, type)
    invisible(NULL)
  })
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
    expect_false("error" %in% seen$types)

    # The same folder confirmed again is not refused.
    session$setInputs(confirm_setup = 2)
    session$flushReact()
    expect_false("error" %in% seen$types)
    expect_identical(values$project_base_dir, started_base)
    calls_after_same <- setup_calls

    session$setInputs(project_dir = base_b)
    session$setInputs(confirm_setup = 3)
    session$flushReact()
    # Refused: the folder and the directories the started server uses are untouched, and the user is told.
    expect_identical(values$project_base_dir, started_base)
    expect_identical(setup_calls, calls_after_same)
    expect_identical(seen$types, "error")
    expect_match(seen$notes, "restart the app", fixed = TRUE)
    expect_match(seen$notes, started_base, fixed = TRUE)

    # Overwriting the running project is refused too (O1).
    session$setInputs(overwrite_project = 1)
    session$flushReact()
    expect_identical(setup_calls, calls_after_same)
    expect_identical(seen$types, c("error", "error"))
    expect_gte(calls_after_same, calls_at_start)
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
  expect_match(log$queries, "AND taxonomy_id:9606", fixed = TRUE)
  log <- kit351UniprotDouble()
  kit351Download(ids, batch_size = 100L, organism_filter = FALSE)
  expect_no_match(log$queries, "taxonomy_id", fixed = TRUE)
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

test_that("K351-06 an unmarked (single-organism) cache is fetched again when the organism filter is off", {
  cache_dir <- withr::local_tempdir()
  cached <- data.frame(Entry = "P10001", stringsAsFactors = FALSE)
  attr(cached, "organism_term") <- "taxonomy_id"  # KIT-444: a table fetched with the current query
  saveRDS(cached, file.path(cache_dir, "uniprot_annotations.RDS"))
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
  expect_identical(calls, 0L)
  annotate(FALSE)
  expect_identical(calls, 1L)
})

test_that("K351-09 the empty-annotation notice names no organism when the lookup had no organism filter", {
  filtered <- uniprotAnnotationSentence(list(reason = "no_rows", requested = 10L, taxon_id = 9606))
  unfiltered <- uniprotAnnotationSentence(list(reason = "no_rows", requested = 10L, taxon_id = NA))
  expect_match(filtered, "under organism 9606", fixed = TRUE)
  expect_no_match(unfiltered, "organism", fixed = TRUE)
  expect_match(unfiltered, "no entry for any of the 10 accessions", fixed = TRUE)
})

test_that("the proteomics builder does not say the design is saved before the annotation has run", {
  early <- omicGuiConfig("proteomics")$design$builder_texts[["save_success"]]
  expect_no_match(early, "saved successfully", ignore.case = TRUE)
  expect_match(early, "If protein annotations need to be fetched from UniProt", fixed = TRUE)
})

test_that("the page head holds a shiny:disconnected handler that shows the plain lost-connection box", {
  rendered <- htmltools::renderTags(app_ui(NULL))
  head <- paste(rendered$head, rendered$html)
  expect_match(head, "shiny:disconnected", fixed = TRUE)
  expect_match(head, "msr-disconnect-box", fixed = TRUE)
  expect_match(head, "The connection to the analysis engine was lost.", fixed = TRUE)
  expect_match(head, "Close MultiScholaR and start it again.", fixed = TRUE)
  expect_identical(disconnectNoticeText(), paste("The connection to the analysis engine was lost. Result files",
    "already written are in your project folder, but the open analysis cannot be continued. Close MultiScholaR and start",
    "it again. If you exported a session on the Normalization tab, you can load it on the differential analysis tab."))
})

test_that("K351-11 an error in the design-only import's commit is caught by the guard and the session survives", {
  seen <- kit351Seen()
  kit351MockUi(seen)
  testthat::local_mocked_bindings(runOmicsDesignCommit = function(...) stop("boom in the import commit"))
  payload <- module_ci_metab_design_payload(layout = "lc_pair")
  folder <- tempfile("kit351-import-")
  dir.create(folder)
  utils::write.table(payload$design_matrix, file.path(folder, "design_matrix.tab"), sep = "\t", row.names = FALSE,
    quote = FALSE)
  workflow <- module_ci_metab_design_workflow(payload)
  paths <- module_ci_metab_design_paths()
  paths$source_dir <- tempfile("kit351-source-")
  dir.create(paths$source_dir)
  session <- shiny::MockShinySession$new()
  result <- shiny::withReactiveDomain(session,
    runOmicsDesignOnlyImport(workflow, paths, folder, NULL, omicGuiConfig("metabolomics"), session))
  expect_false(result$ok)
  # The import's own "Importing design files..." notice is not an error; the guard's is.
  expect_identical(seen$notes[seen$types == "error"], omicsDesignSaveFailureText())
  expect_identical(seen$modals_removed, 1L)
  expect_match(seen$logged[[1L]], "boom in the import commit", fixed = TRUE)
})

test_that("K351-12 an error in the confirmed formula-only save is caught by the guard and the modal is removed", {
  seen <- kit351Seen()
  kit351MockUi(seen)
  key <- NULL
  shiny::testServer(function(input, output, session) {
    registerOmicsDesignResaveConfirmation(session)
    key <<- omicsDesignResaveKey(session)
  }, {
    assign(key, function() stop("boom in the pending save"), envir = session$userData)
    # The observer ignores the input's first value (ignoreInit), so the click is the second.
    session$setInputs(confirm_design_resave = 0L)
    session$flushReact()
    session$setInputs(confirm_design_resave = 1L)
    session$flushReact()
    # The session is alive: the observer ran to its end and the pending save was consumed.
    expect_null(get0(key, envir = session$userData, inherits = FALSE))
  })
  expect_identical(seen$types, "error")
  expect_identical(seen$notes[[1L]], omicsDesignSaveFailureText())
  # One removal by the confirmation itself, one by the guard.
  expect_identical(seen$modals_removed, 2L)
  expect_match(seen$logged[[1L]], "boom in the pending save", fixed = TRUE)
})
