library(testthat)

# VAL-1254, after the session work: a load while the chosen file uploads, the internal-standard tables of a loaded
# analysis, the order of its factors, and what the page says once a load has moved files aside.

local({
  for (file in c("test-workflow-omics-sessions.R", "test-ux-fix2-omics-session.R", "test-ux-fix2-rna-session.R")) {
    for (e in parse(testthat::test_path(file))) {
      if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, parent.frame(2L))
    }
  }
})

uploading_text <- "The file is still being uploaded. Wait until it is finished, then press Load again."

test_that("Load is refused while the chosen session file is still uploading, and reads it once it has arrived", {
  withr::local_options(multischolar.test_mode = TRUE)
  said <- character()
  testthat::local_mocked_bindings(showNotification = function(ui, ...) said <<- c(said, ui), .package = "shiny")
  chooser <- NULL
  module <- function(id) shiny::moduleServer(id, function(input, output, session) {
    chooser <<- registerTrxDaSessionChooser(input, session)
  })
  shiny::testServer(module, {
    expect_true(chooser()$ok)
    # The page reports the choice before the upload starts; the input still holds nothing.
    session$setInputs(session_archive_standard_chosen = 1)
    expect_false(chooser()$ok)
    expect_identical(said, uploading_text)
    session$setInputs(session_archive_standard = data.frame(name = "a.msdia.tar", datapath = "/a/0.tar"))
    expect_identical(chooser(), list(ok = TRUE, path = "/a/0.tar"))
    # A second choice: the input still holds the first file.
    session$setInputs(session_archive_standard_chosen = 2)
    expect_false(chooser()$ok)
    session$setInputs(session_archive_standard = data.frame(name = "a.msdia.tar", datapath = "/b/0.tar"))
    expect_identical(chooser()$path, "/b/0.tar")
  })
})

test_that("proteomics' Load is refused while the chosen session file is still uploading", {
  withr::local_options(multischolar.test_mode = TRUE)
  said <- character()
  testthat::local_mocked_bindings(showNotification = function(ui, ...) said <<- c(said, as.character(ui)),
    showModal = function(...) said <<- c(said, "asked"), withProgress = function(...) said <<- c(said, "loading"),
    .package = "shiny")
  root <- withr::local_tempdir()
  module <- function(id) shiny::moduleServer(id, function(input, output, session) {
    da_server_load_session_handler(input, output, session, shiny::reactiveValues(), shiny::reactiveValues(),
      list(source_dir = root))
  })
  shiny::testServer(module, {
    session$setInputs(session_archive_standard_chosen = 1)
    session$setInputs(load_filtered_session = 1)
    expect_identical(said, uploading_text)
  })
})

# The ITSD tab's tables as the page builds them: the state read, and the rows selected.
itsdTables <- function(loaded, omic, restore = list()) {
  normData <- do.call(shiny::reactiveValues, c(list(assay_names = loaded$tab$assays_available), restore))
  captured <- new.env()
  captured$selected <- list()
  testthat::local_mocked_bindings(renderDataTable = function(expr, ...) force(expr),
    datatable = function(data, selection, ...) {
      captured$selected <- c(captured$selected, list(selection$selected))
      data
    }, formatStyle = function(table, ...) table, formatRound = function(table, ...) table, .package = "DT")
  testthat::local_mocked_bindings(readWorkflowOmicsItsdTables = function(binding, manager, assays, build, reference = NULL) {
    captured$reference <- reference %||% manager$current_state
    stats::setNames(rep(list(data.frame(feature_id = c("IS_1", "L2"), is_candidate = c(TRUE, FALSE))), length(assays)), assays)
  })
  shiny::isolate(omicNormItsdTables(new.env(), loaded$workflow, normData, omicGuiConfig(omic)))
  captured$unavailable <- shiny::isolate(normData$itsd_unavailable)
  captured
}

for (omic in c("lipidomics", "metabolomics")) {
  case <- omicsSessionCase(omic)

  test_that(sprintf("the internal-standard tables of a loaded %s session come from the values before normalisation", omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    exported <- omicsParityExported(case, file.path(root, "a"))
    loaded <- omicsParityLoad(case, exported$files, file.path(root, "b"))
    built <- itsdTables(loaded, omic)
    expect_identical(built$reference, case$states[[1]])
    expect_null(built$unavailable)

    # An earlier version's session holds only the normalised values: no table, and the reason.
    old <- omicsParityLoad(case, file.path(exported$source_dir, paste0(case$prefix, "_filtered_session_data_latest.rds")),
      file.path(root, "old"))
    none <- itsdTables(old, omic)
    expect_null(none$reference)
    expect_match(none$unavailable, "the values before normalisation", fixed = TRUE)
  })

  test_that(sprintf("the internal standards selected in a %s run are selected again after a load", omic), {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    exported <- omicsParityExported(case, file.path(root, "a"))
    loaded <- omicsParityLoad(case, exported$files, file.path(root, "b"))
    assays <- loaded$tab$assays_available
    held <- loaded$workflow$session_norm_tab
    held$itsd_selections <- stats::setNames(rep(list(2L), length(assays)), assays)
    loaded$workflow$session_norm_tab <- held
    normData <- shiny::reactiveValues()
    shiny::isolate(restoreOmicsNormTabState(loaded$workflow, normData, omicGuiConfig(omic)))
    built <- itsdTables(loaded, omic, list(itsd_restore = shiny::isolate(normData$itsd_restore)))
    expect_identical(unique(built$selected), list(2L))
  })
}

# The design tab's builder as the page runs it, over the bus a load leaves: the KO rows come first in the design, and the
# saved order was WT, KO.
designFactors <- function(omic, source_dir) {
  config <- omicGuiConfig(omic)
  runs <- c("KO_1", "KO_2", "WT_1", "WT_2")
  table <- data.frame(id = c("f1", "f2"), KO_1 = 1:2, KO_2 = 3:4, WT_1 = 5:6, WT_2 = 7:8)
  design <- data.frame(Run = runs, group = c("KO", "KO", "WT", "WT"), factor1 = c("KO", "KO", "WT", "WT"),
    factor2 = NA_character_, factor3 = NA_character_, batch = NA_character_, replicates = c(1L, 2L, 1L, 2L),
    tech_reps = NA_integer_)
  bus <- shiny::reactiveValues(data_tbl = list(assay = table), config_list = list(), design_matrix = design,
    contrasts_tbl = NULL, design_renames = list(renames = stats::setNames(character(0), character(0)), from_original = FALSE),
    column_mapping = stats::setNames(list("id"), config$design$id_mapping_key),
    state_manager = list(.context = list(experiment_paths = list(source_dir = source_dir))))
  shown <- NULL
  module <- function(id) shiny::moduleServer(id, function(input, output, session) {
    omicsDesignServerPlugins(config)$builder(bus, config)
  })
  testthat::local_mocked_bindings(saveWorkflowOwnedValue = function(value, ...) value)
  shiny::testServer(module, {
    session$flushReact()
    shown <<- output[["builder-session_info"]]
  })
  sub(".*Available factors: ([^\n]*).*", "\\1", shown)
}

for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
  test_that(sprintf("the %s design tab shows the factors in the saved order", omic), {
    source_dir <- withr::local_tempdir()
    expect_identical(designFactors(omic, source_dir), "KO, WT") # no recorded order: the rows'
    jsonlite::write_json(list(group_levels = list("WT", "KO")), file.path(source_dir, "manifest.json"), auto_unbox = TRUE)
    expect_identical(designFactors(omic, source_dir), "WT, KO")
  })
}

test_that("a load that moves files aside says which step writes the summary files; another project's session says so", {
  trx_fix$trxSessionSkip()
  root <- withr::local_tempdir()
  first <- trx_fix$project(root)
  # The differential analysis, run without any load, writes neither file.
  trx_fix$trxSessionFinish(first$owner, first$workflow$contrasts_tbl, first$paths)
  expect_false(any(file.exists(file.path(first$source_dir, c("analysis_record.json", "transcriptomics_normalized_data.tsv")))))
  trx_fix$trxSessionExport(first)

  empty <- trx_fix$trxSessionEmptyProject(file.path(root, "elsewhere"))
  other <- load_into(empty, archive_of(first))
  expect_identical(other$status, "success", info = other$message)
  expect_match(other$message, sprintf("^Session of project '%s', saved [-0-9: ]+, loaded\\. Next: press",
    basename(dirname(dirname(first$source_dir)))))
  expect_no_match(other$message, "Save Workflow Arguments", fixed = TRUE)

  writeLines("newer", file.path(first$paths$da_output_dir, "newer.tsv"))
  own <- load_into(first, replace = TRUE)
  expect_identical(own$status, "success", info = own$message)
  expect_match(own$message, "Session Summary tab writes them when you press 'Save Workflow Arguments'", fixed = TRUE)
  expect_no_match(own$message, "another project", fixed = TRUE)
})

project_ids <- function(project) readLines(file.path(project$paths$source_dir, "session_project_id.txt"))

test_that("a project that receives another project's session keeps its own identity; a new import ends the loan", {
  trx_fix$trxSessionSkip()
  root <- withr::local_tempdir()
  first <- trx_fix$project(root)
  trx_fix$trxSessionExport(first)
  receiving <- trx_fix$trxSessionEmptyProject(file.path(root, "receiving"))
  expect_identical(load_into(receiving, archive_of(first))$status, "success")
  own <- project_ids(receiving)
  expect_length(own, 2L)
  expect_false(identical(own[[1L]], project_ids(first)[[1L]]))
  expect_true(startsWith(own[[2L]], paste0(project_ids(first)[[1L]], " ")))

  # The same analysis again, after its own differential analysis: asked, not refused.
  trx_fix$trxSessionFinish(receiving$workflow$state_manager, receiving$workflow$contrasts_tbl, receiving$paths)
  again <- load_into(receiving, archive_of(first))
  expect_identical(again$status, "confirm", info = again$message)

  # A new import writes its own design table: the session is then another analysis' and is refused.
  design <- file.path(receiving$paths$source_dir, "design_matrix.tab")
  expect_true(file.exists(design))
  cat("another\timport\n", file = design, append = TRUE)
  before <- tree(receiving$paths)
  refused <- load_into(receiving, archive_of(first), replace = TRUE)
  expect_identical(refused$message, trxSessionRefusalTexts()$different)
  expect_identical(tree(receiving$paths), before)

  # What the receiving project exports carries its own identity: the first project, holding newer work, refuses it.
  file.copy(file.path(first$paths$source_dir, "design_matrix.tab"), design, overwrite = TRUE)
  trx_fix$trxSessionExport(receiving)
  trx_fix$trxSessionFinish(first$workflow$state_manager, first$workflow$contrasts_tbl, first$paths)
  expect_identical(load_into(first, archive_of(list(source_dir = receiving$paths$source_dir)))$message, trxSessionRefusalTexts()$different)
})

test_that("Load and replace sets the summary back and moves the replaced analysis's integration input aside", {
  trx_fix$trxSessionSkip()
  root <- withr::local_tempdir()
  first <- trx_fix$project(root)
  trx_fix$trxSessionExport(first)
  integration <- first$paths$integration_dir
  dir.create(file.path(integration, "transcriptomics"), recursive = TRUE, showWarnings = FALSE)
  replaced <- c("transcriptomics_normalized_data.tsv", "transcriptomics/input.json")
  for (name in c(replaced, "proteomics_x.tsv")) writeLines("of the analysis on screen", file.path(integration, name))
  trx_fix$trxSessionFinish(first$owner, first$workflow$contrasts_tbl, first$paths)
  first$workflow$tab_status <- list(setup_import = "complete", design_matrix = "complete", quality_control = "complete",
    normalization = "complete", differential_analysis = "complete", session_summary = "complete")
  loaded <- load_into(first, replace = TRUE)
  expect_identical(loaded$status, "success", info = loaded$message)
  expect_identical(first$workflow$tab_status$session_summary, "pending")
  expect_identical(list.files(integration, recursive = TRUE), "proteomics_x.tsv")
  aside <- list.files(first$source_dir, pattern = "^replaced_by_session_load_", full.names = TRUE)
  expect_true(all(file.exists(file.path(aside, "integration", replaced))))
})

for (omic in c("lipidomics", "metabolomics")) {
  test_that(sprintf("a %s load that replaces an analysis moves its integration input aside and resets the summary", omic), {
    skip_if_not(workflowOwnerCapable())
    case <- omicsSessionCase(omic)
    root <- withr::local_tempdir()
    exported <- omicsParityExported(case, file.path(root, "a"))
    source_dir <- file.path(root, "b", "source")
    integration <- file.path(root, "b", "integration")
    dir.create(source_dir, recursive = TRUE)
    dir.create(file.path(integration, omic), recursive = TRUE)
    writeLines("another analysis", file.path(source_dir, "design_matrix.tab"))
    writeLines("another design", file.path(exported$source_dir, "design_matrix.tab"))
    omicsSessionExport(case, exported$workflow, exported$source_dir)
    replaced <- c(paste0(omic, "_run_final_s4.RDS"), file.path(omic, "input.json"))
    for (name in c(replaced, "proteomics_x.tsv")) writeLines("replaced", file.path(integration, name))
    file.copy(list.files(exported$source_dir, full.names = TRUE), source_dir)
    writeLines("another analysis", file.path(source_dir, "design_matrix.tab"))
    session <- omicsOwnerSession()
    workflow <- omicsSessionWorkflow(case, source_dir, session, commit = FALSE)
    workflow$tab_status <- c(omicsParityStatus()[1:5], list(session_summary = "complete"))
    testthat::local_mocked_bindings(showNotification = quietFn, removeNotification = quietFn, updateSelectInput = quietFn,
      updateTextAreaInput = quietFn, .package = "shiny")
    config <- omicGuiConfig(case$omic)
    result <- shiny::withReactiveDomain(session, loadOmicDaSession(session, workflow, new.env(),
      list(source_dir = source_dir, integration_dir = integration), config$da, config$binding$binding, replace = TRUE))
    expect_identical(result$status, "success", info = result$message)
    expect_identical(workflow$tab_status$session_summary, "pending")
    expect_identical(list.files(integration, recursive = TRUE), "proteomics_x.tsv")
  })
}

test_that("the load message names the restored cutoff, or says that the thresholds on the page are kept", {
  settings <- list(da_test = "limma_voom", da_q_val_thresh = 0.1, treat_lfc_cutoff = 0.5)
  expect_match(trxSessionRestoredText(settings, NULL), "(significance threshold 0.1, fold-change line 0.5).", fixed = TRUE)
  settings$da_test <- NULL
  expect_match(trxSessionRestoredText(settings, NULL, "lipidomics"),
    "significance threshold 0.1, log fold-change cutoff 0.5.", fixed = TRUE)
  expect_match(trxSessionRestoredText(list(), NULL), "the thresholds on this page are kept", fixed = TRUE)
})

test_that("a file name too long for a session file is refused in a sentence", {
  file <- withr::local_tempfile()
  writeLines("x", file)
  spec <- list(list(source = file, destination = paste0("publication_graphs/", strrep("n", 250), ".txt")))
  expect_error(checkTrxSessionExportFiles(spec), "its name is too long for a session file",
    class = "trx_session_export_refused")
})
