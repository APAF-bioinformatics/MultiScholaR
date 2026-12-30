library(testthat)

# A loaded session: the project's own gene-name table, one config.ini write, the step settings study_parameters.txt
# states, and the differential analysis limits (restored where the file holds them, else the defaults and one line).
# Made-up data only.

limitsRecord <- function(source_dir, values) {
  names <- c("qvalue", "lfc", "formula")[seq_along(values)]
  jsonlite::write_json(list(analyses = list(differential_abundance = list(parameters = unname(Map(function(name, value)
    list(name = name, value = encodeWorkflowRecordValue(value)), names, values))))),
    file.path(source_dir, "analysis_record.json"), auto_unbox = TRUE, digits = NA)
}

limitsLoad <- function(recorded = list(), args = NULL, fasta = FALSE, controls = FALSE, record = NULL, annotation = TRUE,
    filled = NULL) {
  seen <- new.env()
  seen$numbers <- list()
  module_ci_prot_da_with_globals(code = {
    paths <- module_ci_prot_da_paths()
    payload <- module_ci_prot_da_session_payload()
    if (length(args)) payload$current_s4_object@args$daAnalysisUI <- args
    payload <- c(payload, recorded)
    module_ci_prot_da_write_session(paths$source_dir, payload)
    if (!annotation) unlink(file.path(paths$source_dir, "uniprot_dat_cln.RDS"))
    if (fasta) saveRDS(data.frame(database_id = payload$current_s4_object@protein_id_table$uniprot_acc,
      gene_name = paste0("GENE", seq_len(nrow(payload$current_s4_object@protein_id_table)))),
      file.path(paths$source_dir, "aa_seq_tbl_final.RDS"))
    if (controls) writeLines(c("P1", "P2"), file.path(paths$source_dir, "ruv_control_list.txt"))
    if (!is.null(record)) limitsRecord(paths$source_dir, record)
    da_data <- shiny::reactiveValues(current_s4_object = NULL, contrasts_available = NULL, formula_from_s4 = NULL,
      session_filled = filled)
    workflow_data <- module_ci_prot_da_workflow(payload$current_s4_object)
    captured <- module_ci_prot_da_shiny_mocks()
    testthat::local_mocked_bindings(updateNumericInput = function(session, inputId, label = NULL, value = NULL, ...)
      seen$numbers[[inputId]] <- value, updateSelectInput = function(session, inputId, label = NULL, choices = NULL,
      selected = NULL, ...) if (identical(inputId, "da_significance_method")) seen$method <- selected, .package = "shiny")
    shiny::testServer(module_ci_prot_da_load_module(da_data, workflow_data, paths), {
      session$setInputs(load_filtered_session = 1)
      session$flushReact()
    })
    seen$fasta <- shiny::isolate(workflow_data$aa_seq_tbl_final)
    seen$controls <- shiny::isolate(workflow_data$ruv_control_list)
    seen$said <- vapply(captured$notifications, function(note) paste(note$message %||% note$ui %||% "", collapse = " "), "")
  })
  seen
}

said <- function(seen, pattern) any(grepl(pattern, seen$said, fixed = TRUE))

test_that("a proteomics .rds load reads the project's gene-name table and control list", {
  seen <- limitsLoad(fasta = TRUE, controls = TRUE)
  expect_identical(nrow(seen$fasta), 6L)
  expect_identical(seen$controls, c("P1", "P2"))
  expect_true(said(seen, "FASTA gene names where UniProt gave none"))
  expect_true(said(seen, "Not recorded in this session: the organism, the column mapping."))
})

test_that("without that table the annotation sentence does not claim FASTA names", {
  seen <- limitsLoad()
  expect_null(seen$fasta)
  expect_true(said(seen, "Protein annotations loaded for 6 proteins (UniProt)."))
  expect_false(said(seen, "FASTA gene names"))
  expect_true(said(seen, "a RUV control list"))
})

test_that("without a UniProt table the FASTA names are still announced", {
  seen <- limitsLoad(fasta = TRUE, annotation = FALSE)
  expect_true(said(seen, "gene names come from the FASTA file"))
})

test_that("an .rds that holds no limits says so, and names the project's earlier record without setting it", {
  seen <- limitsLoad(record = list(0.1, 0.2, "~ 0 + group + batch"), filled = list(da_q_val_thresh = 0.01, treat_lfc_cutoff = 1))
  expect_length(seen$numbers, 0L)
  expect_true(said(seen, paste("This session does not record the model formula, the FDR threshold or the fold-change",
    "cutoff of a differential analysis. The page shows formula ~ 0 + group, FDR threshold 0.05 and fold-change cutoff 0;",
    "check them before you press Run. This project's earlier analysis record names formula ~ 0 + group + batch, FDR",
    "threshold 0.1 and fold-change cutoff 0.2.")))
})

test_that("limits an .rds holds are put back", {
  for (held in list(list(args = list(q_value_threshold = 0.1, log_fold_change_cutoff = 0.2)),
      list(recorded = list(da_ui_params = list(q_value_threshold = 0.1, log_fold_change_cutoff = 0.2))))) {
    seen <- do.call(limitsLoad, held)
    expect_identical(seen$numbers$da_q_val_thresh, 0.1)
    expect_identical(seen$numbers$treat_lfc_cutoff, 0.2)
    expect_false(said(seen, "of a differential analysis"))
  }
})

for (held in c(FALSE, TRUE)) local({
  held <- held
  test_that(sprintf("an old-style lipidomics .rds names the limits it does not record%s, and sets none of the record's",
      if (held) "" else " and the formula"), {
    root <- withr::local_tempdir()
    session_data <- module_ci_lipid_da_session_data()
    if (!held) session_data$current_s4_object@args$daAnalysisParameters <- NULL
    session_data$config_list$deAnalysisParameters$formula_string <- "~ 0 + group"
    limitsRecord(root, list(0.1, 0.2, "~ 0 + group + batch"))
    saveRDS(session_data, file.path(root, "lipid_filtered_session_data_latest.rds"))
    workflow <- module_ci_lipid_da_workflow(session_data$current_s4_object)
    capture <- module_ci_lipid_da_capture_ui()
    result <- module_ci_lipid_da_load(list(source_dir = root), workflow, module_ci_lipid_da_data_env(), capture)
    expect_identical(result$status, "success", info = result$message)
    line <- grep("of a differential analysis", unlist(capture$notifications), fixed = TRUE, value = TRUE)
    expect_match(line, paste0("does not record ", if (held) "" else "the model formula, ", "the FDR threshold"),
      fixed = TRUE)
    expect_match(line, paste0("The page shows ", if (held) "" else "formula ~ 0 + group, ", "FDR threshold 0.05"),
      fixed = TRUE)
    expect_match(line, paste0("record names ", if (held) "" else "formula ~ 0 + group + batch, ", "FDR threshold 0.1"),
      fixed = TRUE)
    expect_false(any(grepl("batch", unlist(capture$text_updates), fixed = TRUE)))
  })
})

test_that("a session archive saved before a differential analysis says that it records no limits", {
  helpers <- new.env(parent = globalenv())
  for (e in parse(testthat::test_path("test-ux-fix-trx-session.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, helpers)
  }
  helpers$trxSessionSkip()
  root <- withr::local_tempdir()
  corpus <- file.path(root, "corpus")
  dir.create(corpus)
  design <- helpers$trxSessionCorpus(corpus)
  exported <- helpers$trxSessionNormalised(file.path(root, "made"), corpus, design, FALSE)
  helpers$trxSessionExport(exported)
  archive <- list.files(exported$paths$source_dir, "[.]msdia[.]tar$", full.names = TRUE)[[1L]]
  empty <- helpers$trxSessionEmptyProject(file.path(root, "empty"))
  notes <- character()
  testthat::local_mocked_bindings(showNotification = function(ui, ...) notes <<- c(notes, paste(ui, collapse = " ")),
    .package = "shiny")
  loaded <- shiny::isolate(loadTrxDaSession(empty$session, empty$workflow, new.env(), empty$paths, chosen = archive))
  expect_identical(loaded$status, "success", info = loaded$message)
  expect_true(any(grepl("does not record the FDR threshold or the fold-change line", notes, fixed = TRUE)))
  expect_false(grepl("thresholds on this page are kept", loaded$message, fixed = TRUE))
})

test_that("config.ini takes the formula and its time in one replacement", {
  root <- withr::local_tempdir()
  writeLines(c("[deAnalysisParameters]", "formula_string = ~ 0 + group", "", "[other]", "kept = yes"),
    file.path(root, "config.ini"))
  # a disk that fills while the time line is written
  suppressMessages(trace("writeLines", quote(if (is.character(con)) text <- sub("^(; formula saved: .{4}).*", "\\1", text)),
    print = FALSE, where = baseenv()))
  withr::defer(suppressMessages(untrace("writeLines", where = baseenv())))
  before <- readLines(file.path(root, "config.ini"))
  for (formula in c("~ 0 + group + batch", "~ 0 + group")) {
    suppressWarnings(writeOmicsDaFormulaIni(root, list(deAnalysisParameters = list(formula_string = formula))))
    expect_identical(readLines(file.path(root, "config.ini")), before, info = formula)
    expect_identical(list.files(root), "config.ini")
  }
})

stepSettings <- list(da_ui_params = list(q_value_threshold = 0.1), enrichment_ui_params = list(q_value_cutoff = 0.2),
  enrichment_organism_filter = list(enabled = TRUE))

test_that("both writers of the session archive record the step settings", {
  seen <- new.env()
  testthat::local_mocked_bindings(isDIANativeSession = function(...) TRUE,
    resolveProtNormCorrelationTableNames = function(...) list(tsvFilename = "x.tsv"),
    resolveDIARuvRunDescription = function(...) list(ruv_mode = "skip"), diaLimpaNoRuvMode = function(...) NULL,
    resolveDIANormalisationMethod = function(...) "quantile",
    resolveProtSummaryReportTemplate = function(...) list(templateFilename = "x.rmd"),
    assertDIAExportReady = function(...) NULL, assertProtNormExportHeadCurrent = function(...) NULL,
    resolveDIAStateValue = function(...) list(), ensureTrxSessionProject = function(...) "id",
    setOmicsDesignFormula = function(config, ...) config,
    runDIANativeSessionExport = function(manager, metadata, ...) seen$written <- metadata,
    collectDIANativeGuiFiles = function(...) list(), .package = "MultiScholaR")
  manager <- new.env()
  manager$.context <- list(snapshot = list(current_state = "a", state_metadata = list(a = list(proteins = 1L))),
    owned_export = list(metadata_reference = "r", generation = "g"), head = list(entity_id = "h"))
  workflow <- c(list(state_manager = manager, config_list = list()), stepSettings)
  collected <- collectDIANativeSessionMetadata(workflow, list(), list(norm_method = "quantile", ruv_mode = "skip"))
  expect_identical(collected$metadata[names(stepSettings)], stepSettings)
  refreshDIANativeSummaryArchive(workflow, withr::local_tempdir(), force = TRUE)
  expect_identical(seen$written[names(stepSettings)], stepSettings)
})

test_that("an archive without the step settings states what its own steps record, and nothing else", {
  parameter <- function(name, value) list(name = name, value = encodeWorkflowRecordValue(value))
  testthat::local_mocked_bindings(resolveDIAStateValue = function(...) list(parameters = list(qvalue = 0.1, lfc = 0.2,
      formula = "~ 0 + group")), buildWorkflowAnalysisRecord = function(...) list(steps = list(list(operation = "enrichment",
      parameters = list(parameter("up_cutoff", 1), parameter("down_cutoff", 1), parameter("q_cutoff", 0.01),
        parameter("taxon_id", 9606))))), .package = "MultiScholaR")
  manager <- new.env()
  manager$.context <- list(snapshot = list(da_results = "r"))
  recorded <- protSessionRecordedStepSettings(manager)
  expect_identical(recorded$da_ui_params, list(q_value_threshold = 0.1, log_fold_change_cutoff = 0.2,
    formula_string = "~ 0 + group", treat_enabled = TRUE))
  expect_identical(recorded$enrichment_ui_params,
    list(up_log2fc_cutoff = 1, down_log2fc_cutoff = 1, q_value_cutoff = 0.01, organism_selected = 9606))
  expect_null(recorded$enrichment_organism_filter)
  testthat::local_mocked_bindings(buildWorkflowAnalysisRecord = function(...) list(steps = list()), .package = "MultiScholaR")
  manager$.context <- list(snapshot = list())
  expect_identical(protSessionRecordedStepSettings(manager), list())
})

methodSelected <- function(capture) unlist(lapply(capture$select_updates, function(update)
  if (identical(update$inputId, "da_significance_method")) update$selected))

for (kind in c("lipid", "metab")) local({
  kind <- kind
  omics <- function(what) get(sprintf("module_ci_%s_da_%s", kind, what))
  load <- function(held = NULL, record = NULL) {
    root <- withr::local_tempdir()
    session_data <- omics("session_data")()
    session_data$da_ui_params <- held
    saveRDS(session_data, file.path(root, paste0(kind, "_filtered_session_data_latest.rds")))
    if (!is.null(record)) jsonlite::write_json(list(analyses = list(differential_abundance = list(parameters = unname(Map(
      function(name, value) list(name = name, value = encodeWorkflowRecordValue(value)), names(record), record))))),
      file.path(root, "analysis_record.json"), auto_unbox = TRUE, digits = NA)
    workflow <- omics("workflow")(session_data$current_s4_object)
    capture <- omics("capture_ui")()
    # the helper's session is a name only: the number boxes are recorded as the select boxes are
    numbers <- new.env()
    testthat::local_mocked_bindings(updateNumericInput = function(session, inputId, label = NULL, value = NULL, ...)
      assign(inputId, value, envir = numbers), .package = "shiny")
    result <- omics("load")(list(source_dir = root), workflow, omics("data_env")(), capture)
    expect_identical(result$status, "success", info = result$message)
    list(method = methodSelected(capture), said = unlist(capture$notifications), numbers = as.list(numbers))
  }
  held <- list(q_value_threshold = 0.1, log_fold_change_cutoff = 0.2)

  test_that(sprintf("a %s .rds without the method sets Benjamini-Hochberg and says so", kind), {
    seen <- load(held)
    expect_identical(seen$method, "bh")
    expect_true(any(grepl("does not record how significance is decided", seen$said, fixed = TRUE)))
    seen <- load(held, list(qvalue = 0.1, lfc = 0.2, significance_method = "storey"))
    expect_identical(seen$method, "bh")
    expect_true(any(grepl("earlier analysis record names Storey q-value", seen$said, fixed = TRUE)))
    seen <- load()
    expect_identical(seen$method, "bh")
    expect_true(any(grepl("Nor does it record how significance is decided", seen$said, fixed = TRUE)))
  })

  test_that(sprintf("a %s .rds that records the method puts it back without a line", kind), {
    seen <- load(c(held, list(significance_method = "storey")))
    expect_identical(seen$method, "storey")
    expect_identical(seen$numbers[c("da_q_val_thresh", "treat_lfc_cutoff")], list(da_q_val_thresh = 0.1,
      treat_lfc_cutoff = 0.2))
    expect_false(any(grepl("significance is decided", seen$said, fixed = TRUE)))
  })
})

test_that("a proteomics .rds sets the recorded method, else Benjamini-Hochberg with a line", {
  ran <- list(q_value_threshold = 0.1, log_fold_change_cutoff = 0.2)
  seen <- limitsLoad(args = ran)
  expect_identical(seen$method, "bh")
  expect_true(said(seen, "does not record how significance is decided"))
  for (held in list(list(args = ran, recorded = list(da_significance_method = "bh")),
      list(args = c(ran, list(significance_method = "storey"))))) {
    seen <- do.call(limitsLoad, held)
    expect_identical(seen$method, held$recorded$da_significance_method %||% "storey")
    expect_false(said(seen, "significance is decided"))
  }
})

test_that("the differential run records the method for a session file, and leaves the table's arguments alone", {
  checkpoint <- list(slots = list(args = list(daAnalysisUI = list(q_value_threshold = 0.1, log_fold_change_cutoff = 0,
    formula_string = "~ 0 + group"))))
  testthat::local_mocked_bindings(readDIAStateMetadata = function(...) list(data = checkpoint), .package = "MultiScholaR")
  workflow <- new.env()
  settings <- list(da_q_val_thresh = 0.1, treat_lfc_cutoff = 0, formula_string = "~ 0 + group", da_significance_method = "bh")
  expect_null(commitDIADaArguments(NULL, settings, workflow, data.frame(full_format = "a=b-c"), "id"))
  expect_identical(workflow$da_ui_params$significance_method, "bh")
})

test_that("an archive records the run's settings only while its formula is the configuration's", {
  testthat::local_mocked_bindings(isDIANativeSession = function(...) TRUE,
    resolveProtNormCorrelationTableNames = function(...) list(tsvFilename = "x.tsv"),
    resolveDIARuvRunDescription = function(...) list(ruv_mode = "skip"),
    resolveDIANormalisationMethod = function(...) "quantile",
    resolveProtSummaryReportTemplate = function(...) list(templateFilename = "x.rmd"), .package = "MultiScholaR")
  manager <- new.env()
  manager$.context <- list(snapshot = list(current_state = "a", state_metadata = list(a = list(proteins = 1L))))
  held <- function(formula) collectDIANativeSessionMetadata(list(state_manager = manager,
    config_list = list(deAnalysisParameters = list(formula_string = formula)),
    da_ui_params = list(q_value_threshold = 0.1, formula_string = "~ 0 + group")), list(),
    list(norm_method = "quantile", ruv_mode = "skip"))$metadata$da_ui_params
  expect_identical(held("~0+group")$q_value_threshold, 0.1)
  expect_null(held("~ 0 + group + batch"))
})
