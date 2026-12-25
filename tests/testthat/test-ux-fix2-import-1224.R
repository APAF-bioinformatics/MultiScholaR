# UX review round two, proteomics import repairs: G1-09, G1-08, G2-08, G2-15, G2-20, G3-11, G1-31, G3-40.
# Every file is made up. The two-letter TMT channel names (128ND) are not yet confirmed against a real export.

ux2File <- function(columns, rows = 4L, ids = sprintf("P%05d", seq_len(rows)), ext = ".txt", quote = FALSE,
                    env = parent.frame()) {
  table <- data.frame(Accession = ids, stringsAsFactors = FALSE)
  for (i in seq_along(columns)) table[[columns[[i]]]] <- seq_len(rows) * 100 + i
  path <- withr::local_tempfile(fileext = ext, .local_envir = env)
  if (identical(ext, ".xlsx")) openxlsx::write.xlsx(table, path) else
    utils::write.table(table, path, sep = "\t", row.names = FALSE, quote = quote)
  path
}
ux2Abundance <- function(plex, channel, sample) sprintf("Abundance: %s: %s, %s", plex, channel, sample)
ux2Read <- function(path) suppressWarnings(suppressMessages(importProteomeDiscovererTMTData(path)))
ux2Html <- function(x) paste(as.character(x), collapse = "\n")

test_that("G1-09: two-letter channel names are read", {
  result <- ux2Read(ux2File(ux2Abundance("F1", c("126", "127N", "127ND", "128CD"), c("KO_1", "KO_2", "WT_1", "WT_2"))))
  expect_setequal(unique(result$data$Run), c("126_KO_1", "127N_KO_2", "127ND_WT_1", "128CD_WT_2"))
})

test_that("G1-09: a column that cannot be read stops the import and is named with those that were read", {
  path <- ux2File(c(ux2Abundance("F1", c("126", "127N"), c("KO_1", "WT_1")), "Abundance: F1: 128N",
    "Abundance: F1: 129-X, KO_3"))
  error <- tryCatch(ux2Read(path), error = identity)
  expect_s3_class(error, "prot_import_tmt_unread_channels")
  expect_match(conditionMessage(error), "2 of 4 'Abundance:' columns", fixed = TRUE)
  expect_match(conditionMessage(error), "'Abundance: F1: 128N', 'Abundance: F1: 129-X, KO_3'", fixed = TRUE)
  expect_match(conditionMessage(error), "could be read: 'Abundance: F1: 126, KO_1', 'Abundance: F1: 127N, WT_1'", fixed = TRUE)
  unnamed <- tryCatch(ux2Read(ux2File(c("Abundance: F1: 126", "Abundance: F1: 127N"))), error = identity)
  expect_match(conditionMessage(unnamed), "have no sample name", fixed = TRUE)
})

test_that("G1-09: a PSM export with a two-letter channel rolls it up, and an unreadable one is named", {
  psm <- function(channels) {
    table <- data.frame(`Spectrum File` = "a.raw", `First Scan` = 1:3, `PSM Ambiguity` = "Unambiguous",
      `# Proteins` = 1L, `Protein Accessions` = "P00001", check.names = FALSE)
    for (channel in channels) table[[paste("Abundance:", channel)]] <- 10
    path <- withr::local_tempfile(fileext = ".txt", .local_envir = parent.frame())
    utils::write.table(table, path, sep = "\t", row.names = FALSE, quote = FALSE)
    path
  }
  result <- suppressMessages(importProteomeDiscovererTMTData(psm(c("126", "127ND")), psm_rollup = list()))
  expect_setequal(unique(result$data$Run), c("b1_126", "b1_127ND"))
  error <- tryCatch(suppressMessages(importProteomeDiscovererTMTData(psm(c("126", "127N", "129-X")),
    psm_rollup = list())), error = identity)
  expect_match(conditionMessage(error), "'Abundance: 129-X'", fixed = TRUE)
})

test_that("G1-08: several plexes in one table fill the batch from the F number", {
  result <- ux2Read(ux2File(c(ux2Abundance("F1", c("126", "127N"), c("KO_1", "WT_1")),
    ux2Abundance("F2", c("126", "127N"), c("KO_2", "WT_2")))))
  batches <- unique(result$data[c("Run", "Batch")])
  expect_identical(batches$Batch, c("F1", "F1", "F2", "F2"))
  expect_identical(batches$Run, c("126_KO_1", "127N_WT_1", "126_KO_2", "127N_WT_2"))
  expect_identical(result$column_mapping$batch_col, "Batch")
})

test_that("G1-08: one F number for each column names no plexes: no batch, as before", {
  result <- ux2Read(ux2File(c(ux2Abundance("F1", "126", "KO_1"), ux2Abundance("F2", "127N", "WT_1"))))
  expect_false("Batch" %in% names(result$data))
  expect_null(result$tmt_plexes)
})

test_that("G1-08: the same pool name in both plexes no longer stops the import", {
  result <- ux2Read(ux2File(c(ux2Abundance("F1", c("126", "127N"), c("Pool", "WT_1")),
    ux2Abundance("F2", c("126", "127N"), c("Pool", "WT_2")))))
  expect_setequal(unique(result$data$Run), c("F1_126_Pool", "F1_127N_WT_1", "F2_126_Pool", "F2_127N_WT_2"))
  html <- ux2Html(buildProtImportTmtPlexUi(result$tmt_plexes))
  expect_match(html, "This file holds 2 TMT plexes (F1, F2)", fixed = TRUE)
  expect_match(html, "Batch F1 (2 channels): 126 (Pool), 127N (WT_1)", fixed = TRUE)
  expect_match(html, "press &#39;Assign batch&#39;|press 'Assign batch'")
})

test_that("G1-08: the files of a zip are named beside their batch", {
  dir <- withr::local_tempdir()
  for (name in c("PlateA.txt", "PlateB.txt")) {
    file.copy(ux2File(ux2Abundance("F1", c("126", "127N"), c("KO_1", "WT_1"))), file.path(dir, name))
  }
  zip <- withr::local_tempfile(fileext = ".zip")
  withr::with_dir(dir, utils::zip(zip, c("PlateA.txt", "PlateB.txt"), flags = "-q"))
  result <- ux2Read(zip)
  expect_setequal(unique(result$data$Batch), c("b1", "b2"))
  html <- ux2Html(buildProtImportTmtPlexUi(result$tmt_plexes))
  expect_match(html, "Batch b1 = PlateA.txt (2 channels)", fixed = TRUE)
  expect_match(html, "Batch b2 = PlateB.txt (2 channels)", fixed = TRUE)
})

test_that("G1-08: one plex gives no batch, as before", {
  result <- ux2Read(ux2File(ux2Abundance("F1", c("126", "127N"), c("KO_1", "WT_1"))))
  expect_false("Batch" %in% names(result$data))
  expect_null(result$tmt_plexes)
})

ux2Workflow <- function() {
  list2env(list(data_tbl = data.frame(x = 1), data_cln = data.frame(x = 1), data_format = "maxquant",
    data_type = "protein", column_mapping = list(run_col = "Run"), fasta_file_path = "first.fasta",
    config_list = list(a = 1), processing_log = list(setup_import = list(n_runs = 4L)),
    tab_status = list(setup_import = "complete", design_matrix = "complete"),
    state_manager = WorkflowState$new(audit_enabled = FALSE)))
}
ux2Fail <- function(workflow, local, step) {
  runProtImportProcessingSafely(step, workflowData = workflow, localData = local, logError = function(...) NULL,
    resetWorkflowState = function(...) resetProtImportWorkflowStateOnError(..., removeModal = function() NULL,
      showNotification = function(...) NULL, messageFn = function(...) NULL))
}

test_that("G2-08: a failed second import leaves the project as it was", {
  workflow <- ux2Workflow()
  before <- mget(c("data_tbl", "data_cln", "data_format", "column_mapping", "fasta_file_path", "config_list",
    "processing_log", "tab_status"), envir = workflow)
  local <- list2env(list())
  ux2Fail(workflow, local, function() {
    workflow$data_tbl <- data.frame(x = 2)
    workflow$data_cln <- data.frame(x = 2)
    workflow$data_format <- "fragpipe"
    workflow$config_list <- NULL
    stop("wrong file.")
  })
  expect_identical(mget(names(before), envir = workflow), before)
  expect_identical(local$import_error, "The new file was not imported: wrong file. Your earlier import is unchanged.")
})

test_that("G2-08: a failed first import is still cleared", {
  workflow <- list2env(list(tab_status = list(), state_manager = WorkflowState$new(audit_enabled = FALSE)))
  local <- list2env(list())
  ux2Fail(workflow, local, function() {
    workflow$data_tbl <- data.frame(x = 2)
    stop("boom")
  })
  expect_null(workflow$data_tbl)
  expect_match(local$import_error, "Nothing was imported.", fixed = TRUE)
})

test_that("G2-08: the organism window's Cancel after a second import puts the earlier one back", {
  workflow <- ux2Workflow()
  local <- list2env(list())
  ux2Fail(workflow, local, function() {
    workflow$data_tbl <- data.frame(x = 2)
    local$waiting_for_organism_selection <- TRUE
  })
  cancelProtImportOrganismSelection(workflow, local, removeModal = function() NULL,
    showNotification = function(...) NULL, logInfo = function(...) NULL)
  expect_identical(workflow$data_tbl, data.frame(x = 1))
  expect_identical(workflow$tab_status$setup_import, "complete")
  expect_match(local$import_error, "Your earlier import is unchanged.", fixed = TRUE)
})

test_that("G2-15: a FragPipe peptide table is refused at import, a protein table is not", {
  table <- function(ids) {
    path <- withr::local_tempfile(fileext = ".tsv", .local_envir = parent.frame())
    utils::write.table(data.frame(`Protein ID` = ids, `S1 Intensity` = seq_along(ids), `S2 Intensity` = seq_along(ids),
      check.names = FALSE), path, sep = "\t", row.names = FALSE, quote = FALSE)
    path
  }
  expect_error(suppressMessages(importFragPipeData(table(c("P1", "P1", "P2")))), "combined_protein.tsv")
  expect_s3_class(suppressMessages(importFragPipeData(table(c("P1", "P2"))))$data, "data.frame")
})

test_that("G2-20: Excel, quoted and plain TMT tables are all recognised", {
  columns <- ux2Abundance("F1", c("126", "127N"), c("KO_1", "WT_1"))
  paths <- c(ux2File(columns), ux2File(columns, quote = TRUE), ux2File(columns, ext = ".xlsx"))
  for (path in paths) {
    headers <- readProtImportHeaders(path)
    expect_identical(detectProteomicsFormat(headers, basename(path))$format, "pd_tmt")
  }
})

test_that("G3-11: the format card has no score and is judged by the columns the reader needs", {
  card <- function(headers) {
    format <- detectProteomicsFormat(headers, "proteinGroups.txt")
    ux2Html(buildProtImportFormatDetectionUi(format$format, format$confidence,
      missing = protImportMissingColumns(headers, format$format)))
  }
  normal <- list(c("Accession", "Abundance: F1: 126, A"),
    c("Protein IDs", "Majority protein IDs", "Gene names", "Intensity A", "LFQ intensity A"),
    c("Protein", "Protein ID", "Gene", "Description", "A Intensity", "A MaxLFQ Intensity"),
    c("Protein.Group", "Stripped.Sequence", "Precursor.Id", "Run", "Q.Value", "Precursor.Quantity"))
  for (headers in normal) {
    expect_match(card(headers), "alert-success", fixed = TRUE)
    expect_no_match(card(headers), "Confidence")
  }
  expect_match(card(c("just", "text")), "alert-danger", fixed = TRUE)
  expect_match(ux2Html(buildProtImportFormatSpecificOptionsUi("pd_tmt", shiny::NS("p"))), "no options to set",
    fixed = TRUE)
})

test_that("G3-11: the count table card reports what will be read", {
  data <- data.frame(GeneID = "g1", GeneName = "a", S1 = 1, S2 = 2)
  expect_match(ux2Html(omicImportCountsStatus(data, "GeneID", "GeneName")),
    "Read as: 1 genes, 2 samples. Gene ID column: GeneID. Gene name column: GeneName.", fixed = TRUE)
  data$S2 <- "x"
  expect_match(ux2Html(omicImportCountsStatus(data, "GeneID", "GeneName")), "alert-danger", fixed = TRUE)
})

test_that("G1-31: the summary names the quantity read", {
  path <- withr::local_tempfile(fileext = ".txt")
  utils::write.table(data.frame(`Majority protein IDs` = c("P1", "P2"), `Intensity A` = 1:2, `Intensity B` = 3:4,
    check.names = FALSE), path, sep = "\t", row.names = FALSE, quote = FALSE)
  result <- suppressMessages(importMaxQuantData(path, use_lfq = TRUE))
  workflow <- list2env(list(processing_log = list(), state_manager = WorkflowState$new(audit_enabled = FALSE)))
  log <- finalizeProtImportSetupState(workflow, result, "maxquant", "p.txt", "p.fasta", 9606, "Homo sapiens")
  html <- ux2Html(buildProtImportDataSummaryUi(result$data, log))
  expect_match(html, "Quantity read: Intensity (not normalised). Your file has no LFQ intensity columns", fixed = TRUE)
})

test_that("G3-40: only a positive whole number is taken as a taxonomy number", {
  for (ok in list(9606, 559292, 999999, NA_real_, NULL)) expect_null(protImportTaxonProblem(ok, FALSE))
  for (bad in list(-1, 0, 1.5)) expect_match(protImportTaxonProblem(bad, FALSE), "9606 for human", fixed = TRUE)
  expect_null(protImportTaxonProblem(-1, TRUE))
  expect_match(formatProtEnrichAnalysisMethodText(list(supported = FALSE, method = "clusterProfiler",
    species_name = "Taxon 999999")), "KEGG and Reactome are not tested", fixed = TRUE)
})

ux2Gappy <- function(env = parent.frame()) {
  ux2File(c(ux2Abundance("F1", c("126", "127N"), c("KO_1", "WT_1")), "Abundance: F1: 128N",
    ux2Abundance("F2", c("126", "127N"), c("KO_2", "WT_2")), "Abundance: F2: 129-X, B"), env = env)
}

test_that("round 2: without an answer a file with unreadable channels is refused; the caller's answer is followed and recorded", {
  path <- ux2Gappy()
  expect_error(ux2Read(path), class = "prot_import_tmt_unread_channels")
  drop <- suppressWarnings(suppressMessages(importProteomeDiscovererTMTData(path, unread_channels = "drop")))
  expect_setequal(unique(drop$data$Run), c("126_KO_1", "127N_WT_1", "126_KO_2", "127N_WT_2"))
  expect_false(any(c("Abundance: F1: 128N", "Abundance: F2: 129-X, B") %in% names(drop$data)))
  expect_identical(vapply(drop$import_options$channels_left_out, `[[`, "", "column"),
    c("Abundance: F1: 128N", "Abundance: F2: 129-X, B"))
  expect_identical(drop$import_options$channels_left_out[[1L]]$rows_with_values, 4L)
  expect_identical(drop$import_options$unread_channels_choice, "drop")

  keep <- suppressWarnings(suppressMessages(importProteomeDiscovererTMTData(path, unread_channels = "keep_unnamed")))
  expect_true("128N" %in% keep$data$Run)
  expect_identical(unlist(keep$import_options$channels_kept_without_sample_name), "128N")
  expect_identical(unique(keep$data$Batch[keep$data$Run == "128N"]), "F1")
  expect_length(keep$import_options$channels_left_out, 1L)
})

test_that("round 2: a left-out channel does not change the plexes, and a plex with one readable channel is named", {
  path <- ux2File(c(ux2Abundance("F1", c("126", "127N"), c("KO_1", "WT_1")), ux2Abundance("F2", "126", "KO_2"),
    "Abundance: F2: 127N"))
  result <- suppressWarnings(suppressMessages(importProteomeDiscovererTMTData(path, unread_channels = "drop")))
  batches <- unique(result$data[c("Run", "Batch")])
  expect_identical(batches$Batch, c("F1", "F1", "F2"))
  expect_match(ux2Html(buildProtImportTmtPlexUi(result$tmt_plexes)), "(1 channel):", fixed = TRUE)
  seen <- inspectPdTmtChannels(path)
  expect_match(seen$single_channel_plexes, "Only 1 channel of plex F2", fixed = TRUE)
  expect_identical(seen$columns[[1L]]$rows_with_values, 4L)
  expect_true(seen$can_drop && seen$can_keep)
})

test_that("round 2: nothing readable and nothing named is not asked about; all unnamed can be kept but not dropped", {
  none <- inspectPdTmtChannels(ux2File(c("Abundance: F1: 129-X, A", "Abundance: F1: 130-X, B")))
  expect_false(none$can_drop || none$can_keep)
  unnamed <- inspectPdTmtChannels(ux2File(c("Abundance: F1: 126", "Abundance: F1: 127N")))
  expect_true(unnamed$can_keep)
  expect_false(unnamed$can_drop)
  expect_null(inspectPdTmtChannels(ux2File(ux2Abundance("F1", c("126", "127N"), c("A", "B")))))
})

test_that("round 2: a PSM table with an unreadable reporter column is asked about and follows the answer", {
  psm <- function() {
    table <- kit302PlantedPsms()
    table[["Abundance: 127ND-x"]] <- "5"
    kit302WritePsm(table, tempfile(fileext = ".txt"))
  }
  path <- psm()
  expect_error(suppressMessages(importProteomeDiscovererTMTData(path, psm_rollup = list())),
    class = "prot_import_psm_incomplete")
  result <- suppressMessages(importProteomeDiscovererTMTData(path, psm_rollup = list(), unread_channels = "drop"))
  expect_identical(result$import_options$channels_left_out[[1L]]$column, "Abundance: 127ND-x")
  expect_identical(result$import_options$channels_left_out[[1L]]$rows_with_values,
    result$import_options$channels_left_out[[1L]]$rows)
  expect_identical(inspectPdTmtChannels(path)$columns[[1L]]$column, "Abundance: 127ND-x")
})

test_that("round 2: F numbers not taken as plexes are stated on the page", {
  result <- ux2Read(ux2File(c(ux2Abundance("F1", "126", "KO_1"), ux2Abundance("F2", "127N", "WT_1"))))
  html <- ux2Html(buildProtImportUnusedPlexUi(result$tmt_unused_plexes))
  expect_match(html, "carry 2 different F numbers (F1, F2)", fixed = TRUE)
  expect_match(html, "enter the plex as the batch in Design Matrix, Assign Metadata", fixed = TRUE)
})

test_that("round 2: a refused second import shows no success message under its own", {
  html <- ux2Html(buildProtImportStatusUi(FALSE, data.frame(x = 1), "pd_tmt", "protein",
    importError = "The new file was not imported: x. Your earlier import is unchanged."))
  expect_match(html, "Your earlier import is unchanged.", fixed = TRUE)
  expect_false(grepl("Data imported successfully", html, fixed = TRUE))
})

ux2Repeats <- function(plexes = c("F1", "F2", "F3"), env = parent.frame()) {
  ux2File(unlist(lapply(plexes, ux2Abundance, c("126", "127N"), c("Sample 1", "Sample 2"))), env = env)
}

test_that("audit: the same channels and names in every plex are asked about, not read as extra samples", {
  path <- ux2Repeats()
  expect_error(ux2Read(path), class = "prot_import_tmt_repeated_names")
  expect_identical(inspectPdTmtChannels(path)$repeated_plexes, c("F1", "F2", "F3"))
  result <- suppressMessages(importProteomeDiscovererTMTData(path, repeated_plexes = "different_samples"))
  expect_length(unique(result$data$Run), 6L)
  expect_identical(result$import_options$repeated_plexes_choice, "different_samples")
  # A pool in every plex, with other names beside it, is not the question.
  pool <- ux2File(c(ux2Abundance("F1", c("126", "127N"), c("Pool", "A")), ux2Abundance("F2", c("126", "127N"), c("Pool", "B"))))
  expect_null(inspectPdTmtChannels(pool))
  expect_s3_class(ux2Read(pool)$data, "data.frame")
})

test_that("audit: the question offers both answers, alone and beside the channel question", {
  ns <- shiny::NS("p")
  alone <- ux2Html(buildProtImportChannelModal(inspectPdTmtChannels(ux2Repeats()), ns))
  for (text in c("Different samples (several plexes)", "The same samples, measured several times", "p-tmt_cancel_channels")) {
    expect_match(alone, text, fixed = TRUE)
  }
  both <- ux2File(c(ux2Abundance("F1", c("126", "127N"), c("A", "B")), "Abundance: F1: 128N",
    ux2Abundance("F2", c("126", "127N"), c("A", "B")), "Abundance: F2: 128N"))
  html <- ux2Html(buildProtImportChannelModal(inspectPdTmtChannels(both), ns))
  for (text in c("p-tmt_repeats", "The same samples, measured several times", "p-tmt_drop_channels")) {
    expect_match(html, text, fixed = TRUE)
  }
})

test_that("audit: one plex with a single channel keeps the batch on every plex", {
  two <- c(ux2Abundance("F1", c("126", "127N"), c("KO_1", "WT_1")), ux2Abundance("F2", c("126", "127N"), c("KO_2", "WT_2")))
  reference <- ux2Read(ux2File(c(two, "Abundance: F3: 126, Reference")))
  expect_setequal(unique(reference$data$Batch), c("F1", "F2", "F3"))
  expect_null(reference$tmt_unused_plexes)
  repeated <- ux2Read(ux2File(c(two, "Abundance: F3: 126, KO_1")))
  expect_setequal(unique(repeated$data$Run[repeated$data$Batch == "F3"]), "F3_126_KO_1")
  expect_length(unique(repeated$data$Run), 5L)
})

test_that("audit: the batch sentence says when it cannot be used", {
  result <- ux2Read(ux2File(c(ux2Abundance("F1", c("126", "127N"), c("KO_1", "KO_2")),
    ux2Abundance("F2", c("126", "127N"), c("WT_1", "WT_2")))))
  expect_match(ux2Html(buildProtImportTmtPlexUi(result$tmt_plexes)),
    "part of the default model when it can be separated from your groups", fixed = TRUE)
  design <- data.frame(Run = c("a", "b", "c", "d"), group = c("KO", "KO", "WT", "WT"), batch = c("F1", "F1", "F2", "F2"))
  expect_true(protImportBatchAliased(design))
  expect_match(ux2Html(buildProtImportTmtPlexUi(result$tmt_plexes, TRUE)), "cannot be separated (for example", fixed = TRUE)
  design$batch <- c("F1", "F2", "F1", "F2")
  expect_false(protImportBatchAliased(design))
  expect_false(protImportBatchAliased(NULL))
})

test_that("audit: the Design page is not built again for the table it already shows", {
  built <- 0L
  table <- data.frame(Run = "a")
  tick <- 0L
  # The project has a state owner, as in the app.
  owner <- structure(list(.context = new.env()), class = "DIAStateAdapter")
  register <- registerProtDesignInitialStateSyncObserver
  environment(register) <- list2env(list(getDIAActiveManager = function() owner,
    withDIAStateScope = function(manager, fn) fn(), getDIAReactiveReference = function(x) x()),
    parent = environment(register))
  observer <- register(input = list(), session = NULL,
    initialState = function() list(design_matrix = data.frame(Run = "a")), dataTbl = function() table,
    designMatrix = function(x) built <<- built + 1L, dataClnReactive = function(x) NULL, groups = function(x) NULL,
    factors = function(x) NULL, contrasts = function(x) NULL, removedSamples = function(x) NULL,
    observeFn = function(x) {
      body <- substitute(x)
      where <- parent.frame()
      run <<- function() eval(body, where)
    }, bindEventFn = function(x, ...) x, resetAllTick = function() tick,
    updateSelectizeInputFn = function(...) NULL, updateTextInputFn = function(...) NULL, logInfoFn = function(...) NULL)
  run()
  run()
  expect_identical(built, 1L)
  table <- data.frame(Run = "b")
  run()
  expect_identical(built, 2L)
  tick <- 1L
  run()
  expect_identical(built, 3L)
})

test_that("audit: advice for label-free and rewritten headings", {
  labelFree <- tryCatch(ux2Read(ux2File(c("Abundance: F1: Sample, KO_1", "Abundance: F2: Sample, WT_1"))), error = identity)
  expect_match(conditionMessage(labelFree), "This looks like a label-free table", fixed = TRUE)
  expect_no_match(conditionMessage(labelFree), "give every channel a sample name", fixed = TRUE)
  rewritten <- tryCatch(ux2Read(ux2File(c("Abundance..F1..126..KO_1", "Abundance..F1..127N..WT_1"))), error = identity)
  expect_match(conditionMessage(rewritten), "Import the table as Proteome Discoverer exported it", fixed = TRUE)
})

ux2Card <- function(path, format = NULL) {
  local <- list2env(list())
  suppressWarnings(suppressMessages(runProtImportFormatDetection(path, FALSE, local, logInfo = function(...) NULL,
    logError = function(...) NULL, searchResultsStandard = list(name = basename(path)))))
  arguments <- list(detectedFormat = local$detected_format, formatConfidence = local$format_confidence,
    missing = local$format_missing %||% character())
  if (!is.null(local$format_problem)) arguments$problem <- local$format_problem
  ux2Html(do.call(buildProtImportFormatDetectionUi, arguments))
}
ux2Named <- function(columns, values, name, env = parent.frame()) {
  path <- file.path(withr::local_tempdir(.local_envir = env), name)
  table <- do.call(data.frame, c(stats::setNames(values, columns), check.names = FALSE, stringsAsFactors = FALSE))
  utils::write.table(table, path, sep = "\t", row.names = FALSE, quote = FALSE)
  path
}

test_that("audit: the card is red whenever the import refuses", {
  here <- environment()
  abundance <- function(columns, name) ux2Named(c("Protein FDR Confidence", "Master", "Accession",
    "Exp. q-value", "Sum PEP Score", columns), c(list(c("High", "High"), c("a", "b"), c("P1", "P2"), c(0, 0), c(9, 9)), rep(list(c(1, 2)), length(columns))), name, env = here)
  cases <- list(
    labelFree = abundance(c("Abundance: F1: Sample, KO_1", "Abundance: F2: Sample, WT_1"), "a_Proteins.txt"),
    unread = abundance(c("Abundance: F1: 126, KO_1", "Abundance: F1: 127N"), "b_Proteins.txt"),
    peptides = ux2Named(c("Protein ID", "A Intensity", "B Intensity"), list(c("P1", "P1"), 1:2, 3:4), "combined_protein.tsv"),
    diann = ux2Named(c("Protein.Group", "Stripped.Sequence", "Run", "Precursor.Id", "Q.Value"),
      list("P1", "PEPTIDE", "a", "PEPTIDE2", 0.001), "report.tsv"),
    maxquant = ux2Named(c("Protein IDs", "Majority protein IDs", "Gene names", "intensity.A", "intensity.B"),
      list("P1", "P1", "g", 1, 2), "proteinGroups.txt"))
  for (name in names(cases)) {
    expect_match(ux2Card(cases[[name]]), "alert-danger", fixed = TRUE, label = name)
  }
  expect_match(ux2Card(cases$unread), "1 channel column(s) cannot be read as they are", fixed = TRUE)
  expect_match(ux2Card(cases$peptides), "pasted into one file", fixed = TRUE)
  good <- abundance(c("Abundance: F1: 126, KO_1", "Abundance: F1: 127N, WT_1"), "c_Proteins.txt")
  expect_match(ux2Card(good), "alert-success", fixed = TRUE)
})

test_that("audit: the copies kept for a restore are deleted", {
  dir <- withr::local_tempdir()
  writeLines("x", file.path(dir, "config_file"))
  saveRDS(1, file.path(dir, "fasta_metadata.RDS"))
  for (fail in c(TRUE, FALSE)) {
    before <- list.files(tempdir(), "^kept-import-")
    workflow <- ux2Workflow()
    ux2Fail(workflow, list2env(list(experiment_paths = list(source_dir = dir))), function() if (fail) stop("x") else 1)
    expect_identical(list.files(tempdir(), "^kept-import-"), before)
  }
})

test_that("decimal commas in a tab- or semicolon-separated table are named as the reason", {
  write <- function(separator, mark, description = FALSE) {
    table <- data.frame(Accession = sprintf("P%05d", 1:4))
    if (description) table$Description <- "Protein, mitochondrial"
    for (column in ux2Abundance("F1", c("126", "127N"), c("KO_1", "WT_1"))) {
      table[[column]] <- chartr(".", mark, sprintf("%.2f", c(104.5, 22.25, 7, 8.5)))
    }
    path <- withr::local_tempfile(fileext = ".txt", .local_envir = parent.frame())
    utils::write.table(table, path, sep = separator, row.names = FALSE, quote = FALSE)
    path
  }
  for (separator in c("\t", ";")) {
    # Without other commas in the lines, the commas were taken as the separator and 'Accession' was not found.
    path <- write(separator, ",")
    expect_error(ux2Read(path), "(for example 104,50) and its columns are separated by", fixed = TRUE)
    expect_match(protImportRefusalReason(path, "pd_tmt", readProtImportHeaders(path)), "decimal comma", fixed = TRUE)
    # With commas elsewhere in the lines the columns are found, and the quantities are refused as text, as before.
    expect_error(ux2Read(write(separator, ",", TRUE)), "contains text that is not a number", fixed = TRUE)
    expect_identical(ux2Read(write(separator, "."))$data$Abundance[[1L]], 104.5)
    expect_null(protImportRefusalReason(write(separator, "."), "pd_tmt"))
  }
})

test_that("VAL-1256: the page states why F numbers were not taken as plexes", {
  single <- ux2Read(ux2File(c(ux2Abundance("F1", "126", "KO_1"), ux2Abundance("F2", "127N", "WT_1"))))
  expect_match(ux2Html(buildProtImportUnusedPlexUi(single$tmt_unused_plexes)),
    "but none of them covers two or more channels", fixed = TRUE)
  mixed <- ux2Read(ux2File(c(ux2Abundance("F1", c("126", "127N"), c("KO_1", "WT_1")), ux2Abundance("F2", "126", "KO_2"),
    "Abundance.128N_WT_2")))
  expect_false("Batch" %in% names(mixed$data))
  expect_match(ux2Html(buildProtImportUnusedPlexUi(mixed$tmt_unused_plexes)),
    "but some channel columns carry none", fixed = TRUE)
})

test_that("re-audit: the question is asked when only some F numbers repeat", {
  channels <- c("126", "127N")
  a <- c("K1", "W1")
  plex <- function(f, names = a, channel = channels) ux2Abundance(f, channel, names)
  cases <- list(
    "two fractions of one plex and another plex" = c(plex("F1"), plex("F2"), plex("F3", c("K2", "W2"))),
    "one extra channel in F1" = c(plex("F1", c(a, "X"), c(channels, "128N")), plex("F2")),
    "a column without an F number" = c(plex("F1"), plex("F2"), "Abundance.131N_Y"))
  for (name in names(cases)) {
    path <- ux2File(cases[[name]])
    seen <- inspectPdTmtChannels(path)
    expect_identical(seen$repeated_plexes, c("F1", "F2"), info = name)
    expect_error(ux2Read(path), class = "prot_import_tmt_repeated_names", label = name)
    result <- suppressMessages(importProteomeDiscovererTMTData(path, repeated_plexes = "different_samples"))
    expect_length(unique(result$data$Run), length(cases[[name]]))
  }
  # A pool in real plexes is not asked about.
  expect_null(inspectPdTmtChannels(ux2File(c(plex("F1", c("Pool", "K1")), plex("F2", c("Pool", "K2"))))))
  # "Keep" beside an unnamed column without an F number reads the file.
  path <- ux2File(c(plex("F1"), plex("F2"), "Abundance: 131N"))
  kept <- suppressWarnings(suppressMessages(importProteomeDiscovererTMTData(path, unread_channels = "keep_unnamed",
    repeated_plexes = "different_samples")))
  expect_length(unique(kept$data$Run), 5L)
  expect_false("Batch" %in% names(kept$data))
})

test_that("re-audit: the nits of the TMT messages", {
  result <- ux2Read(ux2File(c(ux2Abundance("F1", c("126", "127N"), c("K1", "W1")), ux2Abundance("F2", "126", "K2"))))
  html <- ux2Html(buildProtImportTmtPlexUi(result$tmt_plexes))
  expect_match(html, "(1 channel):", fixed = TRUE)
  expect_no_match(html, "only one channel", fixed = TRUE)
  path <- withr::local_tempfile(fileext = ".txt")
  writeLines(c("Description\tAbundance: F1: 126, K1", "a\t104,50"), path)
  expect_match(pdTmtDecimalCommaText(path), "written with a decimal comma", fixed = TRUE)
  expect_match(pdTmtDecimalCommaText(path), "also has no 'Accession'", fixed = TRUE)
  dir <- withr::local_tempdir()
  file.copy(ux2File(c("Abundance: F1: 126", "Abundance: F1: 127N")), file.path(dir, "plate.csv"))
  zip <- withr::local_tempfile(fileext = ".zip")
  withr::with_dir(dir, utils::zip(zip, "plate.csv", flags = "-q"))
  message <- conditionMessage(tryCatch(ux2Read(zip), error = identity))
  expect_match(message, "plate.csv", fixed = TRUE)
  expect_no_match(message, "In index", fixed = TRUE)
})

test_that("re-audit: the Design page is left as it is while the organism window is open", {
  built <- 0L
  table <- "first"
  window <- FALSE
  owner <- structure(list(.context = new.env()), class = "DIAStateAdapter")
  register <- registerProtDesignInitialStateSyncObserver
  environment(register) <- list2env(list(getDIAActiveManager = function() owner,
    withDIAStateScope = function(manager, fn) fn(), getDIAReactiveReference = function(x) x()),
    parent = environment(register))
  session <- list(userData = list2env(list(prot_organism_window = function() window)))
  register(input = list(), session = session, initialState = function() list(design_matrix = data.frame(Run = "a")),
    dataTbl = function() table, designMatrix = function(x) built <<- built + 1L, dataClnReactive = function(x) NULL,
    groups = function(x) NULL, factors = function(x) NULL, contrasts = function(x) NULL,
    removedSamples = function(x) NULL, observeFn = function(x) {
      body <- substitute(x)
      where <- parent.frame()
      run <<- function() eval(body, where)
    }, bindEventFn = function(x, ...) x, updateSelectizeInputFn = function(...) NULL,
    updateTextInputFn = function(...) NULL, logInfoFn = function(...) NULL)
  run()
  table <- "new"
  window <- TRUE
  run()
  expect_identical(built, 1L)
  # Cancel: the first table again, and nothing is built.
  table <- "first"
  window <- FALSE
  run()
  expect_identical(built, 1L)
  # Confirm: the new table is built.
  table <- "new"
  run()
  expect_identical(built, 2L)
})

test_that("merge: the duplicate refusal names every collision as the headings say it, in plain advice", {
  headings <- c("Abundance: F1: 126, K1", "Abundance: F2: 126, K1")
  path <- tempfile("same-channel-", fileext = ".txt")
  writeLines(c(paste(c("Accession", headings), collapse = "\t"), "P1\t1\t2"), path)
  message <- conditionMessage(tryCatch(importProteomeDiscovererTMTData(path, repeated_plexes = "different_samples"),
    error = identity))
  expect_identical(message, paste0("Two or more columns have the same channel and sample name: 126, K1 (F1, F2). ",
    "If they are the same sample measured several times, combine them in Proteome Discoverer and export the table ",
    "again. If they are different samples, give them different names there."))

  # Without F numbers nothing is put in brackets; a column without one beside an F number is said.
  expect_match(pdTmtDuplicateText(c("Abundance: 126, K1", "Abundance.126_K1"), rep("126_K1", 2L), rep(NA, 2L)),
    "sample name: 126, K1. If they are", fixed = TRUE)
  expect_match(pdTmtDuplicateText(c("Abundance: F1: 126, K1", "Abundance.126_K1"), rep("126_K1", 2L), c("F1", NA)),
    "126, K1 (F1, a column without an F number). ", fixed = TRUE)

  # A long list is cut after five, with the number that is not listed.
  channels <- c("126", "127N", "127C", "128N", "128C", "129N", "129C")
  many <- sprintf("Abundance: F%d: %s, S", rep(1:2, each = 7L), rep(channels, 2L))
  expect_match(pdTmtDuplicateText(many, rep(paste0(channels, "_S"), 2L), rep(c("F1", "F2"), each = 7L)),
    "128C, S (F1, F2); and 2 more. If they are", fixed = TRUE)
})
