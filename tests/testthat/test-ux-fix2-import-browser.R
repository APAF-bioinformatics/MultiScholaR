# UX review round two, proteomics import repairs, in the real app (G1-08, G1-09, G1-31, G2-08, G2-15, G3-11, G3-40).
# Made-up files. Lines that start "UX2|" are what the page and the files on disk said, for the report.

ux2Say <- function(...) cat("UX2|", sprintf(...), "\n", sep = "")

ux2Text <- function(driver, id) {
  value <- driver$get_js(sprintf("(document.getElementById('%s') || {}).innerText || ''", id))
  gsub("[[:space:]]+", " ", paste(value, collapse = " "))
}

# The TMT fixture's ten channels as two plexes; in plex F2 every other protein is three times as high.
ux2TwoPlexTable <- function() {
  table <- utils::read.delim(testthat::test_path("..", "testdata", "e2e", "prot_tmt_pd", "pd_tmt_peptides.tsv"),
    check.names = FALSE)
  columns <- grep("^Abundance: ", names(table))
  second <- columns[c(4, 5, 8, 9, 10)]
  for (column in second) {
    odd <- seq(1, nrow(table), by = 2)
    table[[column]][odd] <- table[[column]][odd] * 3
  }
  names(table)[second] <- sub("^Abundance: F1: [^,]+", "", names(table)[second])
  names(table)[second] <- paste0("Abundance: F2: ", c("126", "127N", "127C", "128N", "128C"), names(table)[second])
  path <- tempfile("two-plex-", fileext = ".txt")
  utils::write.table(table, path, sep = "\t", row.names = FALSE, quote = FALSE)
  path
}

ux2Import <- function(driver, search, format = "auto", fasta) {
  id <- function(x) e2e_input_id("proteomics", "import", x)
  # The first page of a new project may not be bound yet.
  e2e_wait_for_js(driver, sprintf("document.querySelector('#%s.shiny-bound-input') !== null",
    id("search_results_standard")), timeout = 120000L)
  e2e_upload_file(driver, id("search_results_standard"), search)
  e2e_upload_file(driver, id("fasta_file_standard"), fasta)
  e2e_set_input(driver, id("format_override"), format)
  e2e_wait_for_idle(driver, timeout = 60000L)
}

ux2Press <- function(driver) {
  e2e_click_process_import(driver, "proteomics")
  e2e_wait_for_idle(driver, timeout = 120000L)
  Sys.sleep(2)
  e2e_wait_for_idle(driver, timeout = 120000L)
}

# G1-07: with an analysis in the project, "Process" first asks whether to start again. Nothing is removed until the
# new file is imported, so the cases below go on to the importer's own window or message.
ux2Restart <- function(driver) {
  if (grepl("Import and start again", ux2Text(driver, "shiny-modal"), fixed = TRUE)) ux2Answer(driver, "reimport_confirm")
}

# The app as a user starts it. The shared e2e driver switches the RUV design panel off, and with it the pre-selection of
# the batch in the model; the two TMT runs must see the page's real defaults.
ux2DefaultDriver <- function(case_id) {
  project <- normalizePath(testthat::test_path("..", ".."))
  launch <- local({
    app_project_dir <- project
    function() {
      setwd(app_project_dir)
      options(multischolar.test_mode = TRUE)
      pkgload::load_all(export_all = FALSE, helpers = FALSE, attach_testthat = FALSE)
      run_app(test_mode = TRUE)
    }
  })
  shinytest2::AppDriver$new(launch, name = case_id, seed = 20260428L, timeout = 60000L, load_timeout = 180000L,
    width = 1440L, height = 1100L)
}

ux2Start <- function(case_id, omic = "proteomics", env = parent.frame(), defaults = FALSE) {
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  driver <- if (defaults) ux2DefaultDriver(case_id) else e2e_new_app_driver(case_id = case_id,
    launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver), envir = env)
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, timeout = 60000L)
  e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
  list(driver = driver, root = root, case_id = case_id)
}

ux2DaTables <- function(root) {
  files <- list.files(root, pattern = "\\.(tsv|csv|tab)$", recursive = TRUE, full.names = TRUE)
  files <- sort(files[grepl("de_|da_|differential", basename(files), ignore.case = TRUE)])
  out <- list()
  for (file in files) {
    table <- tryCatch(utils::read.delim(file, check.names = FALSE), error = function(e) NULL)
    q <- grep("^(fdr_qvalue|q\\.mod|adj\\.P\\.Val|fdr_value)", names(table), value = TRUE)
    if (!length(q) || !nrow(table)) next
    values <- table[vapply(table, is.double, logical(1))]
    values <- values[do.call(order, unname(values)), , drop = FALSE]
    rownames(values) <- NULL
    out[[basename(file)]] <- list(rows = nrow(table), significant = sum(table[[q[[1L]]]] < 0.05, na.rm = TRUE),
      hash = rlang::hash(lapply(values, signif, 8)))
  }
  out
}

ux2Answer <- function(driver, button) {
  e2e_click_input_id(driver, e2e_input_id("proteomics", "import", button), timeout = 60000L)
  e2e_wait_for_idle(driver, timeout = 120000L)
  Sys.sleep(2)
  e2e_wait_for_idle(driver, timeout = 120000L)
}

# Import, design, quality control, normalisation and differential analysis with the page's defaults.
ux2Analyse <- function(case_id, table, empty_batch, env = parent.frame()) {
  lane <- read_e2e_manifest()$prot_tmt
  fasta <- normalizePath(testthat::test_path("..", "testdata", "e2e", "prot_tmt_pd", "proteins.fasta"))
  session <- ux2Start(case_id, env = env, defaults = TRUE)
  driver <- session$driver
  paths <- e2e_proteomics_project_paths(session$root, case_id)
  guiEntryInstallUniprotCache(paths)
  ux2Import(driver, table, "auto", fasta)
  ux2Say("%s card: %s", case_id, ux2Text(driver, e2e_input_id("proteomics", "import", "format_detection")))
  ux2Say("%s options: %s", case_id, ux2Text(driver, e2e_input_id("proteomics", "import", "format_specific_options")))
  ux2Press(driver)
  e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
  ux2Say("%s summary: %s", case_id, ux2Text(driver, e2e_input_id("proteomics", "import", "data_summary")))

  builder <- function(x) e2e_input_id("proteomics", "design", paste0("builder-", x))
  if (empty_batch) {
    e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
    e2e_wait_for_selector(driver, "prot-tab-design", timeout = 60000L)
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = 60000L)
    runs <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = 60000L)
    e2e_set_selectize_values(driver, builder("selected_runs"), runs, timeout = 60000L)
    e2e_set_input_and_idle(driver, builder("batch_value"), "", timeout = 60000L)
    e2e_click_input_id(driver, builder("assign_batch"), timeout = 60000L)
    e2e_wait_for_idle(driver, timeout = 60000L)
  }
  e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
  e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
  design <- utils::read.delim(file.path(paths$source_dir, "design_matrix.tab"), check.names = FALSE)
  ux2Say("%s design_matrix.tab batch: %s", case_id, paste(design$Run, design$batch %||% "", sep = "=", collapse = ", "))

  e2e_wait_for_step_status(driver, "proteomics", "quality_control", "pending", timeout = 120000L)
  e2e_run_prot_protein_qc(driver, timeout = 120000L)
  e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 120000L)
  e2e_switch_workflow_tab(driver, "proteomics", "normalization")
  e2e_wait_for_selector(driver, "prot-tab-normalization", timeout = 60000L)
  e2e_wait_for_idle(driver, timeout = 60000L)
  ux2Say("%s default ruv option: %s", case_id,
    paste(driver$get_value(input = e2e_input_id("proteomics", "norm", "ruv_mode")), collapse = ","))
  ux2Say("%s ruv design selected before the run: %s", case_id,
    paste(driver$get_value(input = e2e_input_id("proteomics", "norm", "ruv_design")), collapse = ","))
  ux2Say("%s ruv default note: %s", case_id, paste(driver$get_js(sprintf("(document.getElementById('%s') || {}).textContent || ''",
    e2e_input_id("proteomics", "norm", "ruv_default_note"))), collapse = " "))
  e2e_click_testid(driver, "prot-norm-run", timeout = 120000L)
  e2e_wait_for_idle(driver, timeout = 240000L)
  e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "norm", "norm_qc_tabs"), "Correlation Filtering",
    timeout = 240000L)
  e2e_click_input_id(driver, e2e_input_id("proteomics", "norm", "skip_correlation_filter"), timeout = 240000L)
  e2e_click_norm_export(driver, "proteomics")
  e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 240000L)
  e2e_run_prot_da(driver, timeout = 240000L)
  e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 240000L)
  written <- list.files(session$root, pattern = "[.](txt|json|md|tsv|tab|log)$", recursive = TRUE, full.names = TRUE)
  written <- written[file.size(written) < 2e6]
  for (file in written) {
    lines <- grep("[+] *batch|batch_in_model", readLines(file, warn = FALSE), value = TRUE)
    if (length(lines)) ux2Say("%s model term in %s: %s", case_id, basename(file), substr(trimws(lines[[1L]]), 1L, 200L))
  }
  for (entry in names(tables <- ux2DaTables(session$root))) {
    ux2Say("%s DA %s rows=%d significant=%d hash=%s", case_id, entry, tables[[entry]]$rows,
      tables[[entry]]$significant, tables[[entry]]$hash)
  }
  c(session, list(paths = paths, fasta = fasta, design = design, tables = tables))
}

test_that("G1-08 and G2-08 in the app: two plexes, then imports that fail leave the finished analysis", {
  skip_if_no_e2e_browser()
  table <- ux2TwoPlexTable()
  run <- ux2Analyse("ux2-keep", table, empty_batch = FALSE)
  driver <- run$driver
  expect_setequal(run$design$batch, c("F1", "F2"))
  status <- e2e_input_id("proteomics", "import", "import_status")
  summary <- e2e_input_id("proteomics", "import", "data_summary")
  expect_match(ux2Text(driver, summary), "This file holds 2 TMT plexes (F1, F2)", fixed = TRUE)

  files <- list.files(run$paths$source_dir, recursive = FALSE, full.names = TRUE)
  files <- files[!dir.exists(files) & !grepl("log", basename(files), ignore.case = TRUE)]
  before <- tools::md5sum(files)
  # Read on its own tab: the text of a hidden page is laid out differently.
  e2e_switch_workflow_tab(driver, "proteomics", "setup_import")
  e2e_wait_for_idle(driver, timeout = 60000L)
  summary_before <- ux2Text(driver, summary)
  steps <- c("setup_import", "design_matrix", "quality_control", "normalization", "differential_expression")
  statuses <- function() vapply(steps, function(step) {
    e2e_wait_for_idle(driver, timeout = 60000L)
    tryCatch({
      e2e_wait_for_step_status(driver, "proteomics", step, "complete", timeout = 5000L)
      "complete"
    }, error = function(e) "not complete")
  }, character(1))

  text_file <- function(lines, ext = ".txt") {
    path <- tempfile("wrong-", fileext = ext)
    writeLines(lines, path)
    path
  }
  wrong <- list(
    peptide = list(file = text_file(c("Protein ID\tS1 Intensity\tS2 Intensity", "P1\t1\t2", "P1\t3\t4"), ".tsv"),
      format = "fragpipe", expect = "Your current analysis is unchanged."),
    channel = list(file = text_file(c("Accession\tAbundance: F1: 126, A\tAbundance: F1: 129-X, B", "P1\t1\t2")),
      format = "pd_tmt", expect = "Cancelled: 1 channel column(s) cannot be read as they are."),
    text = list(file = text_file(c("just some text", "and more")), format = "pd_tmt",
      expect = "The new file was not imported"))
  for (name in names(wrong)) {
    e2e_switch_workflow_tab(driver, "proteomics", "setup_import")
    ux2Import(driver, wrong[[name]]$file, wrong[[name]]$format, run$fasta)
    ux2Say("after DA, %s card: %s", name, ux2Text(driver, e2e_input_id("proteomics", "import", "format_detection")))
    ux2Press(driver)
    ux2Restart(driver)
    if (name == "channel") {
      ux2Say("after DA, channel question: %s", ux2Text(driver, "shiny-modal"))
      ux2Answer(driver, "tmt_cancel_channels")
    }
    shown <- ux2Text(driver, status)
    ux2Say("after DA, %s status: %s", name, shown)
    expect_false(grepl("Data imported successfully", shown, fixed = TRUE))
    expect_match(shown, wrong[[name]]$expect, fixed = TRUE)
    # A file of another type is refused by the project's rule before it is read (that message is not new here).
    if (name != "peptide") expect_match(shown, "Your earlier import is unchanged.", fixed = TRUE)
    after <- statuses()
    ux2Say("after DA, %s steps: %s", name, paste(steps, after, sep = "=", collapse = ", "))
    expect_identical(unname(after), rep("complete", length(steps)))
    expect_identical(ux2Text(driver, summary), summary_before)
    expect_identical(tools::md5sum(files), before)
  }
  e2e_set_input(driver, e2e_input_id("proteomics", "import", "taxon_id"), -1)
  e2e_wait_for_idle(driver, timeout = 60000L)
  # The button is off and its reason names the number, so nothing can be pressed.
  button <- e2e_input_id("proteomics", "import", "process_data")
  expect_true(driver$get_js(sprintf("document.getElementById('%s').disabled", button)))
  why <- driver$get_js(sprintf("document.querySelector('[data-omic-why=\\'%s\\']').innerText", button))
  ux2Say("taxon -1 reason: %s", why)
  expect_match(why, "Taxonomy ID -1 is not an NCBI taxonomy number", fixed = TRUE)
  e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
  e2e_wait_for_idle(driver, timeout = 60000L)
  page <- ux2Text(driver, "shiny-tab-proteomics")
  expect_false(grepl("Please complete the 'Import' step first", page, fixed = TRUE))
  # The analysis still runs on the kept data.
  e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
  e2e_click_da_run(driver, "proteomics")
  e2e_wait_for_idle(driver, timeout = 240000L)
  again <- ux2DaTables(run$root)
  expect_identical(again, run$tables)

  e2e_switch_workflow_tab(driver, "proteomics", "enrichment_analysis")
  e2e_wait_for_idle(driver, timeout = 60000L)
  tryCatch({
    enrich <- driver$get_js("(Array.from(document.querySelectorAll('input[id$=organism_taxid]'))[0] || {}).id")
    e2e_set_input_and_idle(driver, enrich, "999999", timeout = 60000L)
    ux2Say("enrichment page: %s", ux2Text(driver, sub("organism_taxid$", "analysis_method_display", enrich)))
    ux2Say("enrichment taxon column: %s", gsub("[[:space:]]+", " ", driver$get_js(sprintf(
      "document.getElementById('%s').closest('.col-sm-3').innerText", enrich))))
  }, error = function(e) ux2Say("enrichment page not read: %s", conditionMessage(e)))
})

test_that("G1-08 in the app: an emptied batch is out of the model", {
  skip_if_no_e2e_browser()
  run <- ux2Analyse("ux2-empty", ux2TwoPlexTable(), empty_batch = TRUE)
  expect_true(all(is.na(run$design$batch) | !nzchar(run$design$batch)))
})

test_that("G1-31 and G3-11 in the app: MaxQuant without LFQ columns", {
  skip_if_no_e2e_browser()
  fixture <- testthat::test_path("..", "testdata", "e2e", "prot_lfq_maxquant")
  table <- utils::read.delim(file.path(fixture, "proteinGroups.txt"), check.names = FALSE)
  names(table) <- sub("^LFQ\\.intensity\\.", "Intensity.", names(table))
  dir <- tempfile("mq-")
  dir.create(dir)
  utils::write.table(table, file.path(dir, "proteinGroups.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
  session <- ux2Start("ux2-mq")
  driver <- session$driver
  guiEntryInstallUniprotCache(e2e_proteomics_project_paths(session$root, session$case_id))
  ux2Import(driver, file.path(dir, "proteinGroups.txt"), "auto", normalizePath(file.path(fixture, "proteins.fasta")))
  card <- ux2Text(driver, e2e_input_id("proteomics", "import", "format_detection"))
  ux2Say("maxquant card: %s", card)
  expect_match(card, "This file looks like a MaxQuant proteinGroups table", fixed = TRUE)
  ux2Press(driver)
  summary <- ux2Text(driver, e2e_input_id("proteomics", "import", "data_summary"))
  ux2Say("maxquant summary: %s", summary)
  expect_match(summary, "Your file has no LFQ intensity columns", fixed = TRUE)
})

test_that("G3-11 in the app: the count table card", {
  skip_if_no_e2e_browser()
  session <- ux2Start("ux2-trx", omic = "transcriptomics")
  driver <- session$driver
  file_input <- driver$get_js(
    "(Array.from(document.querySelectorAll('input[type=file][id^=transcriptomics]'))[0] || {}).id")
  e2e_upload_file(driver, file_input,
    normalizePath(testthat::test_path("..", "testdata", "e2e", "trx_screen", "counts.tsv")))
  e2e_wait_for_idle(driver, timeout = 60000L)
  Sys.sleep(2)
  card <- ux2Text(driver, sub("[^-]*$", "format_detection_status", file_input))
  ux2Say("count table card: %s", card)
  expect_match(card, "Read as:", fixed = TRUE)
})

test_that("round 2 in the app: channels that cannot be read are asked about, and nothing is left out without the answer", {
  skip_if_no_e2e_browser()
  table <- utils::read.delim(ux2TwoPlexTable(), check.names = FALSE)
  columns <- grep("^Abundance: ", names(table))
  names(table)[columns[[2L]]] <- sub(",.*$", "", names(table)[columns[[2L]]])
  names(table)[columns[[7L]]] <- "Abundance: F2: 129-X, odd"
  path <- tempfile("unnamed-", fileext = ".txt")
  utils::write.table(table, path, sep = "\t", row.names = FALSE, quote = FALSE)
  fasta <- normalizePath(testthat::test_path("..", "testdata", "e2e", "prot_tmt_pd", "proteins.fasta"))
  session <- ux2Start("ux2-ask")
  driver <- session$driver
  guiEntryInstallUniprotCache(e2e_proteomics_project_paths(session$root, session$case_id))
  status <- e2e_input_id("proteomics", "import", "import_status")
  summary <- e2e_input_id("proteomics", "import", "data_summary")

  ux2Import(driver, path, "auto", fasta)
  ux2Press(driver)
  question <- ux2Text(driver, "shiny-modal")
  ux2Say("question: %s", question)
  expect_match(question, "2 channel column(s) cannot be read as they are", fixed = TRUE)
  expect_match(question, "no sample name; values in 386 of 400 rows", fixed = TRUE)
  expect_match(question, "Keep 1 unnamed channel under its channel name, without the other 1", fixed = TRUE)
  expect_match(question, "Import without these channels", fixed = TRUE)
  ux2Answer(driver, "tmt_cancel_channels")
  ux2Say("after Cancel: %s", ux2Text(driver, status))
  expect_match(ux2Text(driver, status), "Nothing was imported.", fixed = TRUE)
  expect_identical(ux2Text(driver, summary), "")

  ux2Press(driver)
  ux2Answer(driver, "tmt_drop_channels")
  e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
  ux2Say("after Import without: %s", ux2Text(driver, summary))
  expect_match(ux2Text(driver, summary), "Number of runs: 8", fixed = TRUE)
  expect_match(ux2Text(driver, summary), "Left out of this import, as you chose: 2 channel column(s).", fixed = TRUE)

  ux2Press(driver)
  ux2Answer(driver, "tmt_keep_channels")
  ux2Say("after Keep: %s", ux2Text(driver, summary))
  expect_match(ux2Text(driver, summary), "Number of runs: 9", fixed = TRUE)
  expect_match(ux2Text(driver, summary), "Kept under the channel name, because there was no sample name", fixed = TRUE)
})

ux2Fasta <- function() normalizePath(testthat::test_path("..", "testdata", "e2e", "prot_tmt_pd", "proteins.fasta"))
ux2Write <- function(table, pattern) {
  path <- tempfile(pattern, fileext = ".txt")
  utils::write.table(table, path, sep = "\t", row.names = FALSE, quote = FALSE)
  path
}

test_that("audit in the app: repeated plexes are asked about; a late failure keeps the unsaved Design page", {
  skip_if_no_e2e_browser()
  table <- utils::read.delim(ux2TwoPlexTable(), check.names = FALSE)
  columns <- grep("^Abundance: ", names(table))
  same <- table
  names(same)[columns] <- sprintf("Abundance: F%d: %s, Sample %d", rep(1:2, each = 5L),
    rep(c("126", "127N", "127C", "128N", "128C"), 2L), rep(1:5, 2L))
  session <- ux2Start("ux2-repeats")
  driver <- session$driver
  paths <- e2e_proteomics_project_paths(session$root, session$case_id)
  guiEntryInstallUniprotCache(paths)
  status <- e2e_input_id("proteomics", "import", "import_status")
  summary <- e2e_input_id("proteomics", "import", "data_summary")

  ux2Import(driver, ux2Write(same, "same-names-"), "auto", ux2Fasta())
  ux2Press(driver)
  question <- ux2Text(driver, "shiny-modal")
  ux2Say("repeats question: %s", question)
  expect_match(question, "F1, F2 hold the same channels with the same sample names", fixed = TRUE)
  ux2Answer(driver, "tmt_repeats_same")
  ux2Say("after The same samples: %s", ux2Text(driver, status))
  expect_match(ux2Text(driver, status), "Combine them in Proteome Discoverer", fixed = TRUE)
  expect_identical(ux2Text(driver, summary), "")
  ux2Press(driver)
  ux2Answer(driver, "tmt_repeats_different")
  e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
  ux2Say("after Different samples: %s", ux2Text(driver, summary))
  expect_match(ux2Text(driver, summary), "Number of runs: 10", fixed = TRUE)

  builder <- function(x) e2e_input_id("proteomics", "design", paste0("builder-", x))
  page <- function() paste(driver$get_js("document.body.textContent"), collapse = " ")
  e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
  e2e_wait_for_selector(driver, "prot-tab-design", timeout = 60000L)
  e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = 60000L)
  runs <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = 60000L)
  e2e_set_selectize_values(driver, builder("selected_runs"), runs[[1L]], timeout = 60000L)
  e2e_set_input_and_idle(driver, builder("batch_value"), "ZZBATCH", timeout = 60000L)
  e2e_click_input_id(driver, builder("assign_batch"), timeout = 60000L)
  e2e_wait_for_idle(driver, timeout = 60000L)
  # The table's rows are fetched after the app is idle.
  e2e_wait_for_js(driver, sprintf("document.querySelectorAll('#%s tbody tr td').length > 1", builder("data_table")),
    timeout = 60000L)
  expect_match(page(), "ZZBATCH", fixed = TRUE)
  listed <- function() sort(list.files(paths$source_dir, all.files = TRUE, no.. = TRUE))
  before <- listed()

  e2e_switch_workflow_tab(driver, "proteomics", "setup_import")
  # A settings file that stops the import after the new table has been read.
  bad <- file.path(tempdir(), "bad.ini")
  writeLines(c("[globalParameters]", "number_of_cpus = several"), bad)
  ux2Import(driver, ux2Write(table, "second-"), "auto", ux2Fasta())
  e2e_upload_file(driver, e2e_input_id("proteomics", "import", "config_file_standard"), bad)
  ux2Press(driver)
  ux2Say("late failure status: %s", ux2Text(driver, status))
  expect_match(ux2Text(driver, status), "Your earlier import is unchanged.", fixed = TRUE)
  ux2Say("source folder before: %s", paste(before, collapse = ", "))
  ux2Say("source folder after: %s", paste(listed(), collapse = ", "))
  e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
  e2e_wait_for_idle(driver, timeout = 60000L)
  expect_match(page(), "ZZBATCH", fixed = TRUE)
  expect_identical(listed(), before)
})

test_that("audit in the app: plexes that coincide with the groups are said on the import page", {
  skip_if_no_e2e_browser()
  table <- utils::read.delim(ux2TwoPlexTable(), check.names = FALSE)
  columns <- grep("^Abundance: ", names(table))
  name <- sub("^Abundance: F[12]: [^,]+, ", "", names(table)[columns])
  names(table)[columns] <- sprintf("Abundance: F%d: %s, %s", ifelse(grepl("^WT", name), 1L, 2L),
    c("126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131N"), name)
  session <- ux2Start("ux2-coincide")
  driver <- session$driver
  guiEntryInstallUniprotCache(e2e_proteomics_project_paths(session$root, session$case_id))
  summary <- e2e_input_id("proteomics", "import", "data_summary")
  ux2Import(driver, ux2Write(table, "coincide-"), "auto", ux2Fasta())
  ux2Press(driver)
  e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
  expect_no_match(ux2Text(driver, summary), "cannot be separated (for example", fixed = TRUE)
  e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
  e2e_wait_for_selector(driver, "prot-tab-design", timeout = 60000L)
  e2e_complete_prot_design_from_manifest(driver, read_e2e_manifest()$prot_tmt, timeout = 120000L)
  e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
  e2e_switch_workflow_tab(driver, "proteomics", "setup_import")
  e2e_wait_for_idle(driver, timeout = 60000L)
  ux2Say("coincide summary: %s", ux2Text(driver, summary))
  expect_match(ux2Text(driver, summary), "cannot be separated (for example", fixed = TRUE)
})

test_that("decimal commas in the app: the card and the refusal give the reason", {
  skip_if_no_e2e_browser()
  table <- utils::read.delim(ux2TwoPlexTable(), check.names = FALSE, colClasses = "character")
  table <- table[grep("^(Accession|Master[.]Protein[.]Accessions)$|^Abundance: ", names(table))]
  names(table)[[1L]] <- "Accession"
  table[-1L] <- lapply(table[-1L], function(x) chartr(".", ",", sprintf("%.2f", as.numeric(x))))
  session <- ux2Start("ux2-comma")
  driver <- session$driver
  ux2Import(driver, ux2Write(table, "comma-"), "auto", ux2Fasta())
  # The card is drawn after the upload: wait for it, do not read it the moment the app first says it is idle.
  tryCatch(e2e_wait_for_js(driver, sprintf("document.getElementById('%s').innerText.trim().length > 0",
    e2e_input_id("proteomics", "import", "format_detection")), timeout = 60000L), error = function(e) NULL)
  card <- ux2Text(driver, e2e_input_id("proteomics", "import", "format_detection"))
  ux2Say("comma card: %s", card)
  expect_match(card, "written with a decimal comma", fixed = TRUE)
  ux2Press(driver)
  shown <- ux2Text(driver, e2e_input_id("proteomics", "import", "import_status"))
  ux2Say("comma status: %s", shown)
  expect_match(shown, "decimal point", fixed = TRUE)
  expect_no_match(shown, "Required column", fixed = TRUE)
})

test_that("VAL-1256 in the app: a plex with a single channel keeps its batch through to the model", {
  skip_if_no_e2e_browser()
  table <- utils::read.delim(ux2TwoPlexTable(), check.names = FALSE)
  last <- utils::tail(grep("^Abundance: F2: ", names(table)), 1L)
  names(table)[[last]] <- sub("F2:", "F3:", names(table)[[last]], fixed = TRUE)
  path <- ux2Write(table, "single-plex-")
  run <- ux2Analyse("ux2-single", path, empty_batch = FALSE)
  expect_setequal(run$design$batch, c("F1", "F2", "F3"))
  expect_identical(sum(run$design$batch == "F3"), 1L)
  shown <- paste(run$driver$get_js("document.body.textContent"), collapse = " ")
  found <- regmatches(shown, gregexpr(".{0,80}[+] ?batch.{0,40}", shown))[[1L]]
  ux2Say("ux2-single model on the page: %s", paste(utils::head(found, 3L), collapse = " / "))
  # The same table with the batch emptied gives another result table: the batch reached the model.
  without <- ux2Analyse("ux2-single-nobatch", path, empty_batch = TRUE)
  expect_false(identical(run$tables, without$tables))
})

test_that("re-audit in the app: unsaved Design entries last as long as the table they were made for", {
  skip_if_no_e2e_browser()
  first <- ux2TwoPlexTable()
  variant <- function(change) {
    table <- change(utils::read.delim(first, check.names = FALSE))
    path <- tempfile("variant-", fileext = ".txt")
    utils::write.table(table, path, sep = "\t", row.names = FALSE, quote = FALSE)
    path
  }
  other_values <- variant(function(table) {
    column <- grep("^Abundance: ", names(table))[[1L]]
    table[[column]] <- table[[column]] * 2
    table
  })
  other_names <- variant(function(table) {
    columns <- grep("^Abundance: ", names(table))
    names(table)[columns] <- paste0(names(table)[columns], "x")
    table
  })
  lane <- read_e2e_manifest()$prot_tmt
  session <- ux2Start("ux2-organism")
  driver <- session$driver
  paths <- e2e_proteomics_project_paths(session$root, session$case_id)
  guiEntryInstallUniprotCache(paths)
  id <- function(x) e2e_input_id("proteomics", "import", x)
  builder <- function(x) e2e_input_id("proteomics", "design", paste0("builder-", x))
  designTable <- function(at) {
    e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
    e2e_wait_for_idle(driver, timeout = 60000L)
    Sys.sleep(3)
    e2e_wait_for_idle(driver, timeout = 60000L)
    text <- ux2Text(driver, builder("data_table"))
    ux2Say("Design table %s: %s", at, substr(text, 1L, 400L))
    text
  }
  assign <- function(value) {
    e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
    e2e_wait_for_selector(driver, "prot-tab-design", timeout = 60000L)
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = 60000L)
    runs <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = 60000L)
    e2e_set_selectize_values(driver, builder("selected_runs"), runs[[1L]], timeout = 60000L)
    e2e_set_input_and_idle(driver, builder("batch_value"), value, timeout = 60000L)
    e2e_click_input_id(driver, builder("assign_batch"), timeout = 60000L)
    e2e_wait_for_idle(driver, timeout = 60000L)
    expect_match(designTable(paste("after assigning", value)), value, fixed = TRUE)
  }
  importWithWindow <- function(file, answer) {
    e2e_switch_workflow_tab(driver, "proteomics", "setup_import")
    ux2Import(driver, file, "auto", ux2Fasta())
    e2e_set_input(driver, id("mixed_species_fasta"), TRUE)
    ux2Press(driver)
    ux2Restart(driver)
    expect_match(ux2Text(driver, "shiny-modal"), "rganism", fixed = TRUE)
    ux2Answer(driver, answer)
  }
  saved <- function() {
    e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
    e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
    e2e_wait_for_idle(driver, timeout = 60000L)
    design <- utils::read.delim(file.path(paths$source_dir, "design_matrix.tab"), check.names = FALSE)
    ux2Say("saved batch: %s", paste(design$Run, design$batch, sep = "=", collapse = ", "))
    design
  }

  ux2Import(driver, first, "auto", ux2Fasta())
  ux2Press(driver)
  e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)

  # Exactly the same table with the same settings: the entries still fit, stay, and are what a save writes.
  assign("ZZBATCH")
  importWithWindow(first, "cancel_organism")
  expect_match(designTable("same table, Cancel"), "ZZBATCH", fixed = TRUE)
  importWithWindow(first, "confirm_organism")
  expect_match(designTable("same table, confirmed"), "ZZBATCH", fixed = TRUE)
  expect_true("ZZBATCH" %in% saved()$batch)

  # The same sample names with other values: Cancel keeps the unsaved entry, a confirmed import clears it.
  assign("ZZSECOND")
  importWithWindow(other_values, "cancel_organism")
  expect_match(designTable("other values, Cancel"), "ZZSECOND", fixed = TRUE)
  importWithWindow(other_values, "confirm_organism")
  shown <- designTable("other values, confirmed")
  expect_match(shown, "F2", fixed = TRUE)
  expect_no_match(shown, "ZZSECOND|ZZBATCH")
  expect_setequal(saved()$batch, c("F1", "F2"))

  # Other sample names: the same.
  assign("ZZTHIRD")
  importWithWindow(other_names, "confirm_organism")
  shown <- designTable("other names, confirmed")
  expect_no_match(shown, "ZZTHIRD|ZZSECOND|ZZBATCH")
  expect_match(shown, "(?i)wt_1x", perl = TRUE)
})
