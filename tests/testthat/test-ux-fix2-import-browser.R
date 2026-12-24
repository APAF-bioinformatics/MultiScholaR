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

test_that("re-audit in the app: Cancel in the organism window keeps the unsaved Design page", {
  skip_if_no_e2e_browser()
  table <- ux2TwoPlexTable()
  session <- ux2Start("ux2-organism")
  driver <- session$driver
  guiEntryInstallUniprotCache(e2e_proteomics_project_paths(session$root, session$case_id))
  id <- function(x) e2e_input_id("proteomics", "import", x)
  builder <- function(x) e2e_input_id("proteomics", "design", paste0("builder-", x))
  page <- function() paste(driver$get_js("document.body.textContent"), collapse = " ")
  where <- function(at) ux2Say("ZZBATCH at %s: %s", at, paste(driver$get_js(paste0(
    "(function(){var out=[],w=document.createTreeWalker(document.body,NodeFilter.SHOW_TEXT),n;",
    "while((n=w.nextNode())){if(n.nodeValue.indexOf('ZZBATCH')<0)continue;var e=n.parentElement,p=[];",
    "while(e&&p.length<6){p.push(e.tagName+(e.id?'#'+e.id:'')+(e.offsetParent===null?'(hidden)':''));e=e.parentElement;}",
    "out.push(p.join('<'));}return out.join(' || ')+' ## table: '+((document.querySelector('[id$=\\'builder-data_table\\']')||{}).innerText||'').slice(0,600);})()")), collapse = " "))
  ux2Import(driver, table, "auto", ux2Fasta())
  ux2Press(driver)
  e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
  e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
  e2e_wait_for_selector(driver, "prot-tab-design", timeout = 60000L)
  e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = 60000L)
  runs <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = 60000L)
  e2e_set_selectize_values(driver, builder("selected_runs"), runs[[1L]], timeout = 60000L)
  e2e_set_input_and_idle(driver, builder("batch_value"), "ZZBATCH", timeout = 60000L)
  e2e_click_input_id(driver, builder("assign_batch"), timeout = 60000L)
  e2e_wait_for_idle(driver, timeout = 60000L)
  where("assigned")
  expect_match(page(), "ZZBATCH", fixed = TRUE)

  e2e_switch_workflow_tab(driver, "proteomics", "setup_import")
  ux2Import(driver, ux2TwoPlexTable(), "auto", ux2Fasta())
  e2e_set_input(driver, id("mixed_species_fasta"), TRUE)
  ux2Press(driver)
  ux2Say("organism window: %s", substr(ux2Text(driver, "shiny-modal"), 1L, 300L))
  ux2Answer(driver, "cancel_organism")
  ux2Say("after organism Cancel: %s", ux2Text(driver, id("import_status")))
  expect_match(ux2Text(driver, id("import_status")), "Your earlier import is unchanged.", fixed = TRUE)
  e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
  e2e_wait_for_idle(driver, timeout = 60000L)
  where("after cancel")
  expect_match(page(), "ZZBATCH", fixed = TRUE)

  # Confirmed, the new table is shown: the unsaved entry of the old one is gone.
  e2e_switch_workflow_tab(driver, "proteomics", "setup_import")
  ux2Press(driver)
  ux2Answer(driver, "confirm_organism")
  e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
  e2e_wait_for_idle(driver, timeout = 60000L)
  where("after confirm")
  Sys.sleep(5)
  where("after confirm +5s")
  expect_no_match(page(), "ZZBATCH", fixed = TRUE)
})
