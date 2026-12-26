# Probe (never merged), staging, in the browser, nothing patched: what a user can reach with missing replicate numbers.

na_app_watch <- function(driver) driver$run_js(paste0(
  "window.__notes = []; new MutationObserver(function(){ document.querySelectorAll('.shiny-notification, .modal-content')",
  ".forEach(function(e){ var t = e.innerText.trim(); if (t.length > 2 && window.__notes.indexOf(t) < 0) window.__notes.push(t); }); })",
  ".observe(document.body, {childList: true, subtree: true, characterData: true});"))
na_app_notes <- function(driver) {
  notes <- unlist(driver$get_js("var n = window.__notes || []; window.__notes = []; n;"))
  gsub("[[:space:]]+", " ", paste(notes, collapse = " || "))
}
na_app_text <- function(driver, id) gsub("[[:space:]]+", " ", driver$get_js(sprintf(
  "(function(){var e = document.getElementById('%s'); return e ? e.innerText : '<absent>';})()", id)))
na_say <- function(...) cat("NAAPP ", ..., "\n", sep = "")

test_that("probe: proteomics DIA, Import Existing Design of a folder with the KO numbers empty, then Quality Control", {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["prot_dia"]]
  start <- function(case_id) {
    project_root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(project_root, recursive = TRUE, showWarnings = FALSE)
    paths <- e2e_proteomics_project_paths(project_root, case_id)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, project_root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
    e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
    e2e_wait_for_selector(driver, "prot-tab-design", timeout = 120000L)
    na_app_watch(driver)
    list(driver = driver, root = project_root)
  }
  first <- start("NA-APP-prot-save")
  e2e_complete_prot_design_from_manifest(first$driver, lane, timeout = 120000L)
  e2e_wait_for_step_status(first$driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
  saved <- dirname(list.files(first$root, pattern = "^design_matrix[.]tab$", recursive = TRUE, full.names = TRUE)[[1L]])
  folder <- file.path(tempdir(), paste0("na-prot-folder-", Sys.getpid()))
  dir.create(folder, showWarnings = FALSE)
  file.copy(list.files(saved, full.names = TRUE), folder, recursive = TRUE)
  table <- utils::read.delim(file.path(folder, "design_matrix.tab"), check.names = FALSE)
  table$tech_reps <- NULL
  table$tech_rep_group <- NULL
  table$replicates[table$group == "KO"] <- NA
  utils::write.table(table, file.path(folder, "design_matrix.tab"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  na_say("prot folder files: ", paste(list.files(folder), collapse = ", "))
  e2e_stop_driver(first$driver)

  second <- start("NA-APP-prot-import")
  driver <- second$driver
  on.exit(e2e_stop_driver(driver), add = TRUE)
  design_id <- function(input) e2e_input_id("proteomics", "design", input)
  builder <- function(input) design_id(paste0("builder-", input))
  e2e_click_input_id(driver, design_id("show_import_modal"))
  Sys.sleep(3)
  for (input in c("import_dir_text", "import_dir")) {
    set <- tryCatch(e2e_set_input_and_idle(driver, design_id(input), folder), error = function(e) NULL)
    na_say("prot import input ", input, " set: ", !is.null(set))
  }
  na_app_notes(driver)
  e2e_click_input_id(driver, design_id("confirm_import"))
  Sys.sleep(30)
  e2e_wait_for_idle(driver, timeout = 180000L)
  na_say("prot import notices: ", na_app_notes(driver))
  status <- tryCatch(e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 10000L),
    error = function(e) conditionMessage(e))
  na_say("prot design step after import: ", if (is.character(status)) status else "complete")
  if (!is.character(status)) {
    na_say("prot design table after import: ", na_app_text(driver, builder("data_table")))
    qc <- function(input) e2e_input_id("proteomics", "qc", input)
    e2e_switch_workflow_tab(driver, "proteomics", "quality_control")
    e2e_wait_for_selector(driver, "prot-tab-qc", timeout = 120000L)
    e2e_set_input_and_idle(driver, qc("qc_tabs_lfq"), "Peptide QC")
    press <- function(tabs, tab, action, result = NULL) {
      e2e_set_input_and_idle(driver, qc(tabs), tab)
      na_app_notes(driver)
      e2e_click_input_id(driver, qc(action))
      Sys.sleep(8)
      e2e_wait_for_idle(driver, timeout = 180000L)
      na_say("prot press '", tab, "' Apply, notices: ", na_app_notes(driver))
      if (!is.null(result)) na_say("prot '", tab, "' result box: ", na_app_text(driver, qc(result)))
    }
    set <- function(input, value) e2e_set_input_and_idle(driver, qc(input), value)
    peptide <- "peptide_qc-peptide_filter_tabs"
    press(peptide, "Q-Value Filter", "peptide_qc-qvalue_filter-apply_qvalue_filter")
    press(peptide, "Precursor Rollup", "peptide_qc-rollup-apply_rollup")
    e2e_set_input_and_idle(driver, qc(peptide), "Intensity Filter")
    set("peptide_qc-intensity_filter-use_strict_mode", FALSE)
    set("peptide_qc-intensity_filter-min_reps_per_group", 1)
    set("peptide_qc-intensity_filter-min_groups", 1)
    set("peptide_qc-intensity_filter-intensity_cutoff_percentile", 0.1)
    press(peptide, "Intensity Filter", "peptide_qc-intensity_filter-apply_intensity_filter")
    e2e_set_input_and_idle(driver, qc(peptide), "Protein Peptides")
    set("peptide_qc-protein_peptide_filter-min_peptides_per_protein", 1)
    set("peptide_qc-protein_peptide_filter-min_peptidoforms_per_protein", 1)
    press(peptide, "Protein Peptides", "peptide_qc-protein_peptide_filter-apply_protein_peptide_filter")
    e2e_set_input_and_idle(driver, qc(peptide), "Sample Quality")
    set("peptide_qc-sample_filter-min_peptides_per_sample", 1)
    press(peptide, "Sample Quality", "peptide_qc-sample_filter-apply_sample_filter")
    press(peptide, "Replicate Filter", "peptide_qc-replicate_filter-apply_replicate_filter", "peptide_qc-replicate_filter-replicate_results")
    e2e_set_input_and_idle(driver, qc(peptide), "Imputation")
    set("peptide_qc-imputation-proportion_missing_values", 1.0)
    press(peptide, "Imputation", "peptide_qc-imputation-apply_imputation", "peptide_qc-imputation-imputation_results")
    na_say("prot Replicate Filter result box, read again after Imputation: ",
      na_app_text(driver, qc("peptide_qc-replicate_filter-replicate_results")))
    e2e_set_input_and_idle(driver, qc("qc_tabs_lfq"), "Protein QC")
    for (step in c(list(list(tab = "IQ Protein Rollup", action = "protein_qc-rollup-apply_iq_rollup")),
      e2e_prot_protein_qc_steps(driver, 180000L))) {
      e2e_set_input_and_idle(driver, qc("protein_qc-protein_filter_tabs"), step$tab)
      if (is.function(step$configure)) step$configure()
      press("protein_qc-protein_filter_tabs", step$tab, step$action)
    }
  }
})
