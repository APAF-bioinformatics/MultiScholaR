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

test_that("probe: proteomics DIA, the KO group's Starting replicate number emptied on the page", {
  skip_if_no_e2e_browser()
  case_id <- "NA-APP-prot-dia"
  lane <- read_e2e_manifest()[["prot_dia"]]
  project_root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(project_root, recursive = TRUE, showWarnings = FALSE)
  paths <- e2e_proteomics_project_paths(project_root, case_id)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, project_root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
    na_app_watch(driver)

    design <- e2e_read_lane_design(lane)
    groups <- unique(design$group)
    builder <- function(input) e2e_input_id("proteomics", "design", paste0("builder-", input))
    e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
    e2e_wait_for_selector(driver, "prot-tab-design", timeout = 120000L)
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Factors")
    for (group in groups) {
      e2e_set_input_and_idle(driver, builder("new_factor"), group)
      e2e_click_input_id(driver, builder("add_factor"))
    }
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata")
    available <- e2e_selectize_option_values(driver, builder("selected_runs"))
    for (group in groups) {
      e2e_set_selectize_values(driver, builder("selected_runs"),
        e2e_match_available_values(design$sample[design$group == group], available))
      e2e_wait_for_input_id(driver, builder("replicate_start"))
      e2e_set_selectize_values(driver, builder("factor1_select"), group, multiple = FALSE)
      if (group == "KO") {
        na_say("prot label of the box: ", na_app_text(driver, paste0(builder("replicate_start"), "-label")))
        driver$run_js(sprintf("$('#%s').val('').trigger('input').trigger('change');", builder("replicate_start")))
        Sys.sleep(1)
        e2e_wait_for_idle(driver)
        na_say("prot box value before Assign: '", driver$get_js(sprintf("$('#%s').val()", builder("replicate_start"))), "'")
      }
      e2e_click_input_id(driver, builder("assign_metadata"))
      na_say("prot after Assign ", group, ", notices: ", na_app_notes(driver))
    }
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts")
    choices <- e2e_selectize_option_values(driver, builder("contrast_group1"))
    e2e_set_selectize_values(driver, builder("contrast_group1"), e2e_match_available_values("KO", choices), multiple = FALSE)
    e2e_set_selectize_values(driver, builder("contrast_group2"), e2e_match_available_values("WT", choices), multiple = FALSE)
    e2e_click_input_id(driver, builder("add_contrast"))
    na_say("prot design table before Save: ", na_app_text(driver, builder("data_table")))
    e2e_click_input_id(driver, builder("save_results"))
    Sys.sleep(30)
    e2e_wait_for_idle(driver, timeout = 180000L)
    na_say("prot Save notices: ", na_app_notes(driver))
    status <- tryCatch(e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 5000L),
      error = function(e) conditionMessage(e))
    na_say("prot design step after Save: ", if (is.character(status)) status else "complete")
    na_say("prot design table after Save: ", na_app_text(driver, builder("data_table")))
    saved <- list.files(project_root, pattern = "^design_matrix[.]tab$", recursive = TRUE, full.names = TRUE)
    for (file in saved) na_say("prot file ", basename(dirname(file)), "/design_matrix.tab: ",
      paste(gsub("\t", " ", readLines(file)), collapse = " ; "))

    if (is.character(status)) return(invisible())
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
    na_say("prot status of Quality Control: ", paste(utils::capture.output(str(tryCatch(
      driver$get_value(export = "test_state"), error = function(e) conditionMessage(e)), max.level = 3)), collapse = " | "))
    na_say("prot whole page mentions 'replicate filter' beside failure words: ", paste(unlist(driver$get_js(
      "document.body.innerText.split('\\n').filter(function(l){return /replicate.*(fail|error|skip|not)/i.test(l);});")), collapse = " || "))
  })
})

test_that("probe: transcriptomics, Import Existing Design with the Sera numbers empty", {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["trx_screen"]]
  design <- e2e_read_lane_design(lane)
  groups <- unlist(lane$groups)
  step <- function(step, input) e2e_input_id("transcriptomics", step, input)
  builder <- function(input) step("design", paste0("builder-", input))
  start <- function(case_id) {
    project_root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(project_root, recursive = TRUE, showWarnings = FALSE)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    e2e_wait_for_selector(driver, "tile-transcriptomics", timeout = 60000L)
    e2e_select_omics(driver, "transcriptomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, project_root, timeout = 60000L)
    e2e_wait_for_selector(driver, "trx-tab-import", timeout = 180000L)
    e2e_upload_file(driver, step("import", "assay1_file_std"), e2e_lane_seed_path(lane))
    e2e_wait_for_idle(driver, timeout = 180000L)
    e2e_click_testid(driver, "trx-import-process", timeout = 180000L)
    e2e_wait_for_step_status(driver, "transcriptomics", "setup_import", "complete", timeout = 180000L)
    e2e_switch_workflow_tab(driver, "transcriptomics", "design", timeout = 180000L)
    e2e_wait_for_selector(driver, "trx-tab-design", timeout = 180000L)
    na_app_watch(driver)
    list(driver = driver, source = file.path(e2e_project_base_dir(project_root, case_id), "scripts", "transcriptomics"))
  }
  first <- start("NA-APP-trx-save")
  driver <- first$driver
  e2e_set_input_and_idle(driver, builder("main_tabs"), "Factors")
  for (group in groups) {
    e2e_set_input_and_idle(driver, builder("new_factor"), group)
    e2e_click_input_id(driver, builder("add_factor"))
  }
  e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata")
  available <- e2e_selectize_option_values(driver, builder("selected_runs"))
  for (group in groups) {
    e2e_set_selectize_values(driver, builder("selected_runs"), e2e_match_available_values(design$sample[design$group == group], available))
    e2e_wait_for_input_id(driver, builder("replicate_start"))
    e2e_set_selectize_values(driver, builder("factor1_select"), group, multiple = FALSE)
    e2e_click_input_id(driver, builder("assign_metadata"))
  }
  e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts")
  e2e_set_selectize_values(driver, builder("contrast_group1"), groups[[2L]], multiple = FALSE)
  e2e_set_selectize_values(driver, builder("contrast_group2"), groups[[1L]], multiple = FALSE)
  e2e_click_input_id(driver, builder("add_contrast"))
  e2e_click_input_id(driver, builder("save_results"))
  e2e_wait_for_step_status(driver, "transcriptomics", "design_matrix", "complete", timeout = 180000L)
  emptied_group <- groups[[2L]]
  folder <- file.path(tempdir(), paste0("na-folder-", Sys.getpid()))
  dir.create(folder, showWarnings = FALSE)
  file.copy(list.files(first$source, full.names = TRUE), folder, recursive = TRUE)
  table <- utils::read.delim(file.path(folder, "design_matrix.tab"), check.names = FALSE)
  table$tech_reps <- NULL
  table$replicates[table$group == emptied_group] <- NA
  utils::write.table(table, file.path(folder, "design_matrix.tab"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  na_say("trx folder files: ", paste(list.files(folder), collapse = ", "), "; emptied group: ", emptied_group)
  e2e_stop_driver(driver)

  only <- file.path(tempdir(), paste0("na-design-only-", Sys.getpid()))
  dir.create(only, showWarnings = FALSE)
  file.copy(file.path(folder, "design_matrix.tab"), only)
  for (case in list(list(name = "design file only", path = only), list(name = "saved folder", path = folder))) {
    second <- start(paste0("NA-APP-trx-", gsub(" ", "-", case$name)))
    driver <- second$driver
    e2e_click_input_id(driver, step("design", "show_import_modal"))
    Sys.sleep(2)
    set <- tryCatch(e2e_set_input_and_idle(driver, step("design", "import_dir"), case$path), error = function(e) NULL)
    na_say("trx ", case$name, ": chooser set ", !is.null(set), "; dialog: ",
      substr(gsub("[[:space:]]+", " ", driver$get_js("(document.querySelector('.modal-content') || {innerText: ''}).innerText")), 1, 600))
    na_app_notes(driver)
    e2e_click_input_id(driver, step("design", "confirm_import"))
    Sys.sleep(20)
    e2e_wait_for_idle(driver, timeout = 180000L)
    na_say("trx ", case$name, ": notices: ", na_app_notes(driver))
    logged <- function() {
      logs <- paste(utils::capture.output(print(driver$get_logs())), collapse = "\n")
      unique(sub("^.*?(Technical replicates:.*)$", "\\1", grep("summed into", strsplit(logs, "\n")[[1L]], value = TRUE)))
    }
    na_say("trx ", case$name, ": app log: ", paste(logged(), collapse = " || "))
    imported <- identical(case$name, "saved folder")
    written <- file.path(second$source, "design_matrix.tab")
    na_say("trx ", case$name, ": design_matrix.tab in the project: ",
      if (file.exists(written)) paste(gsub("\t", " ", readLines(written)), collapse = " ; ") else "none")
    if (imported) {
      na_say("trx ", case$name, ": design table: ", na_app_text(driver, builder("data_table")))
      e2e_switch_workflow_tab(driver, "transcriptomics", "qc", timeout = 180000L)
      e2e_click_testid(driver, "trx-qc-apply-filter", timeout = 180000L)
      Sys.sleep(5)
      e2e_wait_for_idle(driver, timeout = 180000L)
      e2e_set_input_and_idle(driver, step("qc", "trx_qc_tabs"), "Finalize QC")
      e2e_click_input_id(driver, step("qc", "s4_finalize-finalize_qc"))
      Sys.sleep(8)
      e2e_switch_workflow_tab(driver, "transcriptomics", "norm", timeout = 180000L)
      e2e_click_testid(driver, "trx-norm-run", timeout = 180000L)
      e2e_wait_for_step_status(driver, "transcriptomics", "normalization", "complete", timeout = 300000L)
      na_app_notes(driver)
      e2e_switch_workflow_tab(driver, "transcriptomics", "de", timeout = 180000L)
      e2e_click_testid(driver, "trx-da-run", timeout = 180000L)
      Sys.sleep(10)
      e2e_wait_for_idle(driver, timeout = 300000L)
      na_say("trx ", case$name, ": after differential analysis, notices: ", na_app_notes(driver))
      na_say("trx ", case$name, ": differential analysis step: ", tryCatch({
        e2e_wait_for_step_status(driver, "transcriptomics", "differential_analysis", "complete", timeout = 120000L)
        "complete"
      }, error = function(e) conditionMessage(e)))
      for (file in list.files(file.path(dirname(dirname(second$source)), "results"), pattern = "[.](tsv|tab|csv)$",
        recursive = TRUE, full.names = TRUE)) if (grepl("de_|da_|_vs_|long", basename(file), ignore.case = TRUE))
        na_say("trx ", case$name, ": result file ", basename(file), " header: ", substr(readLines(file, n = 1L), 1L, 600L))
      na_say("trx ", case$name, ": DA tab text: ", substr(gsub("[[:space:]]+", " ",
        driver$get_js("(document.querySelector('.tab-pane.active .tab-pane.active') || document.body).innerText")), 1, 900))
    }
    e2e_stop_driver(driver)
  }
})
