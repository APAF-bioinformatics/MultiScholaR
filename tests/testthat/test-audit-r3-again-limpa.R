# Audit probe (synthetic data): first analysis without normalisation, a second one with other settings, then reopened.
aud_again <- function(lane_id, second_ruv = "skip") {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]; case_id <- paste0("R3G-", lane_id); T <- 240000L
  limpa <- identical(lane_id, "prot_dia_limpa")
  app <- aud_app(case_id, "proteomics"); driver <- app$driver
  paths <- e2e_proteomics_project_paths(app$root, case_id)
  norm <- function(x) e2e_input_id("proteomics", "norm", x)
  notes <- function(d) d$get_js("Array.from(document.querySelectorAll('.shiny-notification')).map(function(n){return n.textContent.replace(/\\s+/g,' ').trim();}).join(' || ')")
  clear <- function(d) d$run_js("document.querySelectorAll('.shiny-notification').forEach(function(n){n.remove();});")
  normalise <- function(method, ruv, correlation) {
    e2e_switch_workflow_tab(driver, "proteomics", "normalization")
    e2e_wait_for_selector(driver, "prot-tab-normalization", timeout = T)
    if (!limpa) e2e_set_input_and_idle(driver, norm("ruv_mode"), ruv, timeout = T)
    e2e_set_input_and_idle(driver, norm("norm_method"), method, timeout = T)
    e2e_click_testid(driver, "prot-norm-run", timeout = T)
    Sys.sleep(20); e2e_wait_for_idle(driver, timeout = T)
    e2e_set_input_and_idle(driver, norm("norm_qc_tabs"), "Correlation Filtering", timeout = T)
    if (correlation) {
      e2e_set_input_and_idle(driver, norm("min_pearson_correlation_threshold"), 0.5, timeout = T)
      e2e_click_input_id(driver, norm("apply_correlation_filter"), timeout = T)
    } else e2e_click_input_id(driver, norm("skip_correlation_filter"), timeout = T)
    e2e_wait_for_r6_state(driver, "proteomics", "correlation_filtered", timeout = T)
    if (limpa && correlation) {
      e2e_click_input_id(driver, norm("apply_ruv_covariates"), timeout = T)
      e2e_wait_for_r6_state(driver, "proteomics", "ruv_covariates", timeout = T)
    }
  }
  da <- function(cutoff) {
    e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
    e2e_wait_for_selector(driver, "prot-tab-da", timeout = T)
    if (cutoff > 0) e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "da", "treat_lfc_cutoff"), cutoff, timeout = T)
    e2e_click_da_run(driver, "proteomics")
    e2e_click_optional_input_id(driver, e2e_input_id("proteomics", "da", "acknowledge_qvalue_warning"), timeout = 30000L)
    Sys.sleep(15); e2e_wait_for_idle(driver, timeout = T)
    e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = T)
  }
  report <- function(d, tag) {
    e2e_switch_workflow_tab(d, "proteomics", "session_summary")
    e2e_set_input_and_idle(d, e2e_input_id("proteomics", "summary", "experiment_label"), case_id, timeout = T)
    clear(d)
    for (action in c("save_workflow_args", "copy_publication", "generate_report")) {
      e2e_click_summary_action(d, "proteomics", action); e2e_wait_for_idle(d, timeout = T); Sys.sleep(3)
    }
    cat("AUDNOTE|", tag, "|", notes(d), "\n")
    e2e_wait_for_selector(d, "prot-summary-download-report", timeout = T)
    file <- e2e_get_download(d, e2e_input_id("proteomics", "summary", "download_report"),
      artifact_dir = e2e_case_artifact_dir(case_id), filename = paste0(tag, ".docx"))
    aud_print(file, paths$source_dir, paste0(case_id, "-", tag))
    record <- jsonlite::read_json(file.path(paths$source_dir, "analysis_record.json"), simplifyVector = FALSE)
    cat("AUDMODEL|", tag, "|", substr(as.character(jsonlite::toJSON(record$analyses$differential_abundance$model, auto_unbox = TRUE, null = "null")), 1, 900), "\n")
    settings <- readLines(file.path(paths$source_dir, "study_parameters.txt"), warn = FALSE)
    cat(paste("AUDSET|", tag, "|", grep("ruv|normalisation_method|^  method|k value|percentage", settings, value = TRUE, ignore.case = TRUE)), sep = "\n")
    counts <- list.files(paths$results_summary_dir, "num_sig_d[ae]_molecules.tab$", recursive = TRUE, full.names = TRUE)
    for (f in counts) cat(paste("AUDCOUNT|", tag, "|", readLines(f)), sep = "\n")
  }
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(driver, lane)
    if (limpa) e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = T)
    e2e_complete_prot_design_from_manifest(driver, lane, timeout = T)
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = T)
    if (limpa) e2e_run_prot_dia_limpa_qc(driver, timeout = T) else if (identical(lane_id, "prot_dia"))
      e2e_run_prot_dia_qc(driver, timeout = T) else e2e_run_prot_protein_qc(driver, timeout = T)
    e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = T)
    normalise("quantile", second_ruv, TRUE); da(if (limpa) 0 else 0.3); report(driver, "first-quantile")
    settings <- file.path(paths$source_dir, "study_parameters.txt"); earlier <- tempfile(); file.copy(settings, earlier)
    normalise("none", "skip", FALSE); da(0); report(driver, "second-none")
    file.copy(earlier, settings, overwrite = TRUE); r3_stale(paths, paste0(case_id, "-second-stale"), if (limpa) "DIANN_limpa_report.rmd" else if (lane_id == "prot_dia") "DIANN_report.rmd" else "LFQ_report.rmd", "proteomics")
  })
  e2e_stop_driver(driver)
  again <- e2e_new_app_driver(case_id = paste0(case_id, "-re"), launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(again))
  e2e_with_failure_artifacts(again, paste0(case_id, "-re"), {
    e2e_wait_for_selector(again, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(again, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(again, case_id, app$root, timeout = 60000L)
    e2e_click_testid(again, "btn-reuse-project", timeout = 60000L)
    e2e_wait_for_selector(again, "prot-tab-setup", timeout = T)
    e2e_wait_for_idle(again, timeout = T); Sys.sleep(5)
    cat("AUDNOTE| reopened |", notes(again), "\n")
    e2e_switch_workflow_tab(again, "proteomics", "differential_expression")
    e2e_click_da_load_session(again, "proteomics", timeout = T)
    Sys.sleep(20); e2e_wait_for_idle(again, timeout = T)
    cat("AUDNOTE| loaded |", notes(again), "\n")
    report(again, "reopened")
  })
  expect_true(TRUE)
}
test_that("again", aud_again("prot_dia_limpa", "automatic"))
