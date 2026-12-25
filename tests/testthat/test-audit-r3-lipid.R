aud_omic_lane <- function(omic, prefix, lane_id, qc_steps) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  case_id <- paste0("R3-", lane_id, if (qc_steps) "-steps" else "-none")
  app <- aud_app(case_id, omic); driver <- app$driver; T <- 240000L
  qc <- function(x) e2e_input_id(omic, "qc", x); norm <- function(x) e2e_input_id(omic, "norm", x)
  source_dir <- file.path(app$base, "scripts", omic)
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, paste0(prefix, "-tab-import"), timeout = 60000L)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, omic)
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = T)
    get(paste0("e2e_complete_", prefix, "_design_from_manifest"))(driver, lane, timeout = T)
    e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = T)
    if (qc_steps) {
      e2e_switch_workflow_tab(driver, omic, "qc", timeout = T)
      e2e_set_input_and_idle(driver, qc(paste0(prefix, "_qc_tabs")), "Intensity Filter", timeout = T)
      state <- paste0(prefix, "_intensity_filtered")
      e2e_click_input_id(driver, qc("intensity-apply_filter"), timeout = T)
      e2e_wait_for_r6_state(driver, omic, state, timeout = T)
      e2e_click_input_id(driver, qc("intensity-revert_filter"), timeout = T)
      aud_gone(driver, omic, state)
      e2e_set_input_and_idle(driver, qc("intensity-intensity_cutoff_percentile"), 20, timeout = T)
      e2e_set_input_and_idle(driver, qc("intensity-min_groups"), 2, timeout = T)
      e2e_click_input_id(driver, qc("intensity-apply_filter"), timeout = T)
      e2e_wait_for_r6_state(driver, omic, state, timeout = T)
      e2e_set_input_and_idle(driver, qc(paste0(prefix, "_qc_tabs")), "Duplicate Resolution", timeout = T)
      e2e_click_input_id(driver, qc("duplicates-detect_duplicates"), timeout = T)
      e2e_click_input_id(driver, qc("duplicates-resolve_duplicates"), timeout = T)
      Sys.sleep(5)
    }
    get(paste0("e2e_run_", prefix, "_qc_finalize"))(driver, timeout = T)
    e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = T)
    for (full in c(TRUE, FALSE)) {
    e2e_switch_workflow_tab(driver, omic, "norm", timeout = T)
    e2e_wait_for_selector(driver, paste0(prefix, "-tab-norm"), timeout = T)
    e2e_set_input_and_idle(driver, norm("apply_itsd"), full, timeout = T)
    e2e_set_input_and_idle(driver, norm("norm_method"), if (full) "scale" else "none", timeout = T)
    e2e_set_input_and_idle(driver, norm("ruv_mode"), if (full) "automatic" else "skip", timeout = T)
    e2e_click_testid(driver, paste0(prefix, "-norm-run"), timeout = T)
    Sys.sleep(20); e2e_wait_for_idle(driver, timeout = T)
    e2e_set_input_and_idle(driver, norm("norm_qc_tabs"), "Correlation Filtering", timeout = T)
    if (full) e2e_set_input_and_idle(driver, norm("min_pearson_correlation_threshold"), 0.3, timeout = T)
    e2e_click_input_id(driver, norm(if (full) "apply_correlation_filter" else "skip_correlation_filter"), timeout = T)
    Sys.sleep(15); e2e_wait_for_idle(driver, timeout = T)
    e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = T)
    e2e_click_norm_export(driver, omic)
    get(paste0("e2e_run_", prefix, "_da"))(driver, timeout = T)
    e2e_wait_for_step_status(driver, omic, "differential_analysis", "complete", timeout = T)
    # the package's own template, not the lane's stub
    e2e_switch_workflow_tab(driver, omic, "summary", timeout = T)
    e2e_set_input_and_idle(driver, e2e_input_id(omic, "summary", "experiment_label"), case_id, timeout = T)
    for (action in c("save_workflow_args", "copy_publication", "generate_report")) e2e_click_summary_action(driver, omic, action)
    e2e_wait_for_selector(driver, paste0(prefix, "-summary-download-report"), timeout = T)
    report <- e2e_get_download(driver, e2e_input_id(omic, "summary", "download_report"),
      artifact_dir = e2e_case_artifact_dir(case_id), filename = paste0("report", full, ".docx"))
    aud_print(report, source_dir, paste0(case_id, if (full) "-first" else "-second"))
    settings <- file.path(source_dir, "study_parameters.txt"); if (full) { earlier <- tempfile(); file.copy(settings, earlier) }
    }
    file.copy(earlier, settings, overwrite = TRUE)
    p <- list(base_dir = app$base, source_dir = source_dir, results_dir = file.path(app$base, "results", omic), results_summary_dir = file.path(app$base, "results_summary", omic))
    p$publication_figures_dir <- file.path(p$results_summary_dir, "Publication_figures"); p$publication_tables_dir <- file.path(p$results_summary_dir, "Publication_tables"); p$qc_figures_dir <- file.path(p$results_summary_dir, "QC_figures")
    p$da_output_dir <- list.files(p$results_dir, "^d[ae]_", full.names = TRUE)[1]
    r3_stale(p, paste0(case_id, "-second-stale"), paste0(omic, "_report.rmd"), omic)
    expect_true(file.exists(report))
  })
}
test_that("lipid", aud_omic_lane("lipidomics", "lipid", "lipid_canonical", TRUE))
