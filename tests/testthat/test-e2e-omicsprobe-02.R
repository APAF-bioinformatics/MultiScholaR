# Probe (not for merge), testers' version: two omics journeys first (the load on the machine), then the lipidomics RUV
# journey as far as the export, eight times. Made-up data only.

.probe_run <- function(omic, lane_id, label, ruv = FALSE, to_the_end = FALSE) {
  skip_if_no_e2e_browser()
  if (ruv) withr::local_envvar(MULTISCHOLAR_E2E_RUV_PANEL = "1")
  lane <- read_e2e_manifest()[[lane_id]]
  prefix <- c(lipidomics = "lipid", metabolomics = "metab")[[omic]]
  root <- file.path(tempdir(), paste0(label, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  driver <- e2e_new_app_driver(case_id = label, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, timeout = 60000L)
  e2e_complete_project_setup(driver, label, root, timeout = 60000L)
  e2e_upload_lane_inputs(driver, lane)
  e2e_click_process_import(driver, omic)
  e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 120000L)
  design <- if (identical(omic, "lipidomics")) e2e_complete_lipid_design_from_manifest else
    e2e_complete_metab_design_from_manifest
  design(driver, lane, timeout = 180000L)
  e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
  (if (identical(omic, "lipidomics")) e2e_run_lipid_qc_finalize else e2e_run_metab_qc_finalize)(driver, timeout = 120000L)
  e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 120000L)
  if (ruv) {
    input <- function(id) e2e_input_id(omic, "norm", id)
    e2e_switch_workflow_tab(driver, omic, "norm", timeout = 240000L)
    e2e_set_input_and_idle(driver, input("apply_itsd"), FALSE, timeout = 240000L)
    e2e_set_input_and_idle(driver, input("ruv_design"), "groups_all_features", timeout = 240000L)
    e2e_set_input_and_idle(driver, input("ruv_k_rule"), "user", timeout = 240000L)
    e2e_set_input_and_idle(driver, input("ruv_k_user"), 1, timeout = 240000L)
    e2e_click_testid(driver, paste0(prefix, "-norm-run"), timeout = 240000L)
    e2e_set_input_and_idle(driver, input("norm_qc_tabs"), "Correlation Filtering", timeout = 240000L)
    e2e_click_input_id(driver, input("skip_correlation_filter"), timeout = 240000L)
    e2e_click_norm_export(driver, omic)
  } else {
    (if (identical(omic, "lipidomics")) e2e_run_lipid_normalization_export else e2e_run_metab_normalization_export)(driver,
      timeout = 240000L)
  }
  e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = 240000L)
  e2e_wait_for_idle(driver, timeout = 240000L)
  if (to_the_end) {
    e2e_switch_workflow_tab(driver, omic, "de", timeout = 240000L)
    e2e_click_da_run(driver, omic, timeout = 240000L)
    e2e_wait_for_step_status(driver, omic, "differential_analysis", "complete", timeout = 240000L)
  }
  cat("\nPROBE", label, "done\n")
  succeed()
}

test_that("probe preamble: lipidomics", .probe_run("lipidomics", "lipid_canonical", "PRE-lipid", to_the_end = TRUE))
test_that("probe preamble: metabolomics", .probe_run("metabolomics", "metab_combined", "PRE-metab", to_the_end = TRUE))
for (i in 1:8) {
  test_that(paste("probe: lipidomics with RUV to the export, window", i), {
    .probe_run("lipidomics", "lipid_canonical", paste0("RUV-", i), ruv = TRUE)
  })
}
