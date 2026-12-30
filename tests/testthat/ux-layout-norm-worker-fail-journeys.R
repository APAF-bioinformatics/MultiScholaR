# The app with the background worker: a first and a second normalisation run that fail are told on the page. The failure
# is made by the test (`normFailApp`): the worker gets an offset that is not a number. Run through
# ux-layout-norm-worker-fail-run.R. Synthetic fixtures only.
library(testthat)

test_that("metabolomics with the worker: a failed first and second run", {
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[["metab_lc"]]
    case_id <- "UXN-fail-metab"
    root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    e2e_metabolomics_project_paths(root, case_id)
    flag <- file.path(root, "fail-the-run")
    driver <- normFailDriver(case_id, flag, worker = TRUE)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, "tile-metabolomics", timeout = 60000L)
        e2e_select_omics(driver, "metabolomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "metab-tab-import", timeout = 60000L)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "metabolomics")
        e2e_wait_for_step_status(driver, "metabolomics", "setup_import", "complete", timeout = 180000L)
        e2e_complete_metab_design_from_manifest(driver, lane, timeout = 180000L)
        e2e_wait_for_step_status(driver, "metabolomics", "design_matrix", "complete", timeout = 180000L)
        e2e_run_metab_qc_finalize(driver, timeout = 600000L)
        e2e_wait_for_step_status(driver, "metabolomics", "quality_control", "complete", timeout = 600000L)
        e2e_switch_workflow_tab(driver, "metabolomics", "norm", timeout = 600000L)
        e2e_wait_for_selector(driver, "metab-tab-norm", timeout = 600000L)
        e2e_set_input_and_idle(driver, e2e_input_id("metabolomics", "norm", "apply_itsd"), FALSE, timeout = 600000L)
        e2e_set_input_and_idle(driver, e2e_input_id("metabolomics", "norm", "norm_method"), "none", timeout = 600000L)
        e2e_choose_ruv_design(driver, "metabolomics", "none", timeout = 600000L)
        normFailJourney(driver, "metabolomics", "metab-norm-run", flag)
    })
})
