# The app without the background worker: a first and a second normalisation run that fail are told on the page. The
# failure is made by the test (`normFailApp`). Synthetic fixtures only.
library(testthat)

test_that("E2E-NORM-FAIL lipidomics, in process: a failed first and second run", {
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[["lipid_canonical"]]
    case_id <- "ux-layout-norm-fail-lipid"
    root <- tempfile("fail-")
    dir.create(root)
    flag <- file.path(root, "fail-the-run")
    driver <- normFailDriver(case_id, flag)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, "tile-lipidomics", timeout = 60000L)
        e2e_select_omics(driver, "lipidomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "lipidomics")
        e2e_wait_for_step_status(driver, "lipidomics", "setup_import", "complete", timeout = 120000L)
        e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
        e2e_wait_for_step_status(driver, "lipidomics", "design_matrix", "complete", timeout = 180000L)
        e2e_run_lipid_qc_finalize(driver, timeout = 180000L)
        norm <- function(input) e2e_input_id("lipidomics", "norm", input)
        e2e_switch_workflow_tab(driver, "lipidomics", "norm", timeout = 240000L)
        e2e_set_input_and_idle(driver, norm("apply_itsd"), FALSE, timeout = 240000L)
        e2e_set_input_and_idle(driver, norm("norm_method"), "none", timeout = 240000L)
        e2e_choose_ruv_design(driver, "lipidomics", "none", timeout = 240000L)
        normFailJourney(driver, "lipidomics", "lipid-norm-run", flag)
    })
})
