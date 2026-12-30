# The app: normalise, filter, normalise again without Reset, look at the page, filter, analyse. Synthetic fixtures only.
library(testthat)

normAgainText <- function(driver, omic, id) paste(driver$get_js(sprintf(
    "((document.getElementById(%s) || {}).textContent || '').replace(/\\s+/g, ' ')",
    jsonlite::toJSON(e2e_input_id(omic, "norm", id), auto_unbox = TRUE))), collapse = "")

# Presses Run and waits for its end; the notices are written down from before the press.
normAgainRun <- function(driver, omic, testid, finished) {
    e2e_note_notices(driver)
    e2e_click_testid(driver, testid, timeout = 240000L)
    e2e_wait_for_noted(driver, finished, 600000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
    Sys.sleep(8)
    e2e_wait_for_idle(driver, timeout = 600000L)
}

normAgainSkip <- function(driver, omic) {
    e2e_set_input_and_idle(driver, e2e_input_id(omic, "norm", "norm_qc_tabs"), "Correlation Filtering", timeout = 240000L)
    e2e_note_notices(driver)
    e2e_click_input_id(driver, e2e_input_id(omic, "norm", "skip_correlation_filter"), timeout = 240000L)
    e2e_wait_for_noted(driver, "Correlation filtering skipped|Normalisation complete", 600000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
    Sys.sleep(5)
}

normAgainCheck <- function(driver, omic, testid, finished) {
    normAgainRun(driver, omic, testid, finished)
    normAgainSkip(driver, omic)
    expect_match(normAgainText(driver, omic, "norm_card"), "Correlation filter: skipped", fixed = TRUE)
    normAgainRun(driver, omic, testid, finished)
    card <- normAgainText(driver, omic, "norm_card")
    bar <- normAgainText(driver, omic, "bar_status")
    message("NORMAGAIN ", omic, " after the second run: ", card, " || ", bar)
    expect_match(card, "Correlation filter: neither applied nor skipped yet.", fixed = TRUE)
    expect_match(bar, "Step 1 of 2 done", fixed = TRUE)
    normAgainSkip(driver, omic)
    expect_match(normAgainText(driver, omic, "norm_card"), "Correlation filter: skipped", fixed = TRUE)
    e2e_click_norm_export(driver, omic)
    e2e_wait_for_idle(driver, timeout = 240000L)
}

normAgainApp <- function(omic, lane_name, journey) {
    skip_if_no_e2e_browser()
    case_id <- paste0("ux-layout-norm-again-", omic)
    lane <- read_e2e_manifest()[[lane_name]]
    root <- tempfile("again-")
    dir.create(root)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
        e2e_select_omics(driver, omic, timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        journey(driver, lane, case_id, root)
    })
}

test_that("E2E-NORM-AGAIN lipidomics: after a second run the filter is owed, then the analysis runs", {
    normAgainApp("lipidomics", "lipid_canonical", function(driver, lane, case_id, root) {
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
        normAgainCheck(driver, "lipidomics", "lipid-norm-run", "Normali[sz]ation pipeline complete")
        e2e_switch_workflow_tab(driver, "lipidomics", "de", timeout = 240000L)
        e2e_click_da_run(driver, "lipidomics", timeout = 240000L)
        e2e_wait_for_step_status(driver, "lipidomics", "differential_analysis", "complete", timeout = 600000L)
    })
})

test_that("E2E-NORM-AGAIN LFQ: after a second run the filter is owed, then the analysis runs", {
    normAgainApp("proteomics", "prot_lfq", function(driver, lane, case_id, root) {
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
        guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
        e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
        e2e_run_prot_protein_qc(driver, timeout = 240000L)
        e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
        e2e_switch_workflow_tab(driver, "proteomics", "normalization")
        e2e_wait_for_selector(driver, "prot-tab-normalization", timeout = 120000L)
        e2e_choose_ruv_design(driver, "proteomics", "none", timeout = 240000L)
        normAgainCheck(driver, "proteomics", "prot-norm-run", .E2E_PROT_NORMALISED)
        e2e_run_prot_da(driver, timeout = 240000L)
        e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 600000L)
    })
})
