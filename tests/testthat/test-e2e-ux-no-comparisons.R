library(testthat)

# A proteomics design saved without comparisons: the differential analysis refuses and says what to do (owner decision
# of 29 Dec 2026; before, every pair of groups was compared).

test_that("UXN MaxQuant LFQ: a design saved without comparisons is refused at the differential analysis", {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["prot_lfq"]]
  case_id <- "UXN-lfq"
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  norm <- function(input) e2e_input_id("proteomics", "norm", input)
  text_of <- function(id) driver$get_js(sprintf("(document.getElementById(%s)||{}).textContent",
    jsonlite::toJSON(id, auto_unbox = TRUE)))
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", assert_digest = TRUE, timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
    # The design is saved with no comparison: the Add Contrast press is held back in the browser.
    driver$run_js(paste0("document.addEventListener('click',function(e){var b=e.target.closest('button');",
      "if(b&&/add_contrast$/.test(b.id)){e.stopImmediatePropagation();e.preventDefault();}},true);"))
    e2e_complete_prot_design_without_comparisons(driver, lane, timeout = 120000L)
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
    e2e_run_prot_protein_qc(driver, timeout = 120000L)
    e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
    e2e_switch_workflow_tab(driver, "proteomics", "normalization")
    e2e_wait_for_selector(driver, "prot-tab-normalization", timeout = 60000L)
    e2e_choose_ruv_design(driver, "proteomics", "none", timeout = 120000L)
    e2e_click_testid(driver, "prot-norm-run", timeout = 120000L)
    e2e_wait_for_r6_state(driver, "proteomics", "normalized", timeout = 240000L)
    e2e_set_input_and_idle(driver, norm("norm_qc_tabs"), "Correlation Filtering", timeout = 240000L)
    e2e_click_input_id(driver, norm("skip_correlation_filter"), timeout = 120000L)
    e2e_wait_for_r6_state(driver, "proteomics", "correlation_filtered", timeout = 120000L)
    e2e_wait_for_idle(driver, timeout = 120000L)
    e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
    e2e_wait_for_selector(driver, "prot-tab-da", timeout = 240000L)
    e2e_click_da_run(driver, "proteomics")
    said <- "No comparison is saved. Go to Design, add one or press 'Add every pair', and save."
    e2e_wait_for_js(driver, sprintf("document.body.innerText.indexOf(%s) >= 0", jsonlite::toJSON(said, auto_unbox = TRUE)),
      timeout = 120000L)
    e2e_wait_for_idle(driver, timeout = 240000L)
    status <- text_of(e2e_input_id("proteomics", "da", "da_status"))
    cat("UXN analysis page status:", gsub("\n", " | ", status), "\n")
    expect_match(status, said, fixed = TRUE)
    expect_no_match(status, "Analysis Complete", fixed = TRUE)
  })
})
