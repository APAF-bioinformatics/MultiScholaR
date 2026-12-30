library(testthat)
test_that("PROBE lipidomics: what the report and files hold after a changed-design folder import", {
  skip_if_no_e2e_browser()
  PROBE_CASE <<- "lipid"
  lane <- read_e2e_manifest()[["lipid_canonical"]]
  app <- probeDriver("PROBE-lipid", "tile-lipidomics")
  driver <- app$driver
  e2e_with_failure_artifacts(driver, "PROBE-lipid", {
    e2e_select_omics(driver, "lipidomics", timeout = 60000L)
    e2e_complete_project_setup(driver, "PROBE-lipid", app$root, timeout = 60000L)
    e2e_wait_for_selector(driver, "lipid-tab-import", timeout = 60000L)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, "lipidomics")
    e2e_wait_for_step_status(driver, "lipidomics", "setup_import", "complete", timeout = 180000L)
    e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
    e2e_wait_for_step_status(driver, "lipidomics", "design_matrix", "complete", timeout = 180000L)
    info <- probeFolderB(file.path(app$base, "scripts", "lipidomics"))
    probeImport(driver, "lipidomics", info$folder)
    probeShow("PROJECT design_matrix.tab right after the import", file.path(app$base, "scripts", "lipidomics", "design_matrix.tab"))
    e2e_run_lipid_qc_finalize(driver, timeout = 240000L)
    e2e_wait_for_step_status(driver, "lipidomics", "quality_control", "complete", timeout = 240000L)
    e2e_run_lipid_normalization_export(driver, timeout = 300000L)
    e2e_wait_for_step_status(driver, "lipidomics", "normalization", "complete", timeout = 300000L)
    e2e_run_lipid_da(driver, expected_assays = unlist(lane$assays), timeout = 300000L)
    e2e_wait_for_step_status(driver, "lipidomics", "differential_analysis", "complete", timeout = 300000L)
    report <- tryCatch(probeSummary(driver, "lipidomics", info, "PROBE-lipid"), error = function(e) {
      probeSay("REPORT FAILED:", conditionMessage(e)); NULL })
    if (!is.null(report)) probeReport(report, info)
    probeFiles(app$base, "lipidomics", info)
  })
  expect_true(TRUE)
})
