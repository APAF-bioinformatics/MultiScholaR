library(testthat)
test_that("PROBE proteomics LFQ: what the report and files hold after a changed-design folder import", {
  skip_if_no_e2e_browser()
  PROBE_CASE <<- "prot_lfq"
  lane <- read_e2e_manifest()[["prot_lfq"]]
  app <- probeDriver("PROBE-prot", "tile-proteomics")
  driver <- app$driver
  e2e_with_failure_artifacts(driver, "PROBE-prot", {
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, "PROBE-prot", app$root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(e2e_proteomics_project_paths(app$root, "PROBE-prot"))
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
    e2e_complete_prot_design_from_manifest(driver, lane, timeout = 180000L)
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 180000L)
    info <- probeFolderB(file.path(app$base, "scripts", "proteomics"))
    probeImport(driver, "proteomics", info$folder)
    probeShow("PROJECT design_matrix.tab right after the import", file.path(app$base, "scripts", "proteomics", "design_matrix.tab"))
    e2e_run_prot_protein_qc(driver, timeout = 240000L)
    e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 240000L)
    e2e_run_prot_normalization_export(driver, timeout = 300000L)
    e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 300000L)
    e2e_run_prot_da(driver, timeout = 300000L)
    e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 300000L)
    report <- tryCatch(probeSummary(driver, "proteomics", info, "PROBE-prot"), error = function(e) {
      probeSay("REPORT FAILED:", conditionMessage(e)); NULL })
    if (!is.null(report)) probeReport(report, info)
    probeFiles(app$base, "proteomics", info)
  })
  expect_true(TRUE)
})
