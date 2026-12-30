library(testthat)
for (expression in parse(testthat::test_path("test-e2e-trx-journey.R"))) {
  if (is.call(expression) && identical(expression[[1L]], as.name("<-"))) eval(expression)
}
test_that("PROBE RNA: what the report and files hold after a changed-design folder import", {
  skip_if_no_e2e_browser()
  skipWithoutTrxDeclReference()
  PROBE_CASE <<- "rna"
  reference <- trxDeclReference("trx_edge_12")
  design <- utils::read.delim(file.path(reference$dir, "design_matrix.tab"), stringsAsFactors = FALSE)
  app <- probeDriver("PROBE-rna", "tile-transcriptomics")
  driver <- app$driver
  timeout <- 300000L
  e2e_with_failure_artifacts(driver, "PROBE-rna", {
    e2e_select_omics(driver, "transcriptomics", timeout = 60000L)
    e2e_complete_project_setup(driver, "PROBE-rna", app$root, timeout = 60000L)
    .e2e_trx_import(driver, file.path(reference$dir, "counts.tsv"), timeout)
    e2e_wait_for_step_status(driver, "transcriptomics", "setup_import", "complete", timeout = timeout)
    .e2e_trx_design(driver, design, timeout)
    e2e_wait_for_step_status(driver, "transcriptomics", "design_matrix", "complete", timeout = timeout)
    info <- probeFolderB(file.path(app$base, "scripts", "transcriptomics"))
    probeImport(driver, "transcriptomics", info$folder)
    probeShow("PROJECT design_matrix.tab right after the import", file.path(app$base, "scripts", "transcriptomics", "design_matrix.tab"))
    .e2e_trx_qc(driver, timeout)
    e2e_wait_for_step_status(driver, "transcriptomics", "quality_control", "complete", timeout = timeout)
    e2e_switch_workflow_tab(driver, "transcriptomics", "norm", timeout = timeout)
    e2e_click_testid(driver, "trx-norm-run", timeout = timeout)
    e2e_wait_for_step_status(driver, "transcriptomics", "normalization", "complete", timeout = timeout)
    e2e_switch_workflow_tab(driver, "transcriptomics", "de", timeout = timeout)
    e2e_click_testid(driver, "trx-da-run", timeout = timeout)
    e2e_wait_for_step_status(driver, "transcriptomics", "differential_analysis", "complete", timeout = timeout)
    report <- tryCatch(.e2e_trx_summary(driver, "PROBE-rna", "PROBE-rna", timeout), error = function(e) {
      probeSay("REPORT FAILED:", conditionMessage(e)); NULL })
    if (!is.null(report)) probeReport(report, info)
    probeFiles(app$base, "transcriptomics", info)
  })
  expect_true(TRUE)
})
