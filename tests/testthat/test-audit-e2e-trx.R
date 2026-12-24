library(testthat)

# KIT-097: the one transcriptomics browser journey (F13: one attempt, 1,800 s, the kit library; any skip is a failure).
# The 12-sample corpus is the KIT-040 generator's trx_edge_12, regenerated and hash-checked (trxDeclReference). The app
# is driven from the tile through import, design, QC, normalisation, DA and the summary's RUVIII export, save, copy and
# report; the report is the package's transcriptomics template (no stub is seeded).

.e2e_trx <- function(step, input) e2e_input_id("transcriptomics", step, input)

.e2e_trx_project_paths <- function(project_dir, experiment_label) {
  base_dir <- e2e_project_base_dir(project_dir, experiment_label)
  results <- file.path(base_dir, "results", "transcriptomics")
  list(base_dir = base_dir, source_dir = file.path(base_dir, "scripts", "transcriptomics"),
    results_summary_dir = file.path(base_dir, "results_summary", "transcriptomics"), da_output_dir = file.path(results, "da_genes"),
    publication_graphs_dir = file.path(results, "publication_graphs"), gene_qc_dir = file.path(results, "gene_qc"),
    integration_dir = file.path(base_dir, "integration"))
}

.e2e_trx_import <- function(driver, counts_file, timeout) {
  e2e_wait_for_selector(driver, "trx-tab-import", timeout = timeout)
  e2e_upload_file(driver, .e2e_trx("import", "assay1_file_std"), counts_file)
  e2e_wait_for_idle(driver, timeout = timeout)
  e2e_click_testid(driver, "trx-import-process", timeout = timeout)
}

.e2e_trx_design <- function(driver, design, timeout) {
  builder <- function(input) .e2e_trx("design", paste0("builder-", input))
  groups <- c("RPMI", "Sera")
  e2e_switch_workflow_tab(driver, "transcriptomics", "design", timeout = timeout)
  e2e_wait_for_selector(driver, "trx-tab-design", timeout = timeout)
  e2e_set_input_and_idle(driver, builder("main_tabs"), "Factors", timeout = timeout)
  for (group in groups) {
    e2e_set_input_and_idle(driver, builder("new_factor"), group, timeout = timeout)
    e2e_click_input_id(driver, builder("add_factor"), timeout = timeout)
  }
  e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = timeout)
  available <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = timeout)
  for (group in groups) {
    e2e_set_selectize_values(driver, builder("selected_runs"), e2e_match_available_values(design$Run[design$group == group], available), timeout = timeout)
    e2e_wait_for_input_id(driver, builder("replicate_start"), timeout = timeout)
    e2e_set_selectize_values(driver, builder("factor1_select"), group, timeout = timeout, multiple = FALSE)
    e2e_click_input_id(driver, builder("assign_metadata"), timeout = timeout)
  }
  e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = timeout)
  e2e_set_selectize_values(driver, builder("contrast_group1"), "Sera", timeout = timeout, multiple = FALSE)
  e2e_set_selectize_values(driver, builder("contrast_group2"), "RPMI", timeout = timeout, multiple = FALSE)
  e2e_click_input_id(driver, builder("add_contrast"), timeout = timeout)
  e2e_click_input_id(driver, builder("save_results"), timeout = timeout)
}

.e2e_trx_qc <- function(driver, timeout) {
  e2e_switch_workflow_tab(driver, "transcriptomics", "qc", timeout = timeout)
  e2e_wait_for_selector(driver, "trx-tab-qc", timeout = timeout)
  e2e_click_testid(driver, "trx-qc-apply-filter", timeout = timeout)
  e2e_wait_for_r6_state(driver, "transcriptomics", "trx_expression_filtered", timeout = timeout)
  e2e_set_input_and_idle(driver, .e2e_trx("qc", "trx_qc_tabs"), "Finalize QC", timeout = timeout)
  e2e_click_input_id(driver, .e2e_trx("qc", "s4_finalize-finalize_qc"), timeout = timeout)
}

.e2e_trx_summary <- function(driver, experiment_label, case_id, timeout) {
  e2e_switch_workflow_tab(driver, "transcriptomics", "summary", timeout = timeout)
  e2e_wait_for_selector(driver, "trx-tab-summary", timeout = timeout)
  e2e_click_testid(driver, "trx-summary-ruviii-export", timeout = timeout)
  e2e_wait_for_output_text(driver, .e2e_trx("summary", "ruviii_status"), "M = group", timeout = timeout)
  e2e_set_input_and_idle(driver, .e2e_trx("summary", "experiment_label"), experiment_label, timeout = timeout)
  e2e_set_input_and_idle(driver, .e2e_trx("summary", "description"), "KIT-097 transcriptomics browser journey", timeout = timeout)
  e2e_click_testid(driver, "trx-summary-save-args", timeout = timeout)
  e2e_click_testid(driver, "trx-summary-copy-publication", timeout = timeout)
  e2e_click_testid(driver, "trx-summary-generate-report", timeout = timeout)
  e2e_wait_for_selector(driver, "trx-summary-download-report", timeout = timeout)
  report <- e2e_get_download(driver, .e2e_trx("summary", "download_report"), artifact_dir = e2e_case_artifact_dir(case_id),
    filename = "transcriptomics_report.docx")
  e2e_click_testid(driver, "trx-summary-export-state", timeout = timeout)
  report
}


aud_trx <- function(tag, undo) {
  skip_if_no_e2e_browser(); skipWithoutTrxDeclReference()
  reference <- trxDeclReference("trx_edge_12")
  design <- utils::read.delim(file.path(reference$dir, "design_matrix.tab"), stringsAsFactors = FALSE)
  case_id <- paste0("AUD-trx-", tag); omic <- "transcriptomics"; timeout <- 300000L
  app <- aud_app(case_id, omic); driver <- app$driver
  paths <- .e2e_trx_project_paths(app$root, case_id)
  e2e_with_failure_artifacts(driver, case_id, {
    .e2e_trx_import(driver, file.path(reference$dir, "counts.tsv"), timeout)
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = timeout)
    .e2e_trx_design(driver, design, timeout)
    e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = timeout)
    if (undo) {
      e2e_switch_workflow_tab(driver, omic, "qc", timeout = timeout)
      e2e_click_testid(driver, "trx-qc-apply-filter", timeout = timeout)
      e2e_wait_for_r6_state(driver, omic, "trx_expression_filtered", timeout = timeout)
      e2e_click_input_id(driver, .e2e_trx("qc", "filter-revert_filter"), timeout = timeout)
      aud_gone(driver, omic, "trx_expression_filtered")
      e2e_set_input_and_idle(driver, .e2e_trx("qc", "trx_qc_tabs"), "Finalize QC", timeout = timeout)
      e2e_click_input_id(driver, .e2e_trx("qc", "s4_finalize-finalize_qc"), timeout = timeout)
    } else .e2e_trx_qc(driver, timeout)
    e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = timeout)
    e2e_switch_workflow_tab(driver, omic, "norm", timeout = timeout)
    e2e_click_testid(driver, "trx-norm-run", timeout = timeout)
    e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = timeout)
    e2e_switch_workflow_tab(driver, omic, "de", timeout = timeout)
    e2e_click_testid(driver, "trx-da-run", timeout = timeout)
    e2e_wait_for_step_status(driver, omic, "differential_analysis", "complete", timeout = timeout)
    e2e_switch_workflow_tab(driver, omic, "summary", timeout = timeout)
    e2e_set_input_and_idle(driver, .e2e_trx("summary", "experiment_label"), case_id, timeout = timeout)
    for (id in c("trx-summary-save-args", "trx-summary-copy-publication", "trx-summary-generate-report")) e2e_click_testid(driver, id, timeout = timeout)
    e2e_wait_for_selector(driver, "trx-summary-download-report", timeout = timeout)
    report <- e2e_get_download(driver, .e2e_trx("summary", "download_report"), artifact_dir = e2e_case_artifact_dir(case_id), filename = "report.docx")
    aud_print(report, paths$source_dir, case_id)
    expect_true(file.exists(report))
  })
}
test_that("trx full", aud_trx("full", FALSE))
test_that("trx filter undone", aud_trx("undone", TRUE))
