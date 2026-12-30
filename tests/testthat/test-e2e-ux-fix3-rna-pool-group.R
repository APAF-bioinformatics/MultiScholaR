library(testthat)

# The app, RNA with two pooled samples in a group of their own: marked as pooled, the differential expression runs and the
# results are copied to the publication folder. Made-up data only.

for (expr in parse(testthat::test_path("test-e2e-trx-journey.R"))) {
  if (is.call(expr) && identical(expr[[1L]], as.name("<-"))) eval(expr)
}

test_that("E2E RNA with a pool group: differential expression, report and Copy", {
  skip_if_no_e2e_browser()
  skipWithoutTrxDeclReference()
  reference <- trxDeclReference("trx_edge_12")
  dir <- withr::local_tempdir()
  counts <- utils::read.delim(file.path(reference$dir, "counts.tsv"), check.names = FALSE)
  design <- utils::read.delim(file.path(reference$dir, "design_matrix.tab"), stringsAsFactors = FALSE)
  counts$Pool_1 <- counts[[design$Run[design$group == "RPMI"][[1L]]]] + 1L
  counts$Pool_2 <- counts[[design$Run[design$group == "Sera"][[1L]]]] + 1L
  utils::write.table(counts, file.path(dir, "counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  runs <- c(lapply(c(RPMI = "RPMI", Sera = "Sera"), function(group) design$Run[design$group == group]),
    list(Pool = c("Pool_1", "Pool_2")))
  case_id <- "E2E-RNA-pool-group"
  project_root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(project_root, recursive = TRUE, showWarnings = FALSE)
  paths <- .e2e_trx_project_paths(project_root, case_id)
  timeout <- 300000L
  builder <- function(input) .e2e_trx("design", paste0("builder-", input))
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  said <- function() paste(unlist(driver$get_js("window.__seen")), collapse = " | ")
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "tile-transcriptomics", timeout = 60000L)
    e2e_select_omics(driver, "transcriptomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, project_root, timeout = 60000L)
    .e2e_trx_import(driver, file.path(dir, "counts.tsv"), timeout)
    e2e_wait_for_step_status(driver, "transcriptomics", "setup_import", "complete", timeout = timeout)
    e2e_switch_workflow_tab(driver, "transcriptomics", "design", timeout = timeout)
    e2e_wait_for_selector(driver, "trx-tab-design", timeout = timeout)
    driver$run_js(paste0("window.__seen=[]; new MutationObserver(function(){document.querySelectorAll(",
      "'.shiny-notification-content-text').forEach(function(e){var t=e.textContent.trim();",
      " if(t && window.__seen.indexOf(t)<0) window.__seen.push(t);});}).observe(document.body,",
      "{childList:true,subtree:true,characterData:true}); true"))
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Factors", timeout = timeout)
    for (group in names(runs)) {
      e2e_set_input_and_idle(driver, builder("new_factor"), group, timeout = timeout)
      e2e_click_input_id(driver, builder("add_factor"), timeout = timeout)
    }
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = timeout)
    available <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = timeout)
    for (group in names(runs)) {
      e2e_set_selectize_values(driver, builder("selected_runs"), e2e_match_available_values(runs[[group]], available),
        timeout = timeout)
      e2e_wait_for_input_id(driver, builder("replicate_start"), timeout = timeout)
      e2e_set_selectize_values(driver, builder("factor1_select"), group, timeout = timeout, multiple = FALSE)
      e2e_click_input_id(driver, builder("assign_metadata"), timeout = timeout)
    }
    e2e_set_selectize_values(driver, builder("sample_role_runs"), e2e_match_available_values(runs$Pool, available),
      timeout = timeout)
    e2e_set_input_and_idle(driver, builder("sample_role_type"), "pooled", timeout = timeout)
    e2e_click_input_id(driver, builder("set_sample_role"), timeout = timeout)
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = timeout)
    e2e_set_selectize_values(driver, builder("contrast_group1"), "Sera", timeout = timeout, multiple = FALSE)
    e2e_set_selectize_values(driver, builder("contrast_group2"), "RPMI", timeout = timeout, multiple = FALSE)
    e2e_click_input_id(driver, builder("add_contrast"), timeout = timeout)
    e2e_click_input_id(driver, builder("save_results"), timeout = timeout)
    e2e_wait_for_step_status(driver, "transcriptomics", "design_matrix", "complete", timeout = timeout)
    .e2e_trx_qc(driver, timeout)
    e2e_wait_for_step_status(driver, "transcriptomics", "quality_control", "complete", timeout = timeout)
    e2e_switch_workflow_tab(driver, "transcriptomics", "norm", timeout = timeout)
    e2e_choose_ruv_design(driver, "transcriptomics", "groups_all_features", timeout = timeout)
    e2e_click_testid(driver, "trx-norm-run", timeout = timeout)
    e2e_wait_for_step_status(driver, "transcriptomics", "normalization", "complete", timeout = timeout)
    e2e_switch_workflow_tab(driver, "transcriptomics", "de", timeout = timeout)
    e2e_click_testid(driver, "trx-da-run", timeout = timeout)
    e2e_wait_for_step_status(driver, "transcriptomics", "differential_analysis", "complete", timeout = timeout)
    report <- .e2e_trx_summary(driver, case_id, case_id, timeout)
    e2e_assert_file_nonempty(report)
    e2e_assert_no_error_notifications(driver)
    expect_no_match(said(), "empty group", fixed = TRUE)
  })
  saved <- utils::read.delim(file.path(paths$source_dir, "design_matrix.tab"), stringsAsFactors = FALSE)
  expect_identical(sort(saved$Run[saved$sample_role == "pooled"]), c("Pool_1", "Pool_2"))

  expect_true(file.exists(file.path(paths$results_summary_dir, "Publication_tables", "DA_results_transcriptomics.xlsx")))
  record <- jsonlite::read_json(file.path(paths$source_dir, "analysis_record.json"), simplifyVector = FALSE)
  expect_identical(record$analyses$differential_abundance$model$model, "edgeR_QL")
})
