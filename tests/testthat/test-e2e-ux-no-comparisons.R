library(testthat)

# A proteomics design saved without comparisons: every pair of groups is compared; the analysis page, the copied
# contrasts table and the report say so.

test_that("UXN MaxQuant LFQ: a design saved without comparisons is said on the page, in the copy and in the report", {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["prot_lfq"]]
  case_id <- "UXN-lfq"
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  paths <- e2e_proteomics_project_paths(root, case_id)
  base <- e2e_project_base_dir(root, case_id)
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
    e2e_set_input_and_idle(driver, norm("ruv_mode"), "skip", timeout = 120000L)
    e2e_click_testid(driver, "prot-norm-run", timeout = 120000L)
    e2e_wait_for_r6_state(driver, "proteomics", "normalized", timeout = 240000L)
    e2e_set_input_and_idle(driver, norm("norm_qc_tabs"), "Correlation Filtering", timeout = 240000L)
    e2e_click_input_id(driver, norm("skip_correlation_filter"), timeout = 120000L)
    e2e_wait_for_r6_state(driver, "proteomics", "correlation_filtered", timeout = 120000L)
    e2e_wait_for_idle(driver, timeout = 120000L)
    e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
    e2e_wait_for_selector(driver, "prot-tab-da", timeout = 240000L)
    e2e_click_da_run(driver, "proteomics")
    e2e_click_optional_input_id(driver, e2e_input_id("proteomics", "da", "acknowledge_qvalue_warning"), timeout = 240000L)
    e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 240000L)
    listed <- text_of(e2e_input_id("proteomics", "da", "contrasts_display"))
    cat("UXN analysis page comparisons:", gsub("\n", " | ", listed), "\n")
    expect_match(listed, "The design was saved without comparisons, so every pair of groups is compared (1 comparison).",
      fixed = TRUE)

    e2e_switch_workflow_tab(driver, "proteomics", "session_summary")
    e2e_wait_for_selector(driver, "prot-tab-session-summary", timeout = 120000L)
    e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "summary", "experiment_label"), case_id, timeout = 60000L)
    e2e_seed_report_template(lane, base)
    file.copy(system.file("reports", "proteomics", lane$report_template, package = "MultiScholaR"),
      file.path(base, "scripts", "proteomics", lane$report_template), overwrite = TRUE)
    e2e_click_summary_action(driver, "proteomics", "save_workflow_args")
    e2e_wait_for_idle(driver, timeout = 240000L)
    e2e_click_summary_action(driver, "proteomics", "copy_publication")
    copy_id <- e2e_input_id("proteomics", "summary", "copy_status")
    e2e_wait_for_js(driver, sprintf("((document.getElementById(%s)||{}).textContent||'').length>0",
      jsonlite::toJSON(copy_id, auto_unbox = TRUE)), timeout = 240000L)
    e2e_wait_for_idle(driver, timeout = 240000L)
    status <- text_of(copy_id)
    cat("UXN copy status:", status, "\n")
    expect_match(status, "Files copied to publication directory successfully [OK]", fixed = TRUE)
    table <- utils::read.delim(file.path(paths$results_summary_dir, "Study_report", "contrasts_tbl.tab"))
    expect_identical(nrow(table), 1L)
    expect_identical(table$chosen_by, "every pair of groups (the design was saved without comparisons)")
    e2e_click_summary_action(driver, "proteomics", "generate_report")
    deadline <- Sys.time() + 600
    reports <- function() list.files(paths$results_summary_dir, "[.]docx$", full.names = TRUE, recursive = TRUE)
    while (!length(reports()) && Sys.time() < deadline) Sys.sleep(2)
    expect_gt(length(reports()), 0L)
    e2e_wait_for_idle(driver, timeout = 240000L)
    unpacked <- tempfile("uxn-docx-")
    utils::unzip(reports()[[1L]], files = "word/document.xml", exdir = unpacked)
    body <- gsub("<[^>]+>", "", paste(readLines(file.path(unpacked, "word", "document.xml"), warn = FALSE,
      encoding = "UTF-8"), collapse = ""))
    said <- regmatches(body, regexpr("Differential abundance analysis of proteins was performed[^.]*[.]", body))
    cat("UXN report:", said, "\n")
    expect_true(any(grepl("for every pair of groups, because the design was saved without comparisons (1 comparison:",
      said, fixed = TRUE)))
  })
})
