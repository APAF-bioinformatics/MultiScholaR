# With the background worker (as the installed app runs) a step is over only once the browser has confirmed what it
# shows. A page that hides an awaited output holds every button until the wait runs out. Here a differential analysis
# with the worker, for proteomics (confirmed by the browser) and lipids (the shared page of the other omics): the
# buttons are free within 10 seconds of the finished step and no confirmation was missed.
library(testthat)

worker_free_driver <- function(case_id) {
  project <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
  app <- local({
    app_project_dir <- project
    function() {
      setwd(app_project_dir)
      options(multischolar.test_mode = TRUE, multischolar.workflow_launcher = "process")
      library(MultiScholaR)
      application <- MultiScholaR:::WorkflowExecutionApplication$new()
      directory <- tempfile("application-")
      dir.create(directory)
      application$config <- MultiScholaR:::workflowProcessApplicationConfig(directory, FALSE, 0L)
      application$pid <- Sys.getpid()
      run_app(test_mode = TRUE, workflow_execution = application)
    }
  })
  shinytest2::AppDriver$new(app_dir = app, name = case_id, seed = 20260428L, timeout = 90000L, load_timeout = 180000L,
    width = 1366L, height = 768L, options = list(multischolar.test_mode = TRUE, shiny.testmode = TRUE))
}

# the run button is off and marked while its step holds the application
worker_free_expect <- function(driver, omic) {
  id <- e2e_input_id(omic, "da", "run_da_analysis")
  driver$wait_for_js(sprintf(
    "(function(){var b=document.getElementById('%s'); return !!b && !b.disabled && !b.classList.contains('msr-pressed');})()",
    id), timeout = 10000L)
  log <- utils::capture.output(print(driver$get_logs()))
  expect_false(any(grepl("did not confirm", log, fixed = TRUE)), info = omic)
}

test_that("proteomics with the worker: the buttons are free after the steps and the differential analysis", {
  skip_if(Sys.getenv("MULTISCHOLAR_E2E_INSTALLED") != "1", "the worker needs the installed package (ux-layout-worker-free-run.R)")
  skip_if_no_e2e_browser()
  lane_id <- "prot_dia"
  lane <- read_e2e_manifest()[[lane_id]]
  case_id <- "UXW-prot"
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- e2e_proteomics_project_paths(root, case_id)
  driver <- worker_free_driver(case_id)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
    e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 180000L)
    e2e_run_prot_dia_qc(driver, timeout = 600000L)
    e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 600000L)
    e2e_run_prot_normalization_export(driver, timeout = 900000L)
    e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 900000L)
    e2e_run_prot_da(driver, timeout = 600000L)
    e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 600000L)
    worker_free_expect(driver, "proteomics")
    expect_true(isTRUE(driver$get_js("window.MultiScholaRPerf107AckState.sent === true")))
  })
})

test_that("lipidomics with the worker: the buttons are free after the differential analysis", {
  skip_if(Sys.getenv("MULTISCHOLAR_E2E_INSTALLED") != "1", "the worker needs the installed package (ux-layout-worker-free-run.R)")
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["lipid_canonical"]]
  case_id <- "UXW-lipid"
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  e2e_lipidomics_project_paths(root, case_id)
  driver <- worker_free_driver(case_id)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "tile-lipidomics", timeout = 60000L)
    e2e_select_omics(driver, "lipidomics", assert_digest = TRUE, timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "lipid-tab-import", timeout = 60000L)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, "lipidomics")
    e2e_wait_for_step_status(driver, "lipidomics", "setup_import", "complete", timeout = 180000L)
    e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
    e2e_wait_for_step_status(driver, "lipidomics", "design_matrix", "complete", timeout = 180000L)
    e2e_run_lipid_qc_finalize(driver, timeout = 600000L)
    e2e_wait_for_step_status(driver, "lipidomics", "quality_control", "complete", timeout = 600000L)
    e2e_run_lipid_normalization_export(driver, timeout = 600000L)
    e2e_wait_for_step_status(driver, "lipidomics", "normalization", "complete", timeout = 600000L)
    e2e_run_lipid_da(driver, expected_assays = unlist(lane$assays), timeout = 600000L)
    e2e_wait_for_step_status(driver, "lipidomics", "differential_analysis", "complete", timeout = 600000L)
    worker_free_expect(driver, "lipidomics")
  })
})

# The step's figure is on a tab that is no longer open when the worker finishes: it is still confirmed. Without the
# awaited outputs drawn while hidden, the browser never confirms and every button is held until the wait runs out.
test_that("proteomics with the worker: a step confirmed although another tab is opened before it finishes", {
  skip_if(Sys.getenv("MULTISCHOLAR_E2E_INSTALLED") != "1", "the worker needs the installed package (ux-layout-worker-free-run.R)")
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["prot_dia"]]
  case_id <- "UXW-away"
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- e2e_proteomics_project_paths(root, case_id)
  driver <- worker_free_driver(case_id)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
    e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 180000L)
    e2e_switch_workflow_tab(driver, "proteomics", "quality_control")
    e2e_wait_for_selector(driver, "prot-tab-qc", timeout = 120000L)
    qc <- function(input) e2e_input_id("proteomics", "qc", input)
    e2e_set_input_and_idle(driver, qc("qc_tabs_lfq"), "Peptide QC", timeout = 120000L)
    e2e_set_input_and_idle(driver, qc("peptide_qc-peptide_filter_tabs"), "Q-Value Filter", timeout = 120000L)
    button <- qc("peptide_qc-qvalue_filter-apply_qvalue_filter")
    driver$wait_for_js(sprintf("!!document.getElementById('%s') && !document.getElementById('%s').disabled",
      button, button), timeout = 120000L)
    seen <- driver$get_js("(window.MultiScholaRPerf107AckState || {received: 0}).received")
    # press and leave in one script, so that the step cannot have finished first
    left <- driver$get_js(sprintf(paste("(function(){ document.getElementById('%s').click();",
      "var a = document.querySelector('#proteomics_workflow-workflow_tabs a[data-value=\"design\"]');",
      "if (!a) return false; a.click(); return true; })()"), button))
    expect_true(isTRUE(left))
    e2e_wait_for_r6_state(driver, "proteomics", "qvalue_filtered", timeout = 600000L)
    driver$wait_for_js(sprintf(paste("(function(){ var s = window.MultiScholaRPerf107AckState, b =",
      "document.getElementById('%s'); return !!s && s.received > %d && s.sent === true && !b.disabled &&",
      "!b.classList.contains('msr-pressed'); })()"), button, as.integer(seen)), timeout = 10000L)
    expect_false(isTRUE(driver$get_js(sprintf("document.getElementById('%s').offsetParent !== null", button))))
    log <- utils::capture.output(print(driver$get_logs()))
    expect_false(any(grepl("did not confirm", log, fixed = TRUE)))
  })
})
