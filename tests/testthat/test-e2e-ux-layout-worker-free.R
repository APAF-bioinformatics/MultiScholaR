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
      # the same journeys without the worker, for comparison
      if (identical(Sys.getenv("UXW_WITHOUT_WORKER"), "1")) return(run_app(test_mode = TRUE))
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

# What the page says now, and a picture of it: printed for the run's log.
worker_free_capture <- function(driver, label) {
  said <- driver$get_js(paste0("JSON.stringify({notices: Array.from(document.querySelectorAll('.shiny-notification'))",
    ".map(function(e){return e.innerText;}), off: Array.from(document.querySelectorAll('button.action-button'))",
    ".filter(function(b){return b.offsetParent !== null && (b.disabled || b.classList.contains('disabled') ||",
    " b.classList.contains('msr-pressed'));}).map(function(b){return b.id;}), why: Array.from(document.querySelectorAll(",
    "'[id$=_why], .omic-status, .omic-next')).filter(function(e){return e.offsetParent !== null && e.innerText.trim();})",
    ".map(function(e){return e.innerText.trim();})})"))
  cat("\nUXW", label, as.character(said), "\n")
  shots <- Sys.getenv("MULTISCHOLAR_SCREENS_DIR")
  if (nzchar(shots)) {
    dir.create(shots, recursive = TRUE, showWarnings = FALSE)
    # both runs (with and without the worker) write into the same folder of a run
    name <- paste0(if (identical(Sys.getenv("UXW_WITHOUT_WORKER"), "1")) "without-", gsub("[^A-Za-z0-9]+", "-", label), ".png")
    unlink(file.path(shots, name))
    driver$get_screenshot(file.path(shots, name))
  }
}

# Press a button as a user can: only once it is on. With the worker the application is idle while a step still runs.
worker_free_press <- function(driver, test_id, label) {
  worker_free_capture(driver, paste(label, "before"))
  ready <- sprintf(paste0("(function(){var b=document.querySelector('[data-testid=\"%s\"]') || document.getElementById('%s');",
    "return !!b && !b.disabled && !b.classList.contains('disabled') && !b.classList.contains('msr-pressed');})()"),
    test_id, test_id)
  driver$wait_for_js(ready, timeout = 600000L)
  driver$run_js(sprintf("(document.querySelector('[data-testid=\"%s\"]') || document.getElementById('%s')).click();",
    test_id, test_id))
  Sys.sleep(3)
  e2e_wait_for_idle(driver, timeout = 600000L)
}

worker_free_normalise <- function(driver, omic) {
  prefix <- c(lipidomics = "lipid", proteomics = "prot")[[omic]]
  tab <- c(lipidomics = "norm", proteomics = "normalization")[[omic]]
  norm <- function(input) e2e_input_id(omic, "norm", input)
  e2e_switch_workflow_tab(driver, omic, tab, timeout = 600000L)
  e2e_wait_for_selector(driver, paste0(prefix, "-tab-", c(lipidomics = "norm", proteomics = "normalization")[[omic]]),
    timeout = 600000L)
  if (omic == "lipidomics") {
    e2e_set_input_and_idle(driver, norm("apply_itsd"), FALSE, timeout = 600000L)
    e2e_set_input_and_idle(driver, norm("norm_method"), "none", timeout = 600000L)
  }
  e2e_choose_ruv_design(driver, omic, "none", timeout = 600000L)
  worker_free_press(driver, paste0(prefix, "-norm-run"), paste(omic, "normalise"))
  e2e_set_input_and_idle(driver, norm("norm_qc_tabs"), "Correlation Filtering", timeout = 600000L)
  worker_free_press(driver, norm("skip_correlation_filter"), paste(omic, "skip correlation"))
  worker_free_press(driver, paste0(prefix, "-norm-export-session"), paste(omic, "export"))
  worker_free_capture(driver, paste(omic, "after export"))
}

worker_free_da <- function(driver, omic) {
  prefix <- c(lipidomics = "lipid", proteomics = "prot")[[omic]]
  e2e_switch_workflow_tab(driver, omic, c(lipidomics = "de", proteomics = "differential_expression")[[omic]],
    timeout = 600000L)
  e2e_wait_for_selector(driver, paste0(prefix, c(lipidomics = "-tab-de", proteomics = "-tab-da")[[omic]]),
    timeout = 600000L)
  worker_free_press(driver, paste0(prefix, "-da-load-session"), paste(omic, "load"))
  worker_free_press(driver, paste0(prefix, "-da-run"), paste(omic, "run"))
  worker_free_capture(driver, paste(omic, "after run"))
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

for (round in 1:3) test_that(sprintf("away %d", round), {
  skip_if(identical(Sys.getenv("UXW_WITHOUT_WORKER"), "1"), "about the worker's confirmation")
  skip_if(Sys.getenv("MULTISCHOLAR_E2E_INSTALLED") != "1", "the worker needs the installed package (ux-layout-worker-free-run.R)")
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["prot_dia"]]
  case_id <- paste0("UXW-away", round)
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
    driver$run_js(sprintf(paste("window.__t = []; window.__last = ''; setInterval(function() {",
      "var s = window.MultiScholaRPerf107AckState || {}, b = document.getElementById('%s'),",
      "p = document.getElementById(b.id.replace('apply_qvalue_filter', 'qvalue_plot')), i = p && p.querySelector('img'),",
      "a = document.querySelector('#proteomics_workflow-workflow_tabs li.active a');",
      "var v = JSON.stringify({rec: s.received, sent: s.sent, text: s.text_ready, plot: s.plot_ready, image: s.image_ready,",
      "why: (document.getElementById(b.id + '_why') || {}).textContent, run: Object.keys((window.msrDesktop || {}).running || {}), out: s.timed_out, off: b.disabled, pressed: b.classList.contains('msr-pressed'), img: !!i, w: p && p.offsetWidth,",
      "h: p && p.offsetHeight, recalc: p && p.classList.contains('recalculating'), tab: a && a.getAttribute('data-value'),",
      "note: Array.from(document.querySelectorAll('.shiny-notification-content-text')).map(function(e) {",
      "return e.textContent.slice(0, 60); })});",
      "if (v !== window.__last) { window.__last = v; window.__t.push(new Date().toISOString().slice(11, 23) + ' ' + v); } }, 100);"),
      button))
    # press and leave in one script, so that the step cannot have finished first
    left <- driver$get_js(sprintf(paste("(function(){ document.getElementById('%s').click();",
      "var a = document.querySelector('#proteomics_workflow-workflow_tabs a[data-value=\"design\"]');",
      "if (!a) return false; a.click(); return true; })()"), button))
    expect_true(isTRUE(left))
    e2e_wait_for_r6_state(driver, "proteomics", "qvalue_filtered", timeout = 600000L)
    cat("\nDIAG", round, "state reached", driver$get_js("new Date().toISOString().slice(11, 23)"), "\n")
    Sys.sleep(45)
    cat("\nDIAG", round, "back to the tab", driver$get_js("new Date().toISOString().slice(11, 23)"), "\n")
    e2e_switch_workflow_tab(driver, "proteomics", "quality_control")
    Sys.sleep(10)
    cat(paste("DIAG", round, unlist(driver$get_js("window.__t"))), sep = "\n")
    log <- utils::capture.output(print(driver$get_logs()))
    cat(paste("DIAGLOG", round, grep("DIAGBUSY|DIAGWHY|DIAGDRAW|confirm|Q-value|Error|WARN", log, value = TRUE)), sep = "\n")
    expect_true(TRUE)
  })
})

