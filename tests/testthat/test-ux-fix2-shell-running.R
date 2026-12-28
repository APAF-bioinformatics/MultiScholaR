# UX audit, round two, lane "shell", G1-41: Start Analysis pressed while a step runs, and while further steps wait.
# The question must appear, stay until the user answers it, and the second button must work while a step runs.

uxf6Js <- function(driver, code) tryCatch(driver$get_js(code), error = function(e) NA)
uxf6Wait <- function(driver, code, seconds) {
  end <- Sys.time() + seconds
  repeat {
    if (isTRUE(uxf6Js(driver, code))) return(TRUE)
    if (Sys.time() > end) return(FALSE)
    Sys.sleep(0.5)
  }
}
uxf6Open <- "(document.getElementById('shiny-modal') || {textContent: ''}).textContent.indexOf('is open, in') >= 0"
uxf6State <- paste0("(document.documentElement.classList.contains('shiny-busy') ? 'busy' : 'idle') + ' | ' + ",
  "Array.from(document.querySelectorAll('.shiny-notification')).map(function(n) { return n.innerText.slice(0, 80); }).join(' / ')")
# Quiet: not busy and no progress for 30 seconds in a row.
uxf6Quiet <- function(driver, seconds = 600) {
  end <- Sys.time() + seconds
  since <- Sys.time()
  while (Sys.time() < end) {
    busy <- uxf6Js(driver, paste0("document.documentElement.classList.contains('shiny-busy') || ",
      "!!document.querySelector('.shiny-progress-container, .shiny-progress-notification')"))
    if (!isFALSE(busy)) since <- Sys.time()
    if (difftime(Sys.time(), since, units = "secs") > 30) return(TRUE)
    Sys.sleep(1)
  }
  FALSE
}
# Press the steps and, at once, Start Analysis; then wait for the steps and look at the question again.
uxf6AskDuring <- function(driver, what, buttons) {
  started <- Sys.time()
  press <- paste(sprintf("document.getElementById('%s').click();", buttons), collapse = " ")
  driver$run_js(paste0(press, " document.querySelector('.sidebar-menu a[data-value=\"home\"]').click(); ",
    "document.getElementById('start_analysis').click();"))
  shown <- uxf6Wait(driver, uxf6Open, 600)
  message("UXF6 ", what, " | question ", shown, " after ", round(as.numeric(difftime(Sys.time(), started, units = "secs")), 1),
    " s | ", uxf6Js(driver, uxf6State))
  expect_true(shown, info = what)
  quiet <- uxf6Quiet(driver)
  Sys.sleep(10)
  message("UXF6 ", what, " | steps quiet ", quiet, " after ", round(as.numeric(difftime(Sys.time(), started, units = "secs")), 1),
    " s | question still open ", uxf6Js(driver, uxf6Open), " | ", uxf6Js(driver, uxf6State))
  expect_true(isTRUE(uxf6Js(driver, uxf6Open)), info = paste(what, "- the question after the steps"))
  driver$run_js("var b = document.querySelector('#shiny-modal [data-dismiss=modal]'); if (b) b.click();")
  Sys.sleep(2)
}
uxf6Project <- function(driver, omic, lane_id, root) {
  lane <- read_e2e_manifest()[[lane_id]]
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, assert_digest = TRUE, timeout = 60000L)
  e2e_complete_project_setup(driver, "running", root, timeout = 60000L)
  e2e_wait_for_selector(driver, if (omic == "proteomics") "prot-tab-setup" else "metab-tab-import", timeout = 60000L)
  e2e_upload_lane_inputs(driver, lane)
  e2e_click_process_import(driver, omic)
  lane
}

test_that("G1-41: Start Analysis pressed with two proteomics steps pressed just before it", {
  skip_if_no_e2e_browser()
  root <- withr::local_tempdir()
  driver <- e2e_new_app_driver("ux-fix2-shell-running-queued", launch_surface = "run_app", timeout = 90000L, load_timeout = 240000L)
  withr::defer(driver$stop())
  lane <- uxf6Project(driver, "proteomics", "prot_dia", root)
  e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
  e2e_complete_prot_design_from_manifest(driver, lane, timeout = 180000L)
  e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 180000L)
  e2e_switch_workflow_tab(driver, "proteomics", "quality_control")
  e2e_wait_for_selector(driver, "prot-tab-qc", timeout = 60000L)
  Sys.sleep(5)
  qc <- function(input) e2e_input_id("proteomics", "qc", input)
  uxf6AskDuring(driver, "proteomics two QC steps",
    c(qc("peptide_qc-qvalue_filter-apply_qvalue_filter"), qc("peptide_qc-rollup-apply_rollup")))
})

test_that("G1-41: Start Analysis pressed while proteomics normalisation and analysis run; another project from there", {
  skip_if_no_e2e_browser()
  root <- withr::local_tempdir()
  driver <- e2e_new_app_driver("ux-fix2-shell-running-prot", launch_surface = "run_app", timeout = 90000L, load_timeout = 240000L)
  withr::defer(driver$stop())
  lane <- uxf6Project(driver, "proteomics", "prot_dia", root)
  e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
  e2e_complete_prot_design_from_manifest(driver, lane, timeout = 180000L)
  e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 180000L)
  e2e_run_prot_dia_qc(driver, timeout = 240000L)
  e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 240000L)
  e2e_run_prot_dia_normalization_export(driver, timeout = 240000L)
  e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 240000L)
  run <- driver$get_js("(document.querySelector('[data-testid=\"prot-norm-run\"]') || {}).id || ''")
  expect_true(nzchar(run))
  uxf6AskDuring(driver, "proteomics normalisation", run)
  # The second button while the step runs: a fresh page, and the stopped step writes nothing afterwards.
  driver$run_js(sprintf(paste0("document.getElementById('%s').click(); ",
    "document.querySelector('.sidebar-menu a[data-value=\"home\"]').click(); document.getElementById('start_analysis').click();"), run))
  expect_true(uxf6Wait(driver, uxf6Open, 600))
  message("UXF6 another project while running | ", uxf6Js(driver, uxf6State))
  driver$run_js("window.msrOldPage = true; document.getElementById('start_other_project').click();")
  expect_true(uxf6Wait(driver, paste0("!window.msrOldPage && !!(window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected()) ",
    "&& !!document.getElementById('lipidomics_box')"), 240))
  files <- function() {
    all <- list.files(root, recursive = TRUE, full.names = TRUE)
    stats::setNames(unname(tools::md5sum(all)), all)
  }
  before <- files()
  Sys.sleep(90)
  expect_identical(files(), before)
})

test_that("G1-41: Start Analysis pressed while metabolomics quality control and normalisation run", {
  skip_if_no_e2e_browser()
  root <- withr::local_tempdir()
  driver <- e2e_new_app_driver("ux-fix2-shell-running-metab", launch_surface = "run_app", timeout = 90000L, load_timeout = 240000L)
  withr::defer(driver$stop())
  lane <- uxf6Project(driver, "metabolomics", "metab_lc", root)
  e2e_wait_for_step_status(driver, "metabolomics", "setup_import", "complete", timeout = 180000L)
  e2e_complete_metab_design_from_manifest(driver, lane, timeout = 180000L)
  e2e_wait_for_step_status(driver, "metabolomics", "design_matrix", "complete", timeout = 180000L)
  e2e_switch_workflow_tab(driver, "metabolomics", "qc", timeout = 60000L)
  e2e_wait_for_selector(driver, "metab-tab-qc", timeout = 60000L)
  Sys.sleep(5)
  # No filter has been applied, so Finalize QC first asks; the finalise starts with the answer.
  driver$run_js(sprintf("document.getElementById('%s').click();", e2e_input_id("metabolomics", "qc", "s4_finalize-finalize_qc")))
  anyway <- e2e_input_id("metabolomics", "qc", "s4_finalize-finalize_without_filter")
  expect_true(uxf6Wait(driver, sprintf("!!document.getElementById('%s')", anyway), 120))
  Sys.sleep(2)
  uxf6AskDuring(driver, "metabolomics finalise QC", anyway)
  e2e_wait_for_step_status(driver, "metabolomics", "quality_control", "complete", timeout = 180000L)
  norm <- function(input) e2e_input_id("metabolomics", "norm", input)
  e2e_switch_workflow_tab(driver, "metabolomics", "norm", timeout = 60000L)
  e2e_wait_for_selector(driver, "metab-tab-norm", timeout = 60000L)
  e2e_set_input_and_idle(driver, norm("apply_itsd"), FALSE, timeout = 60000L)
  e2e_set_input_and_idle(driver, norm("norm_method"), "median", timeout = 60000L)
  e2e_choose_ruv_design(driver, "metabolomics", "groups_all_features", timeout = 60000L)
  run <- driver$get_js("(document.querySelector('[data-testid=\"metab-norm-run\"]') || {}).id || ''")
  expect_true(nzchar(run))
  uxf6AskDuring(driver, "metabolomics normalisation", run)
})
