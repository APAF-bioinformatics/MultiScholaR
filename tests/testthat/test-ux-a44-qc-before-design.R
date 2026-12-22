# UX review A44: Quality Control before the design is saved must not show Apply buttons with nothing behind them,
# and before import must not show another route's steps. The probe reads the QC tab's DOM at three points of the
# DIA lane (after setup, after import, after the design) and fails with what it found.
library(testthat)

ux_a44_probe <- function(driver) {
  # Shiny keeps an output of a hidden tab unrendered: open the QC tab first, as a tester would.
  opened <- e2e_call_driver_method(driver, "get_js", script = "(function(){var tabs=document.getElementById('proteomics_workflow-workflow_tabs');var t=tabs && tabs.querySelector('a[data-value=\"qc\"]');if(!t){return false;}t.click();return true;})()")
  Sys.sleep(3)
  e2e_wait_for_idle(driver, timeout = 60000L)
  script <- "(function(){
    var slot = document.querySelector('[id$=\"dynamic_qc_tabs\"]');
    if (!slot) return {slot: false};
    var tabs = Array.prototype.map.call(slot.querySelectorAll('a[data-toggle=\"tab\"], a[data-bs-toggle=\"tab\"]'), function(a){return a.textContent.trim();});
    var apply = Array.prototype.map.call(slot.querySelectorAll('button[id*=\"apply_\"], a[id*=\"apply_\"]'), function(b){return b.id;});
    return {slot: true, opened: true, visible: slot.offsetParent !== null, text: slot.textContent.replace(/\\s+/g, ' ').trim().slice(0, 300), tabs: tabs, apply: apply};
  })()"
  e2e_call_driver_method(driver, "get_js", script = script)
}

for (lane_id in c("prot_dia", "prot_dia_limpa")) test_that(paste("A44 the QC tab shows no steps and no Apply buttons before the design is saved:", lane_id), {
  skip_if_no_e2e_browser()
  case_id <- paste0("UX-A44-qc-before-design-", lane_id)
  lane <- read_e2e_manifest()[[lane_id]]
  project_root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(project_root, recursive = TRUE, showWarnings = FALSE)
  paths <- e2e_proteomics_project_paths(project_root, case_id)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  on.exit(e2e_stop_driver(driver), add = TRUE)

  e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
  e2e_select_omics(driver, "proteomics", assert_digest = TRUE, timeout = 60000L)
  e2e_complete_project_setup(driver, case_id, project_root, timeout = 60000L)
  e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
  e2e_assert_project_dirs_exist(paths)

  before_import <- ux_a44_probe(driver)
  e2e_switch_workflow_tab(driver, "proteomics", "setup_import")
  e2e_upload_lane_inputs(driver, lane)
  e2e_click_process_import(driver, "proteomics")
  e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
  before_design <- ux_a44_probe(driver)
  message("A44 probe before import: ", jsonlite::toJSON(before_import, auto_unbox = TRUE))
  message("A44 probe before design: ", jsonlite::toJSON(before_design, auto_unbox = TRUE))

  expect_length(before_import$apply %||% character(), 0L)
  expect_length(before_import$tabs %||% character(), 0L)
  expect_length(before_design$apply %||% character(), 0L)
  expect_length(before_design$tabs %||% character(), 0L)
})
