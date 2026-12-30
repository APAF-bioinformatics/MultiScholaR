library(testthat)

# Throwaway (never merged): with the background worker, what the lipid Summary page says while the differential analysis
# runs again after the copy and the report were made.
for (e in parse(testthat::test_path("test-e2e-ux-layout-worker-free.R"))) {
  if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e)
}

test_that("lipid Summary during a second differential analysis with the worker", {
  skip_if(Sys.getenv("MULTISCHOLAR_E2E_INSTALLED") != "1", "installed package")
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["lipid_canonical"]]
  case_id <- "UXS-lipid"
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  e2e_lipidomics_project_paths(root, case_id)
  driver <- worker_free_driver(case_id)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "tile-lipidomics", timeout = 60000L)
    e2e_select_omics(driver, "lipidomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "lipid-tab-import", timeout = 60000L)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, "lipidomics")
    e2e_wait_for_step_status(driver, "lipidomics", "setup_import", "complete", timeout = 180000L)
    e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
    e2e_wait_for_step_status(driver, "lipidomics", "design_matrix", "complete", timeout = 180000L)
    e2e_run_lipid_qc_finalize(driver, timeout = 600000L)
    e2e_wait_for_step_status(driver, "lipidomics", "quality_control", "complete", timeout = 600000L)
    worker_free_normalise(driver, "lipidomics")
    e2e_wait_for_step_status(driver, "lipidomics", "normalization", "complete", timeout = 600000L)
    worker_free_da(driver, "lipidomics")
    e2e_wait_for_step_status(driver, "lipidomics", "differential_analysis", "complete", timeout = 600000L)
    look <- function() as.character(driver$get_js(paste0("(function(){var seen=function(q){return Array.from(",
      "document.querySelectorAll(q)).filter(function(e){return e.offsetParent!==null;}).map(function(e){return ",
      "e.innerText.replace(/\\s+/g,' ').trim();}).join(' / ');}; var f=Array.from(document.querySelectorAll(",
      "'.omic-frame[data-steps]')).filter(function(e){return e.offsetParent!==null;})[0]; return 'next=['+seen('.omic-next')+",
      "'] bar=['+seen('.omic-bar')+'] steps=['+(f?JSON.parse(f.getAttribute('data-steps')).map(function(s){return ",
      "s.name+':'+s.word;}).join('; '):'')+']';})()")))
    summary_tab <- function() e2e_switch_workflow_tab(driver, "lipidomics", "summary", timeout = 600000L)
    summary_tab()
    e2e_set_input_and_idle(driver, e2e_input_id("lipidomics", "summary", "experiment_label"), case_id, timeout = 120000L)
    e2e_seed_report_template(lane, e2e_project_base_dir(root, case_id))
    for (id in c("lipid-summary-save-args", "lipid-summary-copy-publication", "lipid-summary-generate-report")) {
      worker_free_press(driver, id, id)
      Sys.sleep(5)
      e2e_wait_for_idle(driver, timeout = 600000L)
    }
    Sys.sleep(15)
    cat("\nUXS before:", look(), "\n")
    e2e_switch_workflow_tab(driver, "lipidomics", "de", timeout = 600000L)
    ready <- "(function(){var b=document.querySelector('[data-testid=\"lipid-da-run\"]'); return !!b && !b.disabled && !b.classList.contains('disabled');})()"
    driver$wait_for_js(ready, timeout = 600000L)
    # press and go to Summary in one script, so that the run cannot have finished first
    driver$run_js(paste0("window.__uxs=[]; window.__uxsLook=function(){var seen=function(q){return Array.from(",
      "document.querySelectorAll(q)).filter(function(e){return e.offsetParent!==null;}).map(function(e){return ",
      "e.innerText.replace(/\\s+/g,' ').trim();}).join(' / ');}; var t=seen('.omic-next')+' || '+seen('.omic-bar');",
      "if(window.__uxs.length===0||window.__uxs[window.__uxs.length-1].t!==t){window.__uxs.push({at:Date.now(),t:t});}};",
      "document.querySelector('[data-testid=\"lipid-da-run\"]').click(); var a=Array.from(document.querySelectorAll(",
      "'a[data-value=\"summary\"]')).filter(function(x){return x.offsetParent!==null;})[0]; if(a){a.click();}",
      "window.__uxsTimer=setInterval(window.__uxsLook,100);"))
    for (i in 1:8) {
      Sys.sleep(1)
      cat("\nUXS during", i, ":", look(), "\n")
    }
    e2e_wait_for_idle(driver, timeout = 600000L)
    Sys.sleep(30)
    cat("\nUXS after:", look(), "\n")
    cat("\nUXS every change (ms from the press):", as.character(driver$get_js(paste0("clearInterval(window.__uxsTimer); ",
      "JSON.stringify(window.__uxs.map(function(x){return [x.at-window.__uxs[0].at, x.t];}))"))), "\n")
    expect_true(TRUE)
  })
})
