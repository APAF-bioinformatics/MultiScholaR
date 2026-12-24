# UX audit, round two, lane "shell": why the RUV association table of a metabolomics analysis is or is not drawn, and
# its contrast in both themes when it is (helper-ux-fix2-scan.R).

test_that("G5-04: the RUV association table of a metabolomics analysis, both themes", {
  skip_if_no_e2e_browser()
  spec <- environment(e2e_new_app_driver)
  original <- get("e2e_launch_spec", envir = spec)
  withr::defer(assign("e2e_launch_spec", original, envir = spec))
  root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
  assign("e2e_launch_spec", envir = spec, function(launch_surface = "run_app") {
    launch <- function() {
      setwd(app_root)
      options(multischolar.test_mode = TRUE, MultiScholaR.ruv_design_panel = TRUE)
      pkgload::load_all(export_all = FALSE, helpers = FALSE, attach_testthat = FALSE)
      run_app(test_mode = TRUE)
    }
    environment(launch) <- list2env(list(app_root = root), parent = globalenv())
    launch
  })
  lane <- read_e2e_manifest()[["metab_lc"]]
  project_root <- withr::local_tempdir()
  driver <- e2e_new_app_driver("ux-fix2-shell-ruv", launch_surface = "run_app", timeout = 90000L, load_timeout = 240000L)
  withr::defer(driver$stop())
  norm <- function(input) e2e_input_id("metabolomics", "norm", input)
  e2e_wait_for_selector(driver, "tile-metabolomics", timeout = 60000L)
  e2e_select_omics(driver, "metabolomics", assert_digest = TRUE, timeout = 60000L)
  e2e_complete_project_setup(driver, "UXF7-ruv", project_root, timeout = 60000L)
  e2e_wait_for_selector(driver, "metab-tab-import", timeout = 60000L)
  e2e_upload_lane_inputs(driver, lane)
  e2e_click_process_import(driver, "metabolomics")
  e2e_wait_for_step_status(driver, "metabolomics", "setup_import", "complete", timeout = 120000L)
  e2e_complete_metab_design_from_manifest(driver, lane, timeout = 180000L)
  e2e_wait_for_step_status(driver, "metabolomics", "design_matrix", "complete", timeout = 180000L)
  e2e_run_metab_qc_finalize(driver, timeout = 120000L)
  e2e_wait_for_step_status(driver, "metabolomics", "quality_control", "complete", timeout = 120000L)
  e2e_switch_workflow_tab(driver, "metabolomics", "norm", timeout = 60000L)
  e2e_wait_for_selector(driver, "metab-tab-norm", timeout = 60000L)
  uxfShow(driver, "metabolomics")
  e2e_set_input_and_idle(driver, norm("apply_itsd"), FALSE, timeout = 60000L)
  e2e_set_input_and_idle(driver, norm("norm_method"), "median", timeout = 60000L)
  e2e_set_input_and_idle(driver, norm("ruv_design"), "groups_all_features", timeout = 60000L)
  e2e_set_input_and_idle(driver, norm("ruv_k_rule"), "user", timeout = 60000L)
  e2e_set_input_and_idle(driver, norm("ruv_k_user"), 1L, timeout = 60000L)
  # Every message of the run is kept, also those that close again.
  driver$run_js(paste0("window.uxf7 = []; new MutationObserver(function() { document.querySelectorAll('.shiny-notification, ",
    "#shiny-modal .modal-body').forEach(function(n) { var t = n.innerText.replace(/\\s+/g, ' ').slice(0, 400); ",
    "if (t && window.uxf7.indexOf(t) < 0) window.uxf7.push(t); }); }).observe(document.body, {childList: true, subtree: true});"))
  e2e_click_testid(driver, "metab-norm-run", timeout = 60000L)
  Sys.sleep(120)
  digest <- tryCatch(e2e_state_digest(driver, timeout = 60000L), error = function(e) NULL)
  message("UXF7 status | ", paste(utils::capture.output(utils::str(digest, max.level = 3L)), collapse = " ; "))
  message("UXF7 messages | ", paste(unlist(driver$get_js("window.uxf7")), collapse = " || "))
  logs <- as.data.frame(driver$get_logs())
  wanted <- grep("ruv|error|refus|warn|normali", logs$message, ignore.case = TRUE, value = TRUE)
  message(paste("UXF7 log |", utils::tail(wanted, 80L), collapse = "\n"))
  e2e_set_input_and_idle(driver, norm("norm_qc_tabs"), "RUV QC", timeout = 60000L)
  Sys.sleep(20)
  shown <- driver$get_js("(function() { var t = document.querySelector('[id$=\"ruv_design_association_table\"] table'); return !!t && t.getClientRects().length > 0; })()")
  message("UXF7 table shown | ", shown, " | ", gsub("\\s+", " ", driver$get_js(
    "(document.querySelector('[id$=\"ruv_design_association_table\"]') || {}).textContent || 'no container'")))
  message("UXF7 summary | ", gsub("\\s+", " ", driver$get_js(
    "(document.querySelector('[id$=\"ruv_design_summary\"]') || {}).textContent || 'no summary'")))
  logs <- as.data.frame(driver$get_logs())
  at <- grep("UXF8", logs$message)
  message(paste("UXF9 |", logs$message[unique(unlist(lapply(at, function(i) i:min(i + 30L, nrow(logs)))))], collapse = "\n"))
  message("UXF9 table | ", gsub("\\s+", " ", driver$get_js(
    "(function() { var t = document.querySelector('[id$=\"ruv_design_association_table\"]'); return t ? (t.id + ' [' + t.innerHTML.slice(0, 600) + '] shown ' + t.getClientRects().length + ' classes ' + t.className) : 'absent'; })()")))
  problems <- character()
  for (theme in c("dark", "light")) {
    driver$run_js(sprintf("if (document.body.classList.contains('dark-mode') !== %s) toggleDarkMode();", tolower(theme == "dark")))
    Sys.sleep(1)
    bad <- uxfScanColours(driver, "metabolomics RUV table", theme)
    if (nzchar(bad)) problems <- c(problems, paste(theme, bad))
  }
  expect_true(shown)
  expect_identical(problems, character())
})
