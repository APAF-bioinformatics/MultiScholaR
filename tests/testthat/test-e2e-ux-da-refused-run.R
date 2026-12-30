library(testthat)

test_that("a setting the run would refuse turns Run off with the reason, and the results keep their own settings", {
  skip_if_no_e2e_browser()

  lane <- read_e2e_manifest()[["lipid_canonical"]]
  expected_assays <- unlist(lane$assays)
  case_id <- "UX-DA-refused-run"
  project_root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(project_root, recursive = TRUE, showWarnings = FALSE)
  paths <- e2e_lipidomics_project_paths(project_root, case_id)

  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  on.exit(e2e_stop_driver(driver), add = TRUE)

  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "tile-lipidomics", timeout = 60000L)
    e2e_select_omics(driver, "lipidomics", assert_digest = TRUE, timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, project_root, timeout = 60000L)
    e2e_wait_for_selector(driver, "lipid-tab-import", timeout = 60000L)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, "lipidomics")
    e2e_wait_for_step_status(driver, "lipidomics", "setup_import", "complete", timeout = 120000L)
    e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
    e2e_wait_for_step_status(driver, "lipidomics", "design_matrix", "complete", timeout = 180000L)
    e2e_run_lipid_qc_finalize(driver, timeout = 120000L)
    e2e_wait_for_step_status(driver, "lipidomics", "quality_control", "complete", timeout = 120000L)
    e2e_run_lipid_normalization_export(driver, timeout = 240000L)
    e2e_wait_for_step_status(driver, "lipidomics", "normalization", "complete", timeout = 240000L)
    e2e_run_lipid_da(driver, expected_assays = expected_assays, timeout = 240000L)
    e2e_wait_for_step_status(driver, "lipidomics", "differential_analysis", "complete", timeout = 240000L)

    status_id <- e2e_input_id("lipidomics", "da", "da_status")
    status <- function() driver$get_js(sprintf("document.getElementById('%s').textContent", status_id))
    wait_status <- function(condition) e2e_wait_for_js(driver,
      sprintf("(function(){var t = document.getElementById('%s').textContent; return %s;})()", status_id, condition), timeout = 240000L)
    line <- "The last run was refused:"
    wait_status("t.indexOf('Analysis Complete') >= 0")
    first <- status()
    expect_no_match(first, line, fixed = TRUE)

    # an intercept formula has no term for the reference group, so the comparisons cannot be made: Run is off, and why
    # is said under it before anything is pressed
    e2e_set_input(driver, e2e_input_id("lipidomics", "da", "formula_string"), "~ group")
    e2e_set_input(driver, e2e_input_id("lipidomics", "da", "da_q_val_thresh"), 0.01)
    run_id <- e2e_input_id("lipidomics", "da", "run_da_analysis")
    e2e_wait_for_js(driver, sprintf(paste("(function(){var b=document.getElementById('%1$s'), w=document.getElementById('%1$s_why');",
      "return !!b && (b.disabled || b.classList.contains('disabled')) && !!w && w.innerText.indexOf('is off.') >= 0;})()"), run_id),
      timeout = 240000L)
    seen <- function(id) driver$get_js(sprintf(paste("(function(){var e=document.getElementById('%s');",
      "return e && e.offsetParent !== null && !e.closest('details:not([open])') ? e.innerText : '';})()"), id))
    why <- seen(paste0(run_id, "_why"))
    card <- seen(e2e_input_id("lipidomics", "da", "da_card"))
    cat("UXDA off:", why, "\nUXDA card:", card, "\n")
    shots <- Sys.getenv("MULTISCHOLAR_SCREENS_DIR")
    if (nzchar(shots)) {
      dir.create(shots, recursive = TRUE, showWarnings = FALSE)
      driver$get_screenshot(file.path(shots, "da-refused-run-off.png"))
    }
    expect_match(why, "is off.", fixed = TRUE)
    # the results on the page keep the settings they were made with
    expect_match(card, "q-value threshold 0.05", fixed = TRUE)
    expect_match(card, "~ 0 + group", fixed = TRUE)

    e2e_set_input(driver, e2e_input_id("lipidomics", "da", "formula_string"), "~ 0 + group")
    e2e_set_input(driver, e2e_input_id("lipidomics", "da", "da_q_val_thresh"), 0.05)
    e2e_click_da_run(driver, "lipidomics", timeout = 240000L)
    e2e_wait_for_js(driver, sprintf("(function(){var w=document.getElementById('%s_why'); return !w || w.innerText.trim() === '';})()", run_id),
      timeout = 240000L)
    wait_status(sprintf("t.indexOf('%s') < 0 && t.indexOf('Analysis Complete') >= 0", line))
    again <- status()
    cat("UXDA again:", again, "\n")
    expect_no_match(again, line, fixed = TRUE)
  })
})
