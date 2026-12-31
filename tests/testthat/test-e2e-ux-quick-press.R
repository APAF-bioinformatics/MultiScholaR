library(testthat)

# Run and Skip on the Normalisation tab pressed at once, without waiting between them. Export is off, with its reason,
# until it can be done; pressed then, the file is written and the page says so. Made-up data only.

# The first Chrome start on a runner can take longer than chromote's 10 s, and the first journey is then skipped.
if (e2e_browser_dependencies_available()) {
  for (attempt in 1:3) {
    started <- try(chromote::default_chromote_object()$new_session()$close(), silent = TRUE)
    if (!inherits(started, "try-error")) break
  }
}

.quick_press_journey <- function(omic, lane_id, design, ruv_k = NULL) {
  skip_if_no_e2e_browser()
  withr::local_envvar(MULTISCHOLAR_E2E_RUV_PANEL = "1")
  prot <- identical(omic, "proteomics")
  lane <- read_e2e_manifest()[[lane_id]]
  case_id <- paste0("E2E-QUICK-PRESS-", omic)
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  id <- function(input) e2e_input_id(omic, "norm", input)

  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
    e2e_select_omics(driver, omic, timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    if (prot) guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, omic)
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 120000L)
    if (prot) {
      e2e_complete_prot_design_from_manifest(driver, lane, timeout = 180000L)
      e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
      e2e_run_prot_protein_qc(driver, timeout = 180000L)
    } else {
      e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
      e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
      e2e_run_lipid_qc_finalize(driver, timeout = 180000L)
    }
    e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 180000L)
    e2e_switch_workflow_tab(driver, omic, if (prot) "normalization" else "norm", timeout = 240000L)
    if (!prot) e2e_set_input_and_idle(driver, id("apply_itsd"), FALSE, timeout = 240000L)
    e2e_choose_ruv_design(driver, omic, design, timeout = 240000L, ruv_k = ruv_k)

    written <- function() list.files(root, "filtered_session_latest[.]json$|session_data_latest[.]rds$",
      recursive = TRUE)
    expect_identical(written(), character(0), label = "no export before the presses")
    export <- id(if (prot) "export_filtered_session" else "export_session")
    off <- function() driver$get_js(sprintf(paste0("(function(){var b=document.getElementById('%s');",
      " return !!b && (b.disabled || b.classList.contains('disabled'));})()"), export))
    why <- function() driver$get_js(sprintf(paste0("(function(){var w=document.querySelector('[data-omic-why=\"%s\"]');",
      " return w ? w.textContent.trim() : '';})()"), export))
    expect_true(off())
    expect_match(why(), "is off. Run the normalisation first.", fixed = TRUE)
    buttons <- id(c("run_normalization", "skip_correlation_filter"))
    e2e_note_notices(driver)
    driver$run_js(paste0(paste0("document.getElementById('", buttons, "').click();", collapse = ""), "true"))
    # The page presses Export itself as soon as it is on.
    driver$run_js(sprintf(paste0("window.__press = setInterval(function(){var b=document.getElementById('%s');",
      " if (b && !b.disabled && !b.classList.contains('disabled')) { clearInterval(window.__press); b.click(); }}, 200);",
      " true"), export))
    # One limit for the whole run and the two steps behind it.
    e2e_wait_for_noted(driver, "exported successfully", timeout = 900000L)
    expect_gt(length(written()), 0L, label = "export files after the presses")
    # Proteomics has no step line. For lipids the line says that Skip was carried out, and the summary that RUV ran.
    if (!prot) e2e_wait_for_norm_step(driver, omic, 2L)
    if (!is.null(ruv_k)) expect_match(driver$get_js(sprintf("document.getElementById('%s').textContent",
      id("ruv_design_summary"))), "your own number", fixed = TRUE)
  })
}

test_that("E2E quick presses, lipidomics with RUV: Run and Skip at once, then Export as soon as it is on", {
  .quick_press_journey("lipidomics", "lipid_canonical", "groups_all_features", ruv_k = 1)
})

test_that("E2E quick presses, proteomics: Run and Skip at once, then Export as soon as it is on", {
  .quick_press_journey("proteomics", "prot_tmt", "none")
})
