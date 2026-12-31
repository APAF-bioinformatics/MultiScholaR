library(testthat)

# DIA in an ordinary browser: a project exports its session; a new window with a new, empty project chooses that file in
# the upload box and loads it. Made-up data only.

test_that("E2E DIA: an exported session chosen in the browser loads into a new project", {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["prot_dia"]]
  case_id <- "E2E-UPLOAD-NAME"
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(file.path(root, "from"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(root, "into"), showWarnings = FALSE)
  start <- function(project_root) {
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, project_root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    driver
  }
  paths <- e2e_proteomics_project_paths(file.path(root, "from"), case_id)

  first <- start(file.path(root, "from"))
  tryCatch(e2e_with_failure_artifacts(first, case_id, {
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(first, lane)
    e2e_click_process_import(first, "proteomics")
    e2e_wait_for_step_status(first, "proteomics", "setup_import", "complete", timeout = 120000L)
    e2e_complete_prot_design_from_manifest(first, lane, timeout = 120000L)
    e2e_wait_for_step_status(first, "proteomics", "design_matrix", "complete", timeout = 120000L)
    e2e_run_prot_dia_qc(first, timeout = 180000L)
    e2e_wait_for_step_status(first, "proteomics", "quality_control", "complete", timeout = 180000L)
    e2e_run_prot_normalization_export(first, timeout = 900000L)
    e2e_wait_for_step_status(first, "proteomics", "normalization", "complete", timeout = 900000L)
  }), finally = e2e_stop_driver(first))
  exported <- list.files(paths$source_dir, "[.]msdia[.]tar$", full.names = TRUE)
  expect_length(exported, 1L)
  figure <- list.files(file.path(root, "from"), "^12_correlation_filtered_combined_plots[.]png$", recursive = TRUE,
    full.names = TRUE)
  expect_length(figure, 1L)

  second <- start(file.path(root, "into"))
  on.exit(e2e_stop_driver(second), add = TRUE)
  e2e_with_failure_artifacts(second, paste0(case_id, "-new-window"), {
    guiEntryInstallUniprotCache(e2e_proteomics_project_paths(file.path(root, "into"), case_id))
    da <- function(input) e2e_input_id("proteomics", "da", input)
    e2e_switch_workflow_tab(second, "proteomics", "differential_expression")
    e2e_wait_for_selector(second, "prot-tab-da", timeout = 240000L)
    e2e_upload_file(second, da("session_archive_standard"), exported)
    until <- Sys.time() + 120
    while (!identical(second$get_value(input = da("session_archive_standard"))$name, basename(exported))) {
      if (Sys.time() > until) stop("Timed out waiting for the chosen session file to arrive", call. = FALSE)
      Sys.sleep(0.5)
    }
    # every notice from before the press: one stays a few seconds only
    e2e_note_notices(second)
    e2e_click_da_load_session(second, "proteomics")
    until <- Sys.time() + 240
    loaded <- FALSE
    while (!loaded && Sys.time() < until) {
      Sys.sleep(3)
      for (button in c("confirm_load_session", "confirm_replace_session")) second$get_js(sprintf(
        "var b=document.getElementById(%s); if (b) b.click(); true", jsonlite::toJSON(da(button), auto_unbox = TRUE)))
      said <- as.character(second$get_js(
        "(window.__noted || []).join(' // ')"))
      loaded <- any(grepl("Next: press 'Run differential abundance'.", said, fixed = TRUE))
      if (any(grepl("Load error|not a saved MultiScholaR session", said))) break
    }
    expect_true(loaded, info = paste(said, collapse = " // "))
    e2e_wait_for_idle(second, timeout = 600000L)
    # Copy in the new project holds the filter's figure, the same file
    e2e_switch_workflow_tab(second, "proteomics", "session_summary")
    e2e_wait_for_selector(second, "prot-tab-session-summary", timeout = 240000L)
    for (input in list(c("experiment_label", case_id), c("description", "loaded"))) {
      e2e_set_input_and_idle(second, e2e_input_id("proteomics", "summary", input[[1L]]), input[[2L]], timeout = 240000L)
    }
    for (action in c("save_workflow_args", "copy_publication")) {
      e2e_click_summary_action(second, "proteomics", action)
      e2e_wait_for_idle(second, timeout = 600000L)
    }
    card <- as.character(second$get_js(sprintf("var c=document.getElementById(%s); c ? c.textContent : ''",
      jsonlite::toJSON(e2e_input_id("proteomics", "summary", "copy_status"), auto_unbox = TRUE))))
    message(sprintf("---- %s copy lines [%s]", case_id, card))
    expect_false(grepl("Correlation Filtered Plots", card, fixed = TRUE), info = card)
    copied <- list.files(file.path(root, "into"), "^12_correlation_filtered_combined_plots[.]png$", recursive = TRUE,
      full.names = TRUE)
    copied <- copied[grepl("QC_figures", copied, fixed = TRUE)]
    expect_length(copied, 1L)
    expect_identical(unname(tools::md5sum(copied)), unname(tools::md5sum(figure)))
  })
})
