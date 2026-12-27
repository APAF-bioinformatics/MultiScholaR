library(testthat)

# The app: quality control steps pressed again and one undone without a Reset (duplicates, intensity filter, duplicates,
# intensity filter, Undo), then the whole run. The page, the record, study_parameters.txt and the report say what was done.
test_that("stored line, lipidomics in the app: the record and report list the steps that made the analysed table", {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["lipid_canonical"]]
  expected_assays <- unlist(lane$assays)
  case_id <- "UX-record-stored"
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  project_base <- e2e_project_base_dir(root, case_id)
  paths <- e2e_lipidomics_project_paths(root, case_id)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  qc <- function(input) e2e_input_id("lipidomics", "qc", input)
  press <- function(tab, id) {
    e2e_set_input_and_idle(driver, qc("lipid_qc_tabs"), tab, timeout = 180000L)
    e2e_click_input_id(driver, qc(id), timeout = 180000L)
    e2e_wait_for_idle(driver, timeout = 180000L)
  }
  text_of <- function(id) as.character(driver$get_js(sprintf(
    "var e=document.getElementById(%s); e ? e.textContent.trim() : ''", jsonlite::toJSON(id, auto_unbox = TRUE))))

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

    e2e_switch_workflow_tab(driver, "lipidomics", "qc", timeout = 180000L)
    e2e_wait_for_selector(driver, "lipid-tab-qc", timeout = 180000L)
    press("Duplicate Resolution", "duplicates-resolve_duplicates")
    press("Intensity Filter", "intensity-apply_filter")
    press("Duplicate Resolution", "duplicates-resolve_duplicates")
    press("Intensity Filter", "intensity-apply_filter")
    press("Finalize QC", "s4_finalize-undo_last")
    message("---- page after Undo: ", text_of(qc("s4_finalize-finalize_results")), " | ",
      text_of(qc("s4_finalize-state_history")))
    e2e_run_lipid_qc_finalize(driver, timeout = 180000L)
    e2e_wait_for_step_status(driver, "lipidomics", "quality_control", "complete", timeout = 180000L)
    e2e_run_lipid_normalization_export(driver, timeout = 600000L)
    e2e_wait_for_step_status(driver, "lipidomics", "normalization", "complete", timeout = 600000L)
    e2e_run_lipid_da(driver, expected_assays = expected_assays, timeout = 600000L)
    e2e_wait_for_step_status(driver, "lipidomics", "differential_analysis", "complete", timeout = 600000L)
    report <- e2e_run_lipid_summary_report(driver, lane = lane, project_base_dir = project_base,
      experiment_label = case_id, case_id = paste0(case_id, "-report"), description = "kept steps", timeout = 600000L)

    parameters <- readLines(file.path(paths$source_dir, "study_parameters.txt"), warn = FALSE)
    blocks <- grep("^\\[[0-9]+[.] lipid_", parameters, value = TRUE)
    message("---- study_parameters blocks: ", paste(blocks, collapse = " "))
    expect_length(grep(": lipid_intensity_filter]", blocks, fixed = TRUE), 1L)
    record <- jsonlite::read_json(file.path(paths$source_dir, "analysis_record.json"))
    states <- vapply(record$steps, function(step) step$state, "")
    message("---- record steps: ", paste(states, collapse = " "))
    expect_identical(grep("intensity|duplicates", states, value = TRUE),
      c("lipid_duplicates_resolved", "lipid_intensity_filtered", "lipid_duplicates_resolved"))

    # The lane's template is a stub: the package's own report is made with the same button.
    file.copy(system.file("reports", "lipidomics", lane$report_template, package = "MultiScholaR", mustWork = TRUE),
      file.path(project_base, "scripts", lane$omic_type, lane$report_template), overwrite = TRUE)
    e2e_click_summary_action(driver, "lipidomics", "generate_report")
    e2e_wait_for_idle(driver, timeout = 600000L)
    real <- e2e_get_download(driver, e2e_input_id("lipidomics", "summary", "download_report"),
      artifact_dir = e2e_case_artifact_dir(case_id), filename = paste0("package-", lane$report_template))
    text <- if (identical(readBin(real, "raw", 2L), charToRaw("PK"))) {
      xml <- paste(readLines(unz(real, "word/document.xml"), warn = FALSE), collapse = "")
      gsub("<[^>]+>", "", gsub("</w:p>", "\n", xml))
    } else {
      html <- paste(readLines(real, warn = FALSE), collapse = "\n")
      html <- gsub("(?s)<(script|style)[^>]*>.*?</(script|style)>", "", html, perl = TRUE)
      gsub("<[^>]+>", "", html)
    }
    said <- grep("run 2 times|Run [0-9]:|intensity filter|duplicate|no longer recorded", strsplit(text, "\n")[[1L]],
      value = TRUE, ignore.case = TRUE)
    message("---- report: ", paste(utils::head(said, 20L), collapse = "\n"))
    expect_match(text, "The resolution of duplicate rows was run 2 times", fixed = TRUE)
    expect_false(grepl("no longer recorded", text, fixed = TRUE))
    expect_false(grepl("The intensity filter was run", text, fixed = TRUE))

    e2e_assert_no_console_errors(driver)
    e2e_assert_no_error_notifications(driver)
  })
})
