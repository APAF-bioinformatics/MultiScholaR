library(testthat)

# Read-only probe on the base commit: a saved design folder opened in a new project, the differential analysis Run
# pressed without the session export. Prints what was run.
.uxf_start <- function(case_id, omic, envir = parent.frame()) {
  project_root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(project_root, recursive = TRUE, showWarnings = FALSE)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver), envir = envir)
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, assert_digest = TRUE, timeout = 60000L)
  e2e_complete_project_setup(driver, case_id, project_root, timeout = 60000L)
  list(driver = driver, root = project_root, base = e2e_project_base_dir(project_root, case_id))
}

test_that("PROBE: Run on a project from a saved design folder, Export never pressed", {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["prot_lfq"]]
  first <- .uxf_start("PRA", "proteomics")
  first_paths <- e2e_proteomics_project_paths(first$root, "PRA")
  e2e_with_failure_artifacts(first$driver, "PRA", {
    e2e_wait_for_selector(first$driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(first_paths)
    e2e_upload_lane_inputs(first$driver, lane)
    e2e_click_process_import(first$driver, "proteomics")
    e2e_wait_for_step_status(first$driver, "proteomics", "setup_import", "complete", timeout = 120000L)
    e2e_complete_prot_design_from_manifest(first$driver, lane, timeout = 120000L)
    e2e_wait_for_step_status(first$driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
  })
  e2e_stop_driver(first$driver)
  # The saved folder's formula, as a formula typed on the Design page is kept there.
  ini <- file.path(first_paths$source_dir, "config.ini")
  lines <- readLines(ini)
  cat("PROBE folder config.ini before:", grep("formula", lines, value = TRUE), sep = "\n  ")
  lines <- sub("^([[:space:]]*formula_string[[:space:]]*=).*$", "\\1 ~ 0 + group + replicates", lines)
  writeLines(lines, ini)
  cat("PROBE folder config.ini after:", grep("formula", lines, value = TRUE), sep = "\n  ")

  app <- .uxf_start("PRB", "proteomics")
  driver <- app$driver
  paths <- e2e_proteomics_project_paths(app$root, "PRB")
  norm <- function(input) e2e_input_id("proteomics", "norm", input)
  notes <- function() driver$get_js(paste0("Array.from(document.querySelectorAll('.shiny-notification'))",
    ".map(function(n){return n.textContent.replace(/\\s+/g,' ').trim();}).join(' || ')"))
  e2e_with_failure_artifacts(driver, "PRB", {
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(paths)
    e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
    e2e_wait_for_selector(driver, "prot-tab-design", timeout = 120000L)
    e2e_click_testid(driver, "prot-design-import-existing", timeout = 120000L)
    e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "design", "import_dir_text"), first_paths$source_dir,
      timeout = 60000L)
    e2e_click_testid(driver, "prot-design-import-confirm", timeout = 120000L)
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 180000L)
    e2e_run_prot_protein_qc(driver, timeout = 120000L)
    e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
    e2e_switch_workflow_tab(driver, "proteomics", "normalization")
    e2e_wait_for_selector(driver, "prot-tab-normalization", timeout = 60000L)
    e2e_set_input_and_idle(driver, norm("ruv_mode"), "skip", timeout = 120000L)
    e2e_click_testid(driver, "prot-norm-run", timeout = 120000L)
    e2e_wait_for_r6_state(driver, "proteomics", "normalized", timeout = 240000L)
    e2e_set_input_and_idle(driver, norm("norm_qc_tabs"), "Correlation Filtering", timeout = 240000L)
    e2e_click_input_id(driver, norm("skip_correlation_filter"), timeout = 120000L)
    e2e_wait_for_r6_state(driver, "proteomics", "correlation_filtered", timeout = 120000L)
    expect_length(list.files(paths$source_dir, pattern = "^filtered_session_"), 0L)

    e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
    e2e_wait_for_selector(driver, "prot-tab-da", timeout = 240000L)
    cat("PROBE formula box before Run:", driver$get_js(sprintf("(document.getElementById('%s')||{}).value",
      e2e_input_id("proteomics", "da", "formula_string"))), "\n")
    e2e_click_da_run(driver, "proteomics")
    e2e_click_optional_input_id(driver, e2e_input_id("proteomics", "da", "acknowledge_qvalue_warning"), timeout = 240000L)
    complete <- tryCatch({
      e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 240000L)
      TRUE
    }, error = function(e) FALSE)
    cat("PROBE Run completed:", complete, "\n")
    cat("PROBE notices:", notes(), "\n")
    e2e_switch_workflow_tab(driver, "proteomics", "session_summary")
    e2e_wait_for_selector(driver, "prot-tab-session-summary", timeout = 120000L)
    e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "summary", "experiment_label"), "PRB", timeout = 60000L)
    e2e_click_summary_action(driver, "proteomics", "save_workflow_args")
    e2e_wait_for_idle(driver, timeout = 240000L)
    record <- jsonlite::read_json(file.path(paths$source_dir, "analysis_record.json"))
    fitted <- record$analyses$differential_abundance
    cat("PROBE record DA parameters:\n")
    for (parameter in fitted$parameters) if (grepl("formula", parameter$name)) cat(" ", parameter$name, "=",
      jsonlite::toJSON(parameter$value, auto_unbox = TRUE), "\n")
    cat("PROBE record model:", jsonlite::toJSON(fitted$model, auto_unbox = TRUE), "\n")
    for (file in list.files(paths$source_dir, pattern = "^study_parameters[.]txt$", full.names = TRUE)) {
      cat("PROBE study_parameters formula lines:", grep("formula", readLines(file), value = TRUE), sep = "\n  ")
    }
    expect_true(complete)
  })
})
