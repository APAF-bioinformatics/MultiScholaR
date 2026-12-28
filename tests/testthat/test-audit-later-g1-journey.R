library(testthat)
# RUV choice of both analyses: none ("skip", set with the page's own control in e2e_run_prot_normalization_export).
test_that("A (clean-up, enrichment) then session B without them, report and study parameters", {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["prot_dia"]]
  label <- "AUDITLATERG1"
  app <- .uxe_window("proteomics", label)
  driver <- app$driver
  base <- e2e_project_base_dir(app$root, label)
  paths <- e2e_proteomics_project_paths(app$root, label)
  guiEntryInstallUniprotCache(paths)
  params <- file.path(app$source_dir, "study_parameters.txt")
  read <- function() readLines(params, warn = FALSE)
  start <- function(again) {
    if (again) app$tab("import")
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, "proteomics")
    if (again) e2e_answer_start_again(driver, timeout = 240000L)
    Sys.sleep(5)
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 240000L)
    e2e_complete_prot_design_from_manifest(driver, lane, timeout = 240000L)
    Sys.sleep(5)
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 240000L)
  }
  qc_without <- e2e_run_prot_dia_qc
  environment(qc_without) <- list2env(list(e2e_prot_protein_qc_steps = function(driver, timeout)
    e2e_prot_protein_qc_steps(driver, timeout)[-1L]), parent = environment(e2e_run_prot_dia_qc))
  report <- e2e_run_prot_summary_report
  environment(report) <- list2env(list(e2e_seed_report_template = function(...) invisible(NULL)),
    parent = environment(e2e_run_prot_summary_report))
  save <- function() {
    app$tab("de")
    e2e_switch_workflow_tab(driver, "proteomics", "session_summary")
    e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "summary", "experiment_label"), label, timeout = 240000L)
    e2e_click_summary_action(driver, "proteomics", "save_workflow_args")
    Sys.sleep(5); e2e_wait_for_idle(driver, timeout = 600000L)
    read()
  }
  export <- function() {
    old <- list.files(app$source_dir, "[.]msdia[.]tar$")
    e2e_run_prot_dia_normalization_export(driver, timeout = 900000L)
    until <- Sys.time() + 600
    while (!length(new <- setdiff(list.files(app$source_dir, "[.]msdia[.]tar$"), old))) {
      if (Sys.time() > until) stop("no new session file; page: ", app$said())
      Sys.sleep(3)
    }
    Sys.sleep(5); e2e_wait_for_idle(driver, timeout = 600000L)
    file.path(app$source_dir, new[[1L]])
  }
  e2e_with_failure_artifacts(driver, label, {
    start(FALSE)
    qc_without(driver, timeout = 240000L)
    b <- file.path(app$root, "session-B.msdia.tar")
    made <- export()
    b <- file.path(app$root, basename(made))
    stopifnot(file.copy(made, b))
    pointer <- file.path(app$source_dir, "filtered_session_latest.json")
    stopifnot(file.copy(pointer, file.path(app$root, "pointer-B.json")))
    b0 <- save()
    message("AUL JOURNEY B before: cleanup section ", any(grepl("Protein Accession Cleanup:", b0)))
    start(TRUE)
    e2e_run_prot_dia_qc(driver, timeout = 240000L)
    # A is normalised, not exported: B stays the project's latest session
    unexported <- e2e_run_prot_normalization_export
    environment(unexported) <- list2env(list(e2e_click_norm_export = function(...) invisible(NULL)), parent = environment(e2e_run_prot_normalization_export))
    unexported(driver, timeout = 900000L)
    Sys.sleep(5); e2e_wait_for_idle(driver, timeout = 600000L)
    e2e_run_prot_da(driver, timeout = 600000L)
    e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 600000L)
    e2e_run_prot_enrichment_backend(driver, backend = "gprofiler2", organism_taxid = "9606",
      expected_contrast = lane$expected_contrasts[[1]], timeout = 600000L)
    e2e_wait_for_step_status(driver, "proteomics", "enrichment_analysis", "complete", timeout = 600000L)
    a <- save()
    message("AUL JOURNEY A: cleanup ", any(grepl("Protein Accession Cleanup:", a)), " enrichment ",
      any(grepl("Enrichment Analysis UI Parameters", a)), " filter ", any(grepl("Organism Filtering", a)))
    # the project's saved session is B again; nothing chosen, as the test-mode upload renames the file to 0.tar
    stopifnot(file.copy(file.path(app$root, "pointer-B.json"), pointer, overwrite = TRUE))
    said <- app$load()
    .uxe_confirm(app)
    message("AUL JOURNEY load said: ", said, " || then: ", as.character(driver$get_js("window.__seen.join(' | ')")))
    stopifnot(grepl("Next: press", as.character(driver$get_js("window.__seen.join(' | ')"))))
    b1 <- save()
    message("AUL JOURNEY B after load, before DA, lines new against B before:\n", paste(setdiff(b1, b0), collapse = "\n"))
    message("AUL JOURNEY lines lost:\n", paste(setdiff(b0, b1), collapse = "\n"))
    app$tab("de")
    e2e_click_da_run(driver, "proteomics")
    e2e_click_optional_input_id(driver, e2e_input_id("proteomics", "da", "acknowledge_qvalue_warning"), timeout = 240000L)
    e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 600000L)
    downloaded <- report(driver, lane = lane, project_base_dir = base, experiment_label = label, case_id = label,
      description = "B", timeout = 600000L)
    b2 <- read()
    message("AUL JOURNEY B final study_parameters:\n", paste(b2, collapse = "\n"))
    found <- list.files(app$root, "[.]docx$", full.names = TRUE, recursive = TRUE)
    message("AUL JOURNEY reports: ", paste(found, collapse = " "))
    if (length(found) && requireNamespace("officer", quietly = TRUE)) {
      body <- officer::docx_summary(officer::read_docx(found[which.max(file.mtime(found))]))$text
      message("AUL JOURNEY report lines: ", paste(grep("clean|accession|enrich|FASTA|species|organism|RUV", body, value = TRUE,
        ignore.case = TRUE), collapse = "\n  "))
    }
    app$tab("norm")
    app$clear()
    e2e_click_norm_export(driver, "proteomics")
    Sys.sleep(15); e2e_wait_for_idle(driver, timeout = 600000L)
    message("AUL JOURNEY second export said: ", app$said(), " files ", paste(list.files(app$source_dir, "[.]msdia[.]tar$"), collapse = " "))
    expect_false(any(grepl("Protein Accession Cleanup:", b2)))
    expect_false(any(grepl("Enrichment Analysis UI Parameters", b2)))
    expect_false(any(grepl("Organism Filtering", b2)))
  })
})
