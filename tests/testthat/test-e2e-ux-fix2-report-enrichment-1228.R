library(testthat)

# The app: a session that holds enrichment results is loaded in its own project, and Summary is used straight away. The
# report names the method that ran (g:Profiler here), and Copy and the report agree with what is in the project.

.uxe_docx <- function(file) {
  folder <- tempfile()
  utils::unzip(file, "word/document.xml", exdir = folder)
  text <- paste(readLines(file.path(folder, "word", "document.xml"), warn = FALSE, encoding = "UTF-8"), collapse = "")
  gsub("[[:space:]]+", " ", gsub("<[^>]+>", "", gsub("</w:p>", " ", text, fixed = TRUE)))
}

# A notification leaves the page after some seconds and Report can take longer, so each one is noted as it appears
.uxe_watch <- paste0("window.__seen=[]; new MutationObserver(function(){document.querySelectorAll(",
  "'.shiny-notification').forEach(function(e){var t=e.textContent.trim();",
  " if(t && window.__seen.indexOf(t)<0) window.__seen.push(t);});}).observe(document.body,",
  "{childList:true,subtree:true,characterData:true}); true")

.uxe_journey <- function(lane_id) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  case_id <- paste0("E2E-RPTENR-", lane_id)
  limpa <- identical(lane_id, "prot_dia_limpa")
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- e2e_proteomics_project_paths(root, case_id)
  base <- e2e_project_base_dir(root, case_id)
  start <- function(reopen = FALSE) {
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    if (reopen) e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    driver
  }
  # Save, Copy and Report on the Summary page; every notification, Copy's lines on the page and the report's text
  deliver <- function(driver, what) {
    driver$get_js("document.querySelectorAll('.shiny-notification').forEach(function(n){n.remove();}); true")
    e2e_switch_workflow_tab(driver, "proteomics", "session_summary")
    e2e_wait_for_selector(driver, "prot-tab-session-summary", timeout = 240000L)
    for (input in list(c("experiment_label", case_id), c("description", what))) {
      e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "summary", input[[1L]]), input[[2L]], timeout = 240000L)
    }
    # the shipped templates, not the small one the report lanes seed
    for (name in c("DIANN_report.rmd", "DIANN_limpa_report.rmd")) file.copy(system.file("reports", "proteomics", name,
      package = "MultiScholaR"), file.path(paths$source_dir, name), overwrite = TRUE)
    driver$get_js(.uxe_watch)
    for (action in c("save_workflow_args", "copy_publication", "generate_report")) {
      e2e_click_summary_action(driver, "proteomics", action)
      e2e_wait_for_idle(driver, timeout = 600000L)
    }
    card <- as.character(driver$get_js(sprintf("var c=document.getElementById(%s); c ? c.textContent : ''",
      jsonlite::toJSON(e2e_input_id("proteomics", "summary", "copy_status"), auto_unbox = TRUE))))
    e2e_wait_for_selector(driver, "prot-summary-download-report", timeout = 600000L)
    said <- as.character(driver$get_js("window.__seen.join(' | ')"))
    message(sprintf("---- %s %s copy lines [%s]", case_id, what, card))
    message(sprintf("---- %s %s notifications [%s]", case_id, what, said))
    made_reports <- list.files(base, "_report_.*[.]docx$", recursive = TRUE, full.names = TRUE)
    made_reports <- made_reports[!grepl("backup|replaced_by", made_reports)]
    message(sprintf("---- %s %s reports: %s", case_id, what, toString(made_reports)))
    expect_true(length(made_reports) > 0L, info = what)
    list(said = said, card = card, text = .uxe_docx(made_reports[[which.max(file.mtime(made_reports))]]))
  }
  tables <- function() list.files(paths$pathway_dir, pattern = "_enrichment_results[.]tsv$")

  made <- new.env()
  first <- start()
  tryCatch(e2e_with_failure_artifacts(first, case_id, {
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(first, lane)
    if (limpa) e2e_set_input_and_idle(first, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(first, "proteomics")
    e2e_wait_for_step_status(first, "proteomics", "setup_import", "complete", timeout = 180000L)
    e2e_complete_prot_design_from_manifest(first, lane, timeout = 180000L)
    e2e_wait_for_step_status(first, "proteomics", "design_matrix", "complete", timeout = 180000L)
    if (limpa) {
      e2e_run_prot_dia_limpa_qc(first, timeout = 180000L)
      e2e_wait_for_r6_state(first, "proteomics", "peptide_count_filtered", timeout = 60000L)
      e2e_run_prot_dia_limpa_normalization_export(first, timeout = 900000L)
    } else {
      e2e_run_prot_dia_qc(first, timeout = 180000L)
      e2e_wait_for_step_status(first, "proteomics", "quality_control", "complete", timeout = 180000L)
      e2e_run_prot_normalization_export(first, timeout = 900000L)
    }
    e2e_wait_for_step_status(first, "proteomics", "normalization", "complete", timeout = 900000L)
    e2e_run_prot_da(first, timeout = 600000L)
    e2e_wait_for_step_status(first, "proteomics", "differential_expression", "complete", timeout = 600000L)
    e2e_run_prot_enrichment_backend(first, backend = "gprofiler2", expected_contrast = lane$expected_contrasts[[1]],
      timeout = 240000L)
    e2e_wait_for_step_status(first, "proteomics", "enrichment_analysis", "complete", timeout = 240000L)
    made$tables <- tables()
    expect_true(length(made$tables) > 0L)
    made$first <- deliver(first, "maker")
    expect_match(made$first$text, "performed with g:Profiler", fixed = TRUE)
  }), finally = e2e_stop_driver(first))

  again <- start(reopen = TRUE)
  tryCatch(e2e_with_failure_artifacts(again, paste0(case_id, "-load"), {
    e2e_switch_workflow_tab(again, "proteomics", "differential_expression")
    again$get_js(.uxe_watch)
    listing <- function(when) {
      found <- list.files(paths$source_dir, recursive = TRUE, full.names = TRUE)
      message(sprintf("---- PROBE %s %s source: %s", case_id, when, paste(sprintf("%s (%s, %s)", sub(paste0(paths$source_dir, "/"), "",
        found, fixed = TRUE), format(file.mtime(found), "%H:%M:%S"), file.size(found)), collapse = "; ")))
    }
    listing("before")
    every <- list.files(base, recursive = TRUE, all.files = TRUE)
    every <- grep("[.](tsv|tab|csv|xlsx|parquet)$", every, value = TRUE)
    message(sprintf("---- PROBE %s tables outside the summary: %s", case_id,
      paste(grep("results_summary|^scripts|/scripts/|publication_tables|integration", every, value = TRUE, invert = TRUE), collapse = "; ")))
    asked <- character()
    e2e_click_da_load_session(again, "proteomics")
    for (i in seq_len(30L)) {
      Sys.sleep(2)
      asked <- unique(c(asked, as.character(again$get_js(
        "Array.from(document.querySelectorAll('.modal-body')).map(function(n){return n.textContent.trim();}).join(' | ')"))))
      for (button in c("confirm_load_session", "confirm_replace_session")) again$get_js(sprintf(
        "var b=document.getElementById(%s); if (b) b.click(); true",
        jsonlite::toJSON(e2e_input_id("proteomics", "da", button), auto_unbox = TRUE)))
    }
    e2e_wait_for_idle(again, timeout = 600000L)
    message(sprintf("---- %s load said: %s", case_id, as.character(again$get_js("window.__seen.join(' | ')"))))
    held <- tables()
    message(sprintf("---- PROBE %s asked: %s", case_id, paste(asked[nzchar(asked)], collapse = " || ")))
    listing("after")
    logs <- tryCatch(as.data.frame(again$get_logs()), error = function(e) data.frame(message = conditionMessage(e)))
    hit <- grep("session load asks|does not hold|Reopened|Adopted|[Ss]ession|moved aside|replaced_by", logs$message, value = TRUE)
    message(paste0("---- PROBE ", case_id, " log: ", hit, collapse = "\n"))
    got <- deliver(again, "loaded")
    message(sprintf("---- %s tables before [%s] after the load [%s]", case_id, toString(made$tables), toString(held)))
    # never the method that did not run
    expect_false(grepl("clusterProfiler R package", got$text, fixed = TRUE))
    expect_match(got$text, "performed with g:Profiler", fixed = TRUE)
    if (length(held)) {
      expect_false(grepl("are not in this project", got$text, fixed = TRUE))
      expect_false(grepl("enrichment result tables are not", paste(got$said, got$card), fixed = TRUE))
    } else {
      # the document holds a typographic apostrophe
      expect_match(got$text, "Result tables of this enrichment analysis are not in this project", fixed = TRUE)
      expect_match(got$said, "The enrichment result tables are not in this project's folder", fixed = TRUE)
      expect_match(got$card, "The enrichment result tables are not in this project's folder", fixed = TRUE)
      expect_false(grepl("Publication files copied", got$said, fixed = TRUE))
    }
  }), finally = e2e_stop_driver(again))
}

for (lane_id in c("prot_dia", "prot_dia_limpa")) local({
  lane_id <- lane_id
  test_that(sprintf("E2E %s: a loaded session's report and copy agree about the enrichment", lane_id), {
    .uxe_journey(lane_id)
  })
})
