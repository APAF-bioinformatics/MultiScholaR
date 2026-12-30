library(testthat)

# Audit fault 8, synthetic data: DIA with saved results, the app closed and reopened, 'Load Filtered Session'. The
# loaded results are the finished step, without a new run: the step list, the card and the next line agree, and Copy
# and Report write what was written before the restart.

.uxl_text <- function(path) {
  dir <- tempfile()
  utils::unzip(path, "word/document.xml", exdir = dir)
  xml <- paste(readLines(file.path(dir, "word", "document.xml"), warn = FALSE, encoding = "UTF-8"), collapse = "")
  lines <- trimws(gsub("<[^>]+>", "", strsplit(xml, "</w:p>", fixed = TRUE)[[1L]]))
  lines[nzchar(lines)]
}

.uxl_content <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "docx") return(.uxl_text(path))
  if (ext == "xlsx") return(unlist(lapply(openxlsx::getSheetNames(path), function(sheet) {
    table <- openxlsx::read.xlsx(path, sheet = sheet)
    c(paste("sheet", sheet, nrow(table), "x", ncol(table)), if (nrow(table)) do.call(paste, table))
  })))
  if (ext %in% c("tsv", "csv", "txt")) return(readLines(path, warn = FALSE))
  unname(tools::md5sum(path))
}

.uxl_snapshot <- function(dir) {
  files <- list.files(dir, recursive = TRUE)
  stats::setNames(lapply(file.path(dir, files), function(f) tryCatch(.uxl_content(f), error = function(e) "unreadable")),
    gsub("[0-9]{8}_[0-9]{6}", "<TIME>", files))
}

test_that("results brought back by a session are the finished step: Copy and Report need no new run", {
  skip_if_no_e2e_browser()
  lane_id <- "prot_dia"
  lane <- read_e2e_manifest()[[lane_id]]
  case_id <- "E2E-UXL-loaded"
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- e2e_proteomics_project_paths(root, case_id)
  base <- e2e_project_base_dir(root, case_id)
  da <- function(input) e2e_input_id("proteomics", "da", input)
  summary_id <- function(input) e2e_input_id("proteomics", "summary", input)
  start <- function(reopen = FALSE) {
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    if (reopen) e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    driver
  }
  page <- function(driver) as.character(driver$get_js(paste0(
    "(document.querySelector('.content-wrapper')||document.body).innerText.replace(/\\n{2,}/g,'\\n')")))
  run_enabled <- function(driver) isTRUE(driver$get_js(paste("(function(){var b=document.querySelector(",
    "'[data-testid=\"prot-da-run\"]'); return !!b && !b.disabled && !b.classList.contains('disabled');})()")))
  first <- start()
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
    e2e_run_prot_da(first, timeout = 240000L)
    e2e_wait_for_step_status(first, "proteomics", "differential_expression", "complete", timeout = 240000L)
    e2e_run_prot_summary_report(first, lane = lane, project_base_dir = base, experiment_label = case_id,
      case_id = paste0(case_id, "-report"), description = "loaded results", timeout = 240000L)
    e2e_wait_for_idle(first, timeout = 600000L)
  }), finally = e2e_stop_driver(first))
  before <- .uxl_snapshot(paths$results_summary_dir)
  expect_gt(length(before), 0L)
  # moved away, so that nothing of the first run can pass for the second's
  expect_true(file.rename(paths$results_summary_dir, paste0(paths$results_summary_dir, "-before")))
  dir.create(paths$results_summary_dir)

  second <- start(reopen = TRUE)
  on.exit(e2e_stop_driver(second), add = TRUE)
  e2e_with_failure_artifacts(second, paste0(case_id, "-reopened"), {
    e2e_switch_workflow_tab(second, "proteomics", "differential_expression")
    e2e_wait_for_selector(second, "prot-tab-da", timeout = 240000L)
    e2e_click_da_load_session(second, "proteomics")
    until <- Sys.time() + 600
    loaded <- FALSE
    while (!loaded && Sys.time() < until) {
      Sys.sleep(3)
      for (button in c("confirm_load_session", "confirm_replace_session")) second$get_js(sprintf(
        "var b=document.getElementById(%s); if (b) b.click(); true", jsonlite::toJSON(da(button), auto_unbox = TRUE)))
      loaded <- isTRUE(second$get_js(paste("Array.from(document.querySelectorAll('.shiny-notification')).some(",
        "function(n){return /Session (of [^\\n]*?)?loaded|Next: (press|open)|Load error|Error loading/.test(n.textContent||'');})")))
    }
    expect_true(loaded)
    message <- as.character(second$get_js(
      "Array.from(document.querySelectorAll('.shiny-notification')).map(function(n){return n.textContent;}).join(' ~ ')"))
    expect_match(message, "Its differential abundance results are shown. Next: open 'Summary and report'.", fixed = TRUE)
    e2e_wait_for_idle(second, timeout = 600000L)
    # no run: the step is done as soon as the session is loaded
    e2e_wait_for_step_status(second, "proteomics", "differential_expression", "complete", timeout = 60000L)
    said <- e2e_read_until(function() page(second), function(x) grepl("Differential abundance finished", x), 120000L)
    expect_match(said, "Differential abundance\nDone", fixed = TRUE)
    expect_false(grepl("Do this now\n6", said, fixed = TRUE), info = said)
    expect_match(said, "Summary and report", fixed = TRUE)
    expect_false(grepl("press Run differential abundance again", said, fixed = TRUE), info = said)
    expect_true(run_enabled(second))

    e2e_switch_workflow_tab(second, "proteomics", "session_summary")
    e2e_wait_for_idle(second, timeout = 600000L)
    said <- page(second)
    expect_false(grepl("go to Differential abundance", said, fixed = TRUE), info = said)
    e2e_set_input_and_idle(second, summary_id("experiment_label"), case_id, timeout = 120000L)
    e2e_set_input_and_idle(second, summary_id("description"), "loaded results", timeout = 120000L)
    e2e_click_summary_action(second, "proteomics", "copy_publication")
    e2e_read_until(function() page(second), function(x) grepl("Files copied to publication directory successfully", x),
      600000L)
    e2e_click_summary_action(second, "proteomics", "generate_report")
    e2e_wait_for_selector(second, "prot-summary-download-report", timeout = 900000L)
    e2e_wait_for_idle(second, timeout = 900000L)
  })
  after <- .uxl_snapshot(paths$results_summary_dir)
  # the report's text and the copied differential abundance tables
  same <- grep("^DIANN_report.*docx$|^Publication_tables/.*(xlsx|tab|tsv)$", names(before), value = TRUE)
  expect_gte(length(same), 4L)
  expect_identical(after[same], before[same])
})
