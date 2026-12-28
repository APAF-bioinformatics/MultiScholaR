library(testthat)

# Diagnostic (audit fault 8), synthetic data: DIA with saved results, the app closed and reopened, 'Load Filtered
# Session', then straight to Summary: Copy, then Report. What both write is compared with what was written before.

.d8_text <- function(path) {
  dir <- tempfile()
  utils::unzip(path, "word/document.xml", exdir = dir)
  xml <- paste(readLines(file.path(dir, "word", "document.xml"), warn = FALSE, encoding = "UTF-8"), collapse = "")
  lines <- trimws(gsub("<[^>]+>", "", strsplit(xml, "</w:p>", fixed = TRUE)[[1L]]))
  lines[nzchar(lines)]
}

.d8_content <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "docx") return(.d8_text(path))
  if (ext == "xlsx") return(unlist(lapply(openxlsx::getSheetNames(path), function(sheet) {
    table <- openxlsx::read.xlsx(path, sheet = sheet)
    c(paste("sheet", sheet, nrow(table), "x", ncol(table)), if (nrow(table)) do.call(paste, table))
  })))
  if (ext %in% c("tsv", "csv", "txt")) return(readLines(path, warn = FALSE))
  unname(tools::md5sum(path))
}

.d8_snapshot <- function(dir) {
  files <- list.files(dir, recursive = TRUE)
  stats::setNames(lapply(file.path(dir, files), function(f) tryCatch(.d8_content(f), error = function(e) "unreadable")),
    gsub("[0-9]{8}_[0-9]{6}", "<TIME>", files))
}

.d8_compare <- function(before, after) {
  for (name in union(names(before), names(after))) {
    a <- before[[name]]
    b <- after[[name]]
    state <- if (is.null(a)) "ONLY-AFTER" else if (is.null(b)) "MISSING-AFTER" else
      if (identical(a, b)) "same" else "DIFFERS"
    cat("D8FILE", state, name, "\n")
    if (state == "DIFFERS" && !grepl("[.](png|pdf|svg|rds)$", name, ignore.case = TRUE)) {
      gone <- utils::head(setdiff(a, b), 15L)
      came <- utils::head(setdiff(b, a), 15L)
      if (length(gone)) cat(paste("D8  before:", substr(gone, 1L, 200L)), sep = "\n")
      if (length(came)) cat(paste("D8  after: ", substr(came, 1L, 200L)), sep = "\n")
    }
  }
}

test_that("diagnostic: Copy and Report after Load Filtered Session, without a new run", {
  skip_if_no_e2e_browser()
  lane_id <- "prot_dia"
  lane <- read_e2e_manifest()[[lane_id]]
  case_id <- "E2E-D8-prot_dia"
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
  page <- function(driver, when) {
    cat("\n---- D8 PAGE", when, "----\n")
    cat(as.character(driver$get_js(paste0("(function(){var c=document.querySelector('.content-wrapper')||document.body;",
      "return c.innerText.replace(/\\n{2,}/g,'\\n').slice(0,3500);})()"))), "\n")
    cat("D8 notes:", as.character(driver$get_js(paste("Array.from(document.querySelectorAll(",
      "'.shiny-notification,.modal-body')).map(function(e){return e.innerText.replace(/\\n+/g,' ');}).join(' || ')"))), "\n")
    cat("D8 run button:", as.character(driver$get_js(paste("(function(){var b=document.querySelector(",
      "'[data-testid=\"prot-da-run\"]'); return b ? (b.disabled||b.classList.contains('disabled') ? 'disabled: ' :",
      "'enabled: ') + b.textContent.trim() : 'absent';})()"))), "\n")
  }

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
      case_id = paste0(case_id, "-report"), description = "fault 8 diagnostic", timeout = 240000L)
    e2e_wait_for_idle(first, timeout = 600000L)
    page(first, "summary before the restart")
  }), finally = e2e_stop_driver(first))
  cat("D8 summary dir:", paths$results_summary_dir, "\n")
  before <- .d8_snapshot(paths$results_summary_dir)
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
        "function(n){return /Session loaded|Next: press|Load error|Error loading/.test(n.textContent||'');})")))
    }
    expect_true(loaded)
    e2e_wait_for_idle(second, timeout = 600000L)
    Sys.sleep(5)
    page(second, "differential page after the load")

    e2e_switch_workflow_tab(second, "proteomics", "session_summary")
    e2e_wait_for_idle(second, timeout = 600000L)
    page(second, "summary after the load")
    e2e_set_input_and_idle(second, summary_id("experiment_label"), case_id, timeout = 120000L)
    e2e_set_input_and_idle(second, summary_id("description"), "fault 8 diagnostic", timeout = 120000L)
    e2e_click_summary_action(second, "proteomics", "copy_publication")
    Sys.sleep(5)
    e2e_wait_for_idle(second, timeout = 600000L)
    page(second, "after Copy")
    e2e_click_summary_action(second, "proteomics", "generate_report")
    Sys.sleep(10)
    e2e_wait_for_idle(second, timeout = 900000L)
    Sys.sleep(5)
    e2e_wait_for_idle(second, timeout = 900000L)
    page(second, "after Report")
  })
  .d8_compare(before, .d8_snapshot(paths$results_summary_dir))
})
