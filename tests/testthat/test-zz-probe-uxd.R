library(testthat)

# In the real app: after a session load, a saved design folder that has its own model formula is imported. The formula
# box must hold the folder's formula, before and after the run, whether it differs from the loaded run's or equals it.

.uxf2_loaded <- "~ -1 + group"
.uxf2_formulas <- c(different = "~ group + 0", same = "~ -1 + group")

# A copy of a saved design folder whose config.ini names `formula`.
.uxf2_folder <- function(source, formula) {
  folder <- tempfile("uxf2-folder-")
  dir.create(folder)
  stopifnot(all(file.copy(list.files(source, "[.](tab|ini|txt|json|fasta|RDS|rds)$", full.names = TRUE), folder)))
  config <- readLines(file.path(folder, "config.ini"), warn = FALSE)
  line <- paste("formula_string =", formula)
  at <- grep("^\\s*formula_string\\s*=", config)
  config <- if (length(at)) replace(config, at, line) else {
    section <- grep("^\\[deAnalysisParameters\\]", config)
    if (length(section)) append(config, line, section[[1L]]) else c(config, "[deAnalysisParameters]", line)
  }
  writeLines(config, file.path(folder, "config.ini"))
  folder
}

.uxf2_box <- function(driver, omic, tab) {
  e2e_switch_workflow_tab(driver, omic, tab, timeout = 240000L)
  Sys.sleep(8)
  e2e_wait_for_idle(driver, timeout = 240000L)
  driver$get_value(input = e2e_input_id(omic, "da", "formula_string"))
}

.uxf2_load <- function(driver, omic) {
  until <- Sys.time() + 600
  said <- ""
  while (!grepl("loaded[.]", said) && Sys.time() < until) {
    Sys.sleep(1)
    for (confirm in c("confirm_load_session", "confirm_replace_session")) driver$get_js(sprintf(
      "var b=document.getElementById(%s); if (b) b.click(); true",
      jsonlite::toJSON(e2e_input_id(omic, "da", confirm), auto_unbox = TRUE)))
    said <- as.character(driver$get_js(
      "Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' ')"))
  }
  e2e_wait_for_idle(driver, timeout = 600000L)
}

.uxf2_start <- function(omic, label, root, reopen = FALSE) {
  driver <- e2e_new_app_driver(case_id = paste0(label, if (reopen) "-again"), launch_surface = "run_app",
    timeout = 60000L, load_timeout = 180000L)
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, timeout = 60000L)
  e2e_complete_project_setup(driver, label, root, timeout = 60000L)
  if (reopen) e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
  e2e_wait_for_idle(driver, timeout = 240000L)
  driver
}

.uxf2_wait_for_file <- function(path) {
  until <- Sys.time() + 300
  while (!file.exists(path)) {
    if (Sys.time() > until) stop("Timed out waiting for the session file", call. = FALSE)
    Sys.sleep(1)
  }
}


.probe_look <- function(driver) driver$get_js(paste0("(function(){ function t(s){return Array.from(document.querySelectorAll(s))",
  ".map(function(e){return (e.textContent||'').replace(/\\s+/g,' ').trim().slice(0,250);}).filter(Boolean);} ",
  "var b=document.querySelector('[data-testid=lipid-norm-run]'); ",
  "return JSON.stringify({busy: document.documentElement.classList.contains('shiny-busy'), ",
  "run_disabled: b?b.disabled:'no button', run_shown: b?!!b.offsetParent:false, ",
  "step: t('[id$=norm_next_step]'), notices: t('.shiny-notification'), modal: t('.modal.in, .modal.show'), ",
  "status: t('[id$=norm_status], .omic-status, .omic-next, [data-testid=omic-next-line]'), ",
  "errors: t('.shiny-output-error'), ruv: (function(){var r=document.querySelector('[id$=norm-ruv_design] input:checked'); return r?r.value:'none checked';})()}); })()"))

.probe_normalise <- function(driver, what) {
  omic <- "lipidomics"
  norm <- function(input) e2e_input_id(omic, "norm", input)
  say <- function(...) cat("\nPROBE", what, "|", format(Sys.time(), "%H:%M:%S"), "|", ..., "\n")
  say("before QC", .probe_look(driver))
  e2e_run_lipid_qc_finalize(driver, timeout = 120000L)
  say("after QC finalise", .probe_look(driver))
  e2e_switch_workflow_tab(driver, omic, "norm", timeout = 240000L)
  e2e_wait_for_selector(driver, "lipid-tab-norm", timeout = 240000L)
  say("norm tab", .probe_look(driver))
  e2e_set_input_and_idle(driver, norm("apply_itsd"), FALSE, timeout = 240000L)
  e2e_set_input_and_idle(driver, norm("norm_method"), "none", timeout = 240000L)
  e2e_choose_ruv_design(driver, omic, "none", timeout = 240000L)
  say("before press", .probe_look(driver))
  e2e_click_testid(driver, "lipid-norm-run", timeout = 240000L)
  for (i in seq_len(48L)) {
    now <- .probe_look(driver)
    say("poll", i, now)
    if (grepl("Step 1 of 2 done", now, fixed = TRUE)) break
    Sys.sleep(5)
  }
  log <- utils::capture.output(print(driver$get_logs()))
  for (line in utils::tail(log[!grepl("\\$id|^\\s*$|stdout -----------\\s*$| : /tmp", log)], 120L)) say("LOG", substr(line, 1L, 400L))
}

test_that("PROBE lipid normalisation after a load and a design folder", {
  skip_if_no_e2e_browser()
  omic <- "lipidomics"
  lane <- read_e2e_manifest()[["lipid_canonical"]]
  root <- file.path(tempdir(), paste0("PROBE-UXD-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  input <- function(tab, id) e2e_input_id(omic, tab, id)
  source_dir <- e2e_lipidomics_project_paths(root, "PROBE-a")$source_dir
  first <- .uxf2_start(omic, "PROBE-a", root)
  on.exit(e2e_stop_driver(first), add = TRUE)
  e2e_with_failure_artifacts(first, "PROBE-a", {
    e2e_upload_lane_inputs(first, lane)
    e2e_click_process_import(first, omic)
    e2e_answer_start_again(first)
    e2e_wait_for_step_status(first, omic, "setup_import", "complete", timeout = 120000L)
    e2e_complete_lipid_design_from_manifest(first, lane, timeout = 180000L)
    e2e_wait_for_step_status(first, omic, "design_matrix", "complete", timeout = 180000L)
    .probe_normalise(first, "fresh-project")
    e2e_switch_workflow_tab(first, omic, "norm", timeout = 240000L)
    e2e_set_input_and_idle(first, input("norm", "norm_qc_tabs"), "Correlation Filtering", timeout = 240000L)
    e2e_click_input_id(first, input("norm", "skip_correlation_filter"), timeout = 240000L)
    e2e_wait_for_norm_step(first, omic, 2L, 240000L)
    e2e_click_norm_export(first, omic)
    e2e_switch_workflow_tab(first, omic, "de", timeout = 240000L)
    e2e_set_input_and_idle(first, input("da", "formula_string"), .uxf2_loaded, timeout = 240000L)
    e2e_click_da_run(first, omic, timeout = 240000L)
    e2e_wait_for_step_status(first, omic, "differential_analysis", "complete", timeout = 240000L)
    e2e_switch_workflow_tab(first, omic, "norm", timeout = 240000L)
    e2e_click_norm_export(first, omic)
    .uxf2_wait_for_file(file.path(source_dir, "filtered_session_latest.json"))
    Sys.sleep(10)
    e2e_wait_for_idle(first, timeout = 240000L)
  })
  e2e_stop_driver(first)
  folder <- .uxf2_folder(source_dir, .uxf2_formulas[["different"]])
  archive <- list.files(source_dir, "[.]msdia[.]tar$", full.names = TRUE)
  archive <- archive[which.max(file.mtime(archive))]

  load_it <- function(driver) {
    e2e_switch_workflow_tab(driver, omic, "de", timeout = 240000L)
    e2e_upload_file(driver, input("da", "session_archive_standard"), archive)
    Sys.sleep(5)
    e2e_wait_for_idle(driver, timeout = 240000L)
    e2e_click_testid(driver, "lipid-da-load-session", timeout = 240000L)
    .uxf2_load(driver, omic)
  }
  import_folder <- function(driver) {
    e2e_switch_workflow_tab(driver, omic, "design", timeout = 240000L)
    e2e_click_input_id(driver, input("design", "show_import_modal"), timeout = 120000L)
    e2e_set_input_and_idle(driver, input("design", "import_dir"), folder, timeout = 60000L)
    e2e_click_input_id(driver, input("design", "confirm_import"), timeout = 120000L)
    e2e_answer_start_again(driver)
    e2e_click_optional_input_id(driver, input("design", "confirm_design_resave"), timeout = 120000L)
    e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
  }
  # the failing path first, then each half of it alone
  for (case in c("load-and-folder", "load-only")) {
    second <- .uxf2_start(omic, paste0("PROBE-", case), root)
    tryCatch(e2e_with_failure_artifacts(second, paste0("PROBE-", case), {
      load_it(second)
      cat("\nPROBE", case, "| after load |", .probe_look(second), "\n")
      if (case == "load-and-folder") import_folder(second)
      cat("\nPROBE", case, "| after import |", .probe_look(second), "\n")
      .probe_normalise(second, case)
    }), error = function(e) cat("\nPROBE", case, "| ERROR |", conditionMessage(e), "\n"))
    e2e_stop_driver(second)
  }
  expect_true(TRUE)
})
