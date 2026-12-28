library(testthat)

# The app: a proteomics session is loaded in a reopened project, the differential analysis run and the summary written,
# and the Q-value filter is pressed again. The press is refused and changes nothing; Undo goes back to the imported table,
# the Summary then shows no report link and no copy status, and the same steps run again give the same tables.

.uxlf_journey <- function(lane_id) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  case_id <- paste0("E2E-LATE-", lane_id)
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- e2e_proteomics_project_paths(root, case_id)
  base <- e2e_project_base_dir(root, case_id)
  limpa <- identical(lane_id, "prot_dia_limpa")
  da <- function(input) e2e_input_id("proteomics", "da", input)
  qc <- function(input) e2e_input_id("proteomics", "qc", input)
  summary_id <- function(id) jsonlite::toJSON(e2e_input_id("proteomics", "summary", id), auto_unbox = TRUE)
  start <- function(reopen = FALSE) {
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    if (reopen) e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    driver
  }
  shown <- function(driver) driver$get_js(sprintf(paste("({ready: String(window.Shiny.shinyapp.$values[%s]),",
    "status: (document.getElementById(%s) || {textContent: ''}).textContent.trim()})"), summary_id("report_ready"),
    summary_id("copy_status")))
  # The states of the open analysis. A state that was passed before stays in the history, so a step is waited on by the
  # whole history, not by one state being in it.
  history <- function(driver) setdiff(e2e_digest_r6_state_history(e2e_state_digest(driver, timeout = 240000L),
    "proteomics"), "initial")
  wait_history <- function(driver, expected, what) {
    until <- Sys.time() + 600
    while (!identical(history(driver), expected) && Sys.time() < until) Sys.sleep(3)
    e2e_wait_for_idle(driver, timeout = 600000L)
    said <- driver$get_js(paste("Array.from(document.querySelectorAll('.shiny-notification, .modal-content')).map(",
      "function(e){return e.innerText;}).join(' | ')"))
    message(sprintf("%s %s: history=%s | steps=%s | page=%s", case_id, what, paste(history(driver), collapse = ","),
      paste(names(e2e_state_digest(driver)$step_status_per_omic$proteomics),
        unlist(e2e_state_digest(driver)$step_status_per_omic$proteomics), sep = ":", collapse = ","),
      substr(as.character(said), 1L, 1500L)))
    expect_identical(history(driver), expected, info = what)
  }
  marks <- function(driver, expected) {
    for (step in names(expected)) e2e_wait_for_step_status(driver, "proteomics", step, expected[[step]], timeout = 120000L)
  }

  results <- function() {
    directory <- file.path(dirname(paths$results_summary_dir), "..", "results", "proteomics", "da_proteins")
    files <- list.files(normalizePath(directory), pattern = "[.](tsv|csv)$", recursive = TRUE, full.names = TRUE)
    list(md5 = stats::setNames(unname(tools::md5sum(files)), sub(".*/da_proteins/", "", files)), at = file.mtime(files))
  }
  analyse <- function(driver) {
    if (limpa) {
      e2e_run_prot_dia_limpa_qc(driver, timeout = 180000L)
      e2e_wait_for_r6_state(driver, "proteomics", "peptide_count_filtered", timeout = 60000L)
      e2e_run_prot_dia_limpa_normalization_export(driver, timeout = 900000L)
    } else {
      e2e_run_prot_dia_qc(driver, timeout = 180000L)
      e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
      e2e_run_prot_normalization_export(driver, timeout = 900000L)
    }
    e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 900000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
  }
  run_da <- function(driver) {
    e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
    e2e_click_da_run(driver, "proteomics")
    e2e_click_optional_input_id(driver, da("acknowledge_qvalue_warning"), timeout = 240000L)
    e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 600000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
  }

  first <- start()
  tryCatch(e2e_with_failure_artifacts(first, case_id, {
    e2e_assert_project_dirs_exist(paths)
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(first, lane)
    if (limpa) e2e_set_input_and_idle(first, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(first, "proteomics")
    e2e_wait_for_step_status(first, "proteomics", "setup_import", "complete", timeout = 120000L)
    e2e_complete_prot_design_from_manifest(first, lane, timeout = 120000L)
    e2e_wait_for_step_status(first, "proteomics", "design_matrix", "complete", timeout = 120000L)
    analyse(first)
  }), finally = e2e_stop_driver(first))

  second <- start(reopen = TRUE)
  on.exit(e2e_stop_driver(second), add = TRUE)
  e2e_with_failure_artifacts(second, paste0(case_id, "-reopened"), {
    guiEntryInstallUniprotCache(paths)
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
        "function(n){return (n.textContent||'').indexOf(\"Next: press 'Run differential abundance'.\")!==-1;})")))
    }
    expect_true(loaded)
    e2e_wait_for_idle(second, timeout = 600000L)
    run_da(second)
    loaded_values <- results()
    expect_gt(length(loaded_values$md5), 0L)
    e2e_run_prot_summary_report(second, lane = lane, project_base_dir = base, experiment_label = case_id,
      case_id = paste0(case_id, "-report"), description = "late filter after a load", timeout = 600000L)
    e2e_click_summary_action(second, "proteomics", "copy_publication")
    e2e_wait_for_idle(second, timeout = 600000L)
    e2e_click_summary_action(second, "proteomics", "generate_report")
    e2e_wait_for_idle(second, timeout = 600000L)
    before <- e2e_read_until(function() shown(second),
      function(x) identical(tolower(x$ready), "true") && nzchar(x$status), 600000L)
    message(sprintf("%s before the late filter: ready=%s status=[%s]", case_id, before$ready, before$status))
    expect_identical(tolower(before$ready), "true")
    expect_true(nzchar(before$status))

    e2e_switch_workflow_tab(second, "proteomics", "quality_control")
    e2e_wait_for_selector(second, "prot-tab-qc", timeout = 240000L)
    e2e_set_input_and_idle(second, qc("qc_tabs_lfq"), "Peptide QC", timeout = 240000L)
    e2e_set_input_and_idle(second, qc("peptide_qc-peptide_filter_tabs"), "Q-Value Filter", timeout = 240000L)
    second$get_js(paste0("window.__seen=[]; new MutationObserver(function(){document.querySelectorAll(",
      "'.shiny-notification-content-text').forEach(function(e){var t=e.innerText.trim();",
      " if(t && window.__seen.indexOf(t)<0) window.__seen.push(t);});}).observe(document.body,",
      "{childList:true,subtree:true,characterData:true}); true"))
    was <- history(second)
    message(sprintf("%s before the second press: history=%s", case_id, paste(was, collapse = ",")))
    # The loaded analysis has been filtered: a second press is refused, says how to redo it, and changes nothing.
    e2e_click_input_id(second, qc("peptide_qc-qvalue_filter-apply_qvalue_filter"), timeout = 240000L)
    e2e_wait_for_idle(second, timeout = 600000L)
    Sys.sleep(2)
    notes <- e2e_read_until(function() as.character(second$get_js("window.__seen.join(' | ')")),
      "then apply it and the later steps again.")
    message(sprintf("%s the second press says: %s", case_id, notes))
    expect_match(notes, "Q-value Filter is already done", ignore.case = TRUE)
    expect_match(notes, "then apply it and the later steps again.", fixed = TRUE)
    expect_identical(history(second), was)
    expect_identical(shown(second), before)

    e2e_click_input_id(second, qc("peptide_qc-qvalue_filter-revert_qvalue"), timeout = 240000L)
    e2e_wait_for_js(second, "!!document.querySelector('[id$=\"revert_qvalue_confirm\"]')", timeout = 240000L)
    asked <- second$get_js("(document.querySelector('.modal-body') || {textContent: ''}).textContent.trim()")
    message(sprintf("%s Undo asks: %s", case_id, asked))
    second$get_js(paste0("(function(){var b=document.querySelector('[id$=\"revert_qvalue_confirm\"]');",
      " if (b) b.click(); return !!b;})()"))
    wait_history(second, "raw_data_s4", "after Undo")
    marks(second, c(quality_control = "pending", normalization = "disabled", differential_expression = "disabled",
      session_summary = "disabled"))
    said <- as.character(second$get_js("window.__seen.join(' | ')"))
    message(sprintf("%s after Undo: %s", case_id, said))
    started <- Sys.time()
    analyse(second)
    run_da(second)
    # the Summary, opened again: no report link and no copy status of the analysis that was undone
    e2e_switch_workflow_tab(second, "proteomics", "session_summary")
    e2e_wait_for_idle(second, timeout = 600000L)
    Sys.sleep(3)
    left <- shown(second)
    message(sprintf("%s the Summary after Undo and the rerun: ready=%s status=[%s]", case_id, left$ready, left$status))
    expect_false(identical(tolower(left$ready), "true"))
    expect_identical(left$status, "")
    again <- results()
    expect_true(all(again$at >= started - 1))
    expect_identical(again$md5, loaded_values$md5)
    e2e_assert_no_error_notifications(second)
  })
}

test_that("E2E-LATE DIA: a Q-value filter pressed again and undone after a session load", { .uxlf_journey("prot_dia") })
test_that("E2E-LATE DIA with limpa: a Q-value filter pressed again and undone after a session load", { .uxlf_journey("prot_dia_limpa") })
