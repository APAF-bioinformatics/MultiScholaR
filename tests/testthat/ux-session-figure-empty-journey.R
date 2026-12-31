# A project's session file loaded into a new, empty project in the browser, then Copy: the correlation filter's figure is
# delivered, the same file. Made-up data only. Sourced by the test files of each route.

.uxg_journey <- function(lane_id) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  limpa <- identical(lane_id, "prot_dia_limpa")
  name <- if (limpa) "12_samplecorr_filtered_combined_plots.png" else "12_correlation_filtered_combined_plots.png"
  case_id <- paste0("E2E-FIGEMPTY-", lane_id)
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
  # Save and Copy on the Summary page: Copy's lines and the files it delivered
  copy <- function(driver, what, project_root) {
    e2e_switch_workflow_tab(driver, "proteomics", "session_summary")
    e2e_wait_for_selector(driver, "prot-tab-session-summary", timeout = 240000L)
    for (input in list(c("experiment_label", case_id), c("description", what))) {
      e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "summary", input[[1L]]), input[[2L]], timeout = 240000L)
    }
    for (action in c("save_workflow_args", "copy_publication")) {
      e2e_click_summary_action(driver, "proteomics", action)
      e2e_wait_for_idle(driver, timeout = 600000L)
    }
    # no differential analysis was run, so Copy asks first: go on without it
    asked <- driver$get_js(sprintf("var b=document.getElementById(%s); if (b) { b.click(); true } else { false }",
      jsonlite::toJSON(e2e_input_id("proteomics", "summary", "without_da_go"), auto_unbox = TRUE)))
    expect_true(isTRUE(asked), info = what)
    e2e_wait_for_idle(driver, timeout = 600000L)
    card <- as.character(driver$get_js(sprintf("var c=document.getElementById(%s); c ? c.textContent : ''",
      jsonlite::toJSON(e2e_input_id("proteomics", "summary", "copy_status"), auto_unbox = TRUE))))
    delivered <- list.files(project_root, recursive = TRUE, all.files = TRUE)
    delivered <- delivered[grepl("results_summary/proteomics/", delivered, fixed = TRUE)]
    delivered <- sort(sub("^.*results_summary/proteomics/", "", delivered))
    message(sprintf("---- %s %s copy lines [%s]", case_id, what, card))
    message(sprintf("---- %s %s delivered [%s]", case_id, what, toString(delivered)))
    list(card = card, delivered = delivered)
  }
  original <- new.env()

  first <- start(file.path(root, "from"))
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
      if (identical(lane_id, "prot_dia")) e2e_run_prot_dia_qc(first, timeout = 180000L) else
        e2e_run_prot_protein_qc(first, timeout = 180000L)
      e2e_wait_for_step_status(first, "proteomics", "quality_control", "complete", timeout = 180000L)
      e2e_run_prot_normalization_export(first, timeout = 900000L)
    }
    e2e_wait_for_step_status(first, "proteomics", "normalization", "complete", timeout = 900000L)
    original$copy <- copy(first, "original", file.path(root, "from"))
  }), finally = e2e_stop_driver(first))
  exported <- list.files(paths$source_dir, "[.]msdia[.]tar$", full.names = TRUE)
  exported <- exported[which.max(file.mtime(exported))]
  figure <- list.files(file.path(root, "from"), paste0("^", name, "$"), recursive = TRUE, full.names = TRUE)
  figure <- figure[grepl("filtering_qc", figure, fixed = TRUE)]
  expect_length(exported, 1L)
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
    second$get_js(paste0("window.__seen=[]; new MutationObserver(function(){document.querySelectorAll(",
      "'.shiny-notification').forEach(function(e){var t=e.textContent.trim();",
      " if(t && window.__seen.indexOf(t)<0) window.__seen.push(t);});}).observe(document.body,",
      "{childList:true,subtree:true,characterData:true}); true"))
    e2e_click_da_load_session(second, "proteomics")
    into <- file.path(root, "into")
    until <- Sys.time() + 300
    loaded <- FALSE
    while (!loaded && Sys.time() < until) {
      Sys.sleep(3)
      for (button in c("confirm_load_session", "confirm_replace_session")) second$get_js(sprintf(
        "var b=document.getElementById(%s); if (b) b.click(); true", jsonlite::toJSON(da(button), auto_unbox = TRUE)))
      said <- as.character(second$get_js("window.__seen.join(' // ')"))
      loaded <- length(list.files(into, paste0("^", name, "$"), recursive = TRUE)) > 0L ||
        any(grepl("Session loaded|This session does not record", said))
      if (any(grepl("Load error|not a saved MultiScholaR session", said))) break
    }
    e2e_wait_for_idle(second, timeout = 600000L)
    said <- as.character(second$get_js("window.__seen.join(' // ')"))
    message(sprintf("---- %s load said [%s]", case_id, said))
    expect_true(loaded, info = said)
    restored <- list.files(into, paste0("^", name, "$"), recursive = TRUE, full.names = TRUE)
    note <- list.files(into, "^[.]correlation_figure[.]json$", recursive = TRUE, full.names = TRUE, all.files = TRUE)
    message(sprintf("---- %s restored figure [%s] note [%s]", case_id, toString(sub(into, "", restored, fixed = TRUE)),
      toString(vapply(note, function(file) paste(readLines(file, warn = FALSE), collapse = ""), character(1)))))
    loaded_copy <- copy(second, "loaded", into)
    card <- loaded_copy$card
    message(sprintf("---- %s delivered by the original and not by the loaded project [%s]", case_id,
      toString(setdiff(original$copy$delivered, loaded_copy$delivered))))
    expect_true(nzchar(card))
    expect_false(grepl("Correlation Filtered Plots", card, fixed = TRUE), info = card)
    copied <- list.files(into, paste0("^", name, "$"), recursive = TRUE, full.names = TRUE)
    copied <- copied[grepl("QC_figures", copied, fixed = TRUE)]
    expect_length(copied, 1L)
    expect_identical(unname(tools::md5sum(copied)), unname(tools::md5sum(figure)))
  })
}
