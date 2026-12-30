# The app, one window: a proteomics session is exported, the comparisons are changed on the Design page, and the
# window's own export is loaded again. What the page, the analysis, the project's files and the copy then hold.
# Routes: "copied" (analysis and copy before the change, so that the copy's session file is the latest), "analysed"
# (analysis before the change), "plain" (nothing between the export and the change).

.uxr_pairs <- function(text) {
  found <- unlist(regmatches(text, gregexpr("(group)?(KO|WT)(_vs_|-)(group)?(KO|WT)", text)))
  sort(unique(gsub("group", "", gsub("_vs_", "-", found))))
}

.uxr_design <- function(driver, lane, contrasts) {
  design <- e2e_read_lane_design(lane)
  builder <- function(input) e2e_input_id("proteomics", "design", paste0("builder-", input))
  e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
  e2e_wait_for_selector(driver, "prot-tab-design", timeout = 180000L)
  e2e_set_input_and_idle(driver, builder("main_tabs"), "Factors", timeout = 180000L)
  for (group in unique(design$group)) {
    e2e_set_input_and_idle(driver, builder("new_factor"), group, timeout = 180000L)
    e2e_click_input_id(driver, builder("add_factor"), timeout = 180000L)
  }
  e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = 180000L)
  runs <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = 180000L)
  for (group in unique(design$group)) {
    e2e_set_selectize_values(driver, builder("selected_runs"),
      e2e_match_available_values(design$sample[design$group == group], runs), timeout = 180000L)
    e2e_wait_for_input_id(driver, builder("replicate_start"), timeout = 180000L)
    e2e_set_selectize_values(driver, builder("factor1_select"), group, timeout = 180000L, multiple = FALSE)
    e2e_click_input_id(driver, builder("assign_metadata"), timeout = 180000L)
  }
  .uxr_add(driver, contrasts)
  e2e_click_input_id(driver, builder("save_results"), timeout = 180000L)
}

.uxr_add <- function(driver, contrasts) {
  builder <- function(input) e2e_input_id("proteomics", "design", paste0("builder-", input))
  for (contrast in contrasts) {
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = 180000L)
    choices <- e2e_selectize_option_values(driver, builder("contrast_group1"), timeout = 180000L)
    parts <- strsplit(contrast, "_vs_", fixed = TRUE)[[1L]]
    for (i in 1:2) e2e_set_selectize_values(driver, builder(paste0("contrast_group", i)),
      e2e_match_available_values(parts[[i]], choices), timeout = 180000L, multiple = FALSE)
    e2e_click_input_id(driver, builder("add_contrast"), timeout = 180000L)
    e2e_wait_for_idle(driver, timeout = 180000L)
  }
}

# change: the comparisons listed afterwards (character(0) = none); save = FALSE leaves them typed, not saved
.uxr_journey <- function(lane_id, session_list, change, route, save = TRUE, case_id) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  limpa <- identical(lane_id, "prot_dia_limpa")
  da <- function(input) e2e_input_id("proteomics", "da", input)
  design_id <- function(input) e2e_input_id("proteomics", "design", paste0("builder-", input))
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- e2e_proteomics_project_paths(root, case_id)
  note <- function(what, value) message(sprintf("---- %s %s: %s", case_id, what, paste(value, collapse = " ")))
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  text_of <- function(id) as.character(driver$get_js(sprintf(
    "var e=document.getElementById(%s); e ? e.textContent.trim() : ''", jsonlite::toJSON(id, auto_unbox = TRUE))))
  watch <- function() driver$get_js(paste0("window.__seen=[]; if (!window.__watch) { window.__watch=new MutationObserver(",
    "function(){document.querySelectorAll('.shiny-notification, .modal-body').forEach(function(e){",
    "var t=e.textContent.trim(); if(t && window.__seen.indexOf(t)<0) window.__seen.push(t);});});",
    "window.__watch.observe(document.body,{childList:true,subtree:true,characterData:true}); } true"))
  seen <- function() as.character(driver$get_js("window.__seen.join(' | ')"))
  run_da <- function() {
    e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
    e2e_click_da_run(driver, "proteomics")
    e2e_click_optional_input_id(driver, da("acknowledge_qvalue_warning"), timeout = 240000L)
    e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 600000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
  }
  copy <- function() {
    e2e_switch_workflow_tab(driver, "proteomics", "session_summary")
    e2e_wait_for_idle(driver, timeout = 600000L)
    note("reasons shown before the copy", driver$get_js(paste0("Array.from(document.querySelectorAll('[id*=summary][id$=_why]'))",
      ".map(function(e){return e.textContent.trim();}).filter(Boolean).join(' | ')")))
    state <- function() driver$get_js(paste0("var b=Array.from(document.querySelectorAll('button[id$=copy_to_publication]'))[0];",
      " var w=document.querySelector('[id$=copy_to_publication_why]'); var l=document.querySelector('input[id$=experiment_label]');",
      " JSON.stringify({disabled: b ? b.disabled : null, why: w ? w.textContent.trim() : null, label: l ? l.value : null})"))
    # the button's own counter as the server holds it: does a press reach the server?
    button <- e2e_input_id("proteomics", "summary", "copy_to_publication")
    counted <- function() tryCatch(format(unclass(driver$get_value(input = button))), error = conditionMessage)
    note("copy button id on the page", driver$get_js(sprintf("!!document.getElementById(%s)",
      jsonlite::toJSON(button, auto_unbox = TRUE))))
    note("server's press count before", counted())
    note("copy button before the press", state())
    e2e_click_summary_action(driver, "proteomics", "copy_publication")
    e2e_wait_for_idle(driver, timeout = 600000L)
    note("copy button after the press", state())
    note("server's press count after", counted())
    note("dropped messages in the browser log", sum(grepl("in an unexpected state",
      as.character(unlist(driver$get_logs(), use.names = FALSE)), fixed = TRUE)))
  }
  page_list <- function() {
    e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
    e2e_wait_for_idle(driver, timeout = 240000L)
    text_of(design_id("defined_contrasts_display"))
  }
  contrast_file <- function() {
    file <- file.path(paths$source_dir, "contrast_strings.tab")
    if (file.exists(file)) paste(readLines(file, warn = FALSE), collapse = " ; ") else "(no file)"
  }
  results_since <- function(since) {
    directory <- file.path(dirname(dirname(paths$source_dir)), "results", "proteomics", "da_proteins")
    files <- list.files(directory, pattern = "[.](tsv|csv|tab)$", recursive = TRUE, full.names = TRUE)
    files <- files[file.mtime(files) > since]
    note("result files written", basename(files))
    .uxr_pairs(c(basename(files), unlist(lapply(files, readLines, warn = FALSE))))
  }
  got <- list()
  tryCatch(e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(driver, lane)
    if (limpa) e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
    .uxr_design(driver, lane, session_list)
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 180000L)
    if (limpa) {
      e2e_run_prot_dia_limpa_qc(driver, timeout = 180000L)
      e2e_wait_for_r6_state(driver, "proteomics", "peptide_count_filtered", timeout = 60000L)
      e2e_run_prot_dia_limpa_normalization_export(driver, timeout = 900000L)
    } else {
      if (identical(lane_id, "prot_dia")) e2e_run_prot_dia_qc(driver, timeout = 180000L) else
        e2e_run_prot_protein_qc(driver, timeout = 120000L)
      e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
      e2e_run_prot_normalization_export(driver, timeout = 900000L)
    }
    e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 900000L)
    if (route != "plain") run_da()
    if (route == "copied") copy()

    # the change on the Design page
    e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
    e2e_set_input_and_idle(driver, design_id("main_tabs"), "Contrasts", timeout = 180000L)
    remove <- jsonlite::toJSON(design_id("defined_contrasts_display"), auto_unbox = TRUE)
    for (i in 1:4) {
      driver$get_js(sprintf("var e=document.getElementById(%s); var b=e&&e.querySelector('button'); if(b) b.click(); true",
        remove))
      e2e_wait_for_idle(driver, timeout = 180000L)
    }
    .uxr_add(driver, change)
    if (save) {
      watch()
      e2e_click_input_id(driver, design_id("save_results"), timeout = 180000L)
      e2e_wait_for_idle(driver, timeout = 600000L)
      driver$get_js(sprintf("var b=document.getElementById(%s); if (b) b.click(); true",
        jsonlite::toJSON(e2e_input_id("proteomics", "design", "confirm_design_resave"), auto_unbox = TRUE)))
      Sys.sleep(3)
      e2e_wait_for_idle(driver, timeout = 600000L)
      note("save said", seen())
    }
    note("file before the load", contrast_file())

    e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
    watch()
    e2e_click_da_load_session(driver, "proteomics")
    until <- Sys.time() + 300
    said <- ""
    while (!grepl("Next: (press 'Run differential abundance'|open 'Summary and report')|Next: No comparison is saved|not opened|Error",
        said) && Sys.time() < until) {
      Sys.sleep(2)
      for (button in c("confirm_load_session", "confirm_replace_session")) driver$get_js(sprintf(
        "var b=document.getElementById(%s); if (b) b.click(); true", jsonlite::toJSON(da(button), auto_unbox = TRUE)))
      said <- seen()
    }
    e2e_wait_for_idle(driver, timeout = 600000L)
    got$said <- seen()
    note("load said", got$said)
    got$status <- tryCatch(e2e_digest_step_status(e2e_state_digest(driver), "proteomics", "differential_expression"),
      error = conditionMessage)
    note("analysis step after the load", got$status)
    got$da_status <- text_of(da("da_status"))
    note("analysis status after the load", got$da_status)
    got$page <- page_list()
    note("design page list", got$page)
    since <- Sys.time()
    Sys.sleep(2)
    # no comparison in use: the run is refused
    if (!length(.uxr_pairs(if (save) change else session_list))) {
      watch()
      e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
      e2e_wait_for_idle(driver, timeout = 600000L)
      # the Run button is off and says why; a press on it does nothing
      got$run_off <- isTRUE(driver$get_js(sprintf("var b=document.getElementById(%s); !!(b && b.disabled)",
        jsonlite::toJSON(da("run_da_analysis"), auto_unbox = TRUE))))
      got$run_why <- text_of(da("run_da_analysis_why"))
      note("run button", paste("off:", got$run_off, "why:", got$run_why))
      e2e_click_da_run(driver, "proteomics")
      Sys.sleep(3)
      e2e_wait_for_idle(driver, timeout = 600000L)
      got$refused <- paste(got$run_why, text_of(da("da_status")), seen())
      note("run said", got$refused)
      got$tested <- results_since(since)
      got$file <- contrast_file()
      return(got)
    }
    run_da()
    got$da <- text_of(da("contrasts_display"))
    note("analysis page list", got$da)
    got$tested <- results_since(since)
    note("tested", got$tested)
    got$file <- contrast_file()
    note("contrast_strings.tab", got$file)
    since <- Sys.time()
    Sys.sleep(2)
    watch()
    copy()
    copied <- list.files(root, pattern = "^contrasts_tbl[.]tab$", recursive = TRUE, full.names = TRUE)
    copied <- copied[file.mtime(copied) > since]
    got$copy <- if (length(copied)) paste(unlist(lapply(copied, readLines, warn = FALSE)), collapse = " ; ") else "(none written)"
    note("copy contrasts_tbl.tab", got$copy)
    got$copy_said <- paste(c(text_of(e2e_input_id("proteomics", "summary", "copy_status")), seen()), collapse = " ")
    note("copy said", got$copy_said)
  }), finally = e2e_stop_driver(driver))
  got
}

# The rule: the list saved last in the window is used everywhere. For "analysed" the load is refused (the analysis has
# moved the project past the export); the saved list stays in use all the same.
# With no comparison saved, none is compared (owner decision of 29 Dec 2026).
.uxr_expect <- function(got, session_list, change, route, typed = change) {
  wanted <- .uxr_pairs(change)
  none <- "No comparison is saved. Go to Design, add one or press 'Add every pair', and save."
  if (identical(route, "analysed")) {
    expect_match(got$said, "not opened", fixed = TRUE)
    expect_match(got$said, paste("Nothing was changed.", if (length(wanted))
      "The analysis can go on with the comparisons on the Design page." else none), fixed = TRUE)
    expect_false(grepl("run Quality Control", got$said, fixed = TRUE), info = got$said)
  } else {
    # results whose comparisons were since removed stay open, said to be for the earlier list: the next step is then
    # the report
    removed <- !length(wanted) && length(.uxr_pairs(session_list)) > 0L
    expect_match(got$said, if (length(wanted)) "Next: (press 'Run differential abundance'|open 'Summary and report')" else
      if (removed && route == "copied") "Its differential abundance results are shown[.] Next: open 'Summary and report'" else
      "Next: No comparison is saved[.] Go to Design")
    kept <- if (length(wanted)) "The comparisons saved since the export are kept." else
      "No comparison has been saved since the export."
    if (identical(.uxr_pairs(session_list), wanted)) expect_false(grepl("saved since the export", got$said,
      fixed = TRUE)) else expect_match(got$said, kept, fixed = TRUE)
    # results are shown as complete only beside the comparisons they were made with
    shown <- grepl("Analysis Complete", got$da_status, fixed = TRUE)
    expect_identical(shown, route == "copied" && (removed || identical(.uxr_pairs(session_list), wanted)),
      info = got$da_status)
    if (shown && removed) expect_match(got$da_status, "these results are for the earlier list", fixed = TRUE)
  }
  # the Design page keeps what was typed and not saved
  expect_identical(.uxr_pairs(got$page), .uxr_pairs(typed), info = got$page)
  expect_identical(.uxr_pairs(got$file), wanted, info = got$file)
  if (!length(wanted)) {
    expect_true(got$run_off, info = got$run_why)
    expect_match(got$refused, none, fixed = TRUE)
    expect_length(got$tested, 0L)
    return(invisible(NULL))
  }
  expect_identical(got$tested, wanted)
  # the copy is refused while the earlier analysis's files are in the results folder: it then copies no list at all
  if (identical(got$copy, "(none written)")) {
    expect_match(got$copy_said, "files that no differential analysis of this session made")
  } else {
    expect_identical(.uxr_pairs(got$copy), wanted, info = got$copy)
    expect_identical(.uxr_pairs(got$copy), got$tested, info = got$copy)
  }
}

.uxr_case <- function(lane_id, session_list, change, route, save = TRUE) {
  label <- function(x) if (length(x)) paste(x, collapse = "+") else "none"
  case_id <- paste("E2E-REOPEN", lane_id, route, label(session_list), label(change), if (save) "saved" else "typed", sep = "-")
  testthat::test_that(case_id, {
    got <- .uxr_journey(lane_id, session_list, change, route, save, case_id = case_id)
    .uxr_expect(got, session_list, if (save) change else session_list, route, typed = change)
  })
}
