library(testthat)

# The app: a proteomics design saved without comparisons compares every pair of groups. The session it exports opens in
# its own project and in a new, empty one, shows no comparisons there, and gives the same differential tables.

.uxn_tables <- function(source_dir) {
  directory <- normalizePath(file.path(dirname(dirname(source_dir)), "results", "proteomics", "da_proteins"))
  files <- sort(list.files(directory, pattern = "[.](tsv|csv)$", recursive = TRUE))
  stats::setNames(unname(tools::md5sum(file.path(directory, files))), files)
}

.uxn_journey <- function(lane_id) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  lane$expected_contrasts <- character(0)
  case_id <- paste0("E2E-NOCMP-", lane_id)
  limpa <- identical(lane_id, "prot_dia_limpa")
  da <- function(input) e2e_input_id("proteomics", "da", input)
  folder <- function(label) {
    root <- file.path(tempdir(), paste0(label, "-", Sys.getpid()))
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    root
  }
  start <- function(label, root, reopen = FALSE) {
    driver <- e2e_new_app_driver(case_id = label, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, label, root, timeout = 60000L)
    if (reopen) e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    driver
  }
  text_of <- function(driver, id) as.character(driver$get_js(sprintf(
    "var e=document.getElementById(%s); e ? e.textContent.trim() : ''", jsonlite::toJSON(id, auto_unbox = TRUE))))
  run_da <- function(driver) {
    e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
    e2e_click_da_run(driver, "proteomics")
    e2e_click_optional_input_id(driver, da("acknowledge_qvalue_warning"), timeout = 240000L)
    e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 600000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
  }
  # the report and the copy, and every notification on the page while they are made
  deliver <- function(driver, what) {
    driver$get_js("document.querySelectorAll('.shiny-notification').forEach(function(n){n.remove();}); true")
    e2e_switch_workflow_tab(driver, "proteomics", "session_summary")
    for (action in c("copy_publication", "generate_report")) {
      e2e_click_summary_action(driver, "proteomics", action)
      e2e_wait_for_idle(driver, timeout = 600000L)
    }
    said <- as.character(driver$get_js(
      "Array.from(document.querySelectorAll('.shiny-notification')).map(function(n){return n.textContent;}).join(' | ')"))
    status <- text_of(driver, e2e_input_id("proteomics", "summary", "copy_status"))
    message(sprintf("---- %s %s: copy status [%s]\nnotifications [%s]", case_id, what, status, said))
  }
  load <- function(driver) {
    e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
    # a notification goes after some seconds: every one is kept
    driver$get_js(paste0("window.__seen=[]; new MutationObserver(function(){document.querySelectorAll(",
      "'.shiny-notification').forEach(function(e){var t=e.textContent.trim();",
      " if(t && window.__seen.indexOf(t)<0) window.__seen.push(t);});}).observe(document.body,",
      "{childList:true,subtree:true,characterData:true}); true"))
    e2e_click_da_load_session(driver, "proteomics")
    until <- Sys.time() + 300
    said <- ""
    while (!grepl("Next: (press 'Run differential abundance'|open 'Summary and report')", said) && Sys.time() < until) {
      Sys.sleep(2)
      for (button in c("confirm_load_session", "confirm_replace_session")) driver$get_js(sprintf(
        "var b=document.getElementById(%s); if (b) b.click(); true", jsonlite::toJSON(da(button), auto_unbox = TRUE)))
      said <- as.character(driver$get_js("window.__seen.join(' | ')"))
    }
    message(sprintf("---- %s load said: %s", case_id, said))
    expect_match(said, "Next: (press 'Run differential abundance'|open 'Summary and report')")
    expect_match(said, "Contrasts: 0", fixed = TRUE)
    e2e_wait_for_idle(driver, timeout = 600000L)
  }
  shows_none <- function(driver) {
    e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
    e2e_wait_for_idle(driver, timeout = 240000L)
    shown <- text_of(driver, e2e_input_id("proteomics", "design", "builder-defined_contrasts_display"))
    message(sprintf("---- %s design page comparisons: [%s]", case_id, shown))
    expect_true(shown %in% c("", "No contrasts defined yet."), info = shown)
  }

  root <- folder(case_id)
  paths <- e2e_proteomics_project_paths(root, case_id)
  made <- new.env()
  first <- start(case_id, root)
  tryCatch(e2e_with_failure_artifacts(first, case_id, {
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(first, lane)
    if (limpa) e2e_set_input_and_idle(first, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(first, "proteomics")
    e2e_wait_for_step_status(first, "proteomics", "setup_import", "complete", timeout = 180000L)
    e2e_complete_prot_design_from_manifest(first, lane, timeout = 180000L)
    e2e_wait_for_step_status(first, "proteomics", "design_matrix", "complete", timeout = 180000L)
    expect_false(file.exists(file.path(paths$source_dir, "contrast_strings.tab")))
    if (limpa) {
      e2e_run_prot_dia_limpa_qc(first, timeout = 180000L)
      e2e_wait_for_r6_state(first, "proteomics", "peptide_count_filtered", timeout = 60000L)
      e2e_run_prot_dia_limpa_normalization_export(first, timeout = 900000L)
    } else {
      if (identical(lane_id, "prot_dia")) e2e_run_prot_dia_qc(first, timeout = 180000L) else
        e2e_run_prot_protein_qc(first, timeout = 120000L)
      e2e_wait_for_step_status(first, "proteomics", "quality_control", "complete", timeout = 180000L)
      e2e_run_prot_normalization_export(first, timeout = 900000L)
    }
    e2e_wait_for_step_status(first, "proteomics", "normalization", "complete", timeout = 900000L)
    run_da(first)
    made$tables <- .uxn_tables(paths$source_dir)
    made$listed <- text_of(first, da("contrasts_display"))
    message(sprintf("---- %s the maker lists: %s", case_id, made$listed))
    expect_true(length(made$tables) > 0L)
    # the session file of the normalisation export; the copy below makes another
    made$archive <- list.files(paths$source_dir, "[.]msdia[.]tar$", full.names = TRUE)
    made$held <- folder(paste0(case_id, "-held"))
    file.copy(c(made$archive, file.path(paths$source_dir, "filtered_session_latest.json")), made$held)
    deliver(first, "maker")
  }), finally = e2e_stop_driver(first))
  expect_length(made$archive, 1L)

  check <- function(driver, project, what) {
    run_da(driver)
    expect_identical(.uxn_tables(project$source_dir), made$tables, info = what)
    expect_identical(text_of(driver, da("contrasts_display")), made$listed, info = what)
    shows_none(driver)
    expect_false(file.exists(file.path(project$source_dir, "contrast_strings.tab")), info = what)
    deliver(driver, what)
  }
  own <- start(case_id, root, reopen = TRUE)
  tryCatch(e2e_with_failure_artifacts(own, paste0(case_id, "-own"), {
    load(own)
    check(own, paths, "own project")
  }), finally = e2e_stop_driver(own))

  label <- paste0(case_id, "-empty")
  other <- folder(label)
  empty <- start(label, other)
  tryCatch(e2e_with_failure_artifacts(empty, label, {
    guiEntryInstallUniprotCache(e2e_proteomics_project_paths(other, label))
    # the session file and its pointer put in the new project's folder (the test app's file box cannot hand over an
    # archive: an upload keeps only the last part of ".msdia.tar")
    file.copy(list.files(made$held, full.names = TRUE), e2e_proteomics_project_paths(other, label)$source_dir)
    load(empty)
    check(empty, e2e_proteomics_project_paths(other, label), "empty project")
  }), finally = e2e_stop_driver(empty))
}

for (lane_id in c("prot_dia", "prot_dia_limpa", "prot_tmt", "prot_lfq")) local({
  lane_id <- lane_id
  test_that(sprintf("E2E %s: a session of a design without comparisons opens again and compares every pair", lane_id), {
    .uxn_journey(lane_id)
  })
})
