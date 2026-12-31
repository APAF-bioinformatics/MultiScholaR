library(testthat)

# The real app, proteomics: what the session file holds after (1) a design save that could not write the project's files,
# then an export, and (2) a change of only the comparisons in a reopened project, then Copy. Made-up data only.

.file_list_run <- function(label, use) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["prot_lfq"]]
  root <- file.path(tempdir(), paste0(label, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- e2e_proteomics_project_paths(root, label)
  builder <- function(id) e2e_input_id("proteomics", "design", paste0("builder-", id))
  live <- NULL
  stop_app <- function() {
    if (!is.null(live)) try(e2e_stop_driver(live), silent = TRUE)
    live <<- NULL
  }
  on.exit(stop_app(), add = TRUE)
  start <- function(reopen = FALSE) {
    stop_app()
    live <<- e2e_new_app_driver(case_id = paste0(label, if (reopen) "-again"), launch_surface = "run_app",
      timeout = 60000L, load_timeout = 180000L)
    e2e_wait_for_selector(live, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(live, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(live, label, root, timeout = 60000L)
    if (reopen) e2e_click_testid(live, "btn-reuse-project", timeout = 60000L)
    e2e_wait_for_idle(live, timeout = 240000L)
    live
  }
  press <- function(driver, id) driver$get_js(sprintf("var b=document.getElementById(%s); if (b) b.click(); true",
    jsonlite::toJSON(id, auto_unbox = TRUE)))
  said <- function(driver) as.character(driver$get_js(paste0("Array.from(document.querySelectorAll(",
    "'.shiny-notification, .modal-body')).map(function(e){return e.innerText;}).join(' | ')")))
  # The other direction of the comparison, listed instead of it and saved.
  change <- function(driver) {
    e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = 180000L)
    driver$get_js(sprintf("var e=document.getElementById(%s); var b=e&&e.querySelector('button'); if(b) b.click(); true",
      jsonlite::toJSON(builder("defined_contrasts_display"), auto_unbox = TRUE)))
    e2e_wait_for_idle(driver, timeout = 180000L)
    .uxr_add(driver, "WT_vs_KO")
    e2e_click_input_id(driver, builder("save_results"), timeout = 180000L)
    Sys.sleep(3)
    e2e_wait_for_idle(driver, timeout = 600000L)
    press(driver, e2e_input_id("proteomics", "design", "confirm_design_resave"))
    Sys.sleep(5)
    e2e_wait_for_idle(driver, timeout = 600000L)
  }
  files <- function() sort(list.files(paths$source_dir, "^filtered_session_.*[.]msdia[.]tar$", full.names = TRUE))
  # The list the newest session file holds, and its record of the project's list.
  held <- function() {
    target <- tempfile("held")
    dir.create(target)
    opened <- openDIANativeSession(utils::tail(files(), 1L), target)
    on.exit(closeDIAStateAdapter(opened$manager), add = TRUE)
    metadata <- resolveDIAStateValue(opened$manager$.context, opened$manager$.context$native_metadata_reference)
    list(list = metadata$contrasts_tbl$contrasts, record = metadata$project_inputs$contrasts)
  }
  analyse <- function(driver) {
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
    .uxr_design(driver, lane, "KO_vs_WT")
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 180000L)
    e2e_run_prot_protein_qc(driver, timeout = 120000L)
    e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
    e2e_run_prot_normalization_export(driver, timeout = 900000L)
    e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 900000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
  }
  driver <- start()
  e2e_with_failure_artifacts(driver, label,
    use(list(start = start, analyse = analyse, change = change, held = held, files = files, press = press, said = said,
      paths = paths, driver = driver)))
}

test_that("a session exported after a design save that could not be written records the list it holds", {
  .file_list_run("FILELIST-export", function(app) {
    driver <- app$driver
    app$analyse(driver)
    before <- app$held()
    Sys.chmod(app$paths$source_dir, "0555")
    tryCatch(app$change(driver), finally = Sys.chmod(app$paths$source_dir, "0755"))
    project <- gsub('"', "", readLines(file.path(app$paths$source_dir, "contrast_strings.tab"), warn = FALSE))
    expect_identical(diaNativeComparisons(project), diaNativeComparisons(before$list))
    count <- length(app$files())
    e2e_switch_workflow_tab(driver, "proteomics", "normalization")
    e2e_click_testid(driver, "prot-norm-export-session", timeout = 240000L)
    until <- Sys.time() + 240
    while (length(app$files()) <= count && Sys.time() < until) Sys.sleep(2)
    e2e_wait_for_idle(driver, timeout = 600000L)
    after <- app$held()
    cat("\n---- held:", after$list, "; project:", project, "\n")
    expect_false(identical(diaNativeComparisons(after$list), diaNativeComparisons(project)))
    expect_identical(after$record, diaComparisonsDigest(after$list))
  })
})

test_that("in a reopened project Copy remakes the session file when only the comparisons changed", {
  .file_list_run("FILELIST-copy", function(app) {
    app$analyse(app$driver)
    before <- app$held()
    driver <- app$start(reopen = TRUE)
    e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
    e2e_click_da_load_session(driver, "proteomics")
    until <- Sys.time() + 300
    heard <- ""
    while (!grepl("Run differential abundance|not opened", heard) && Sys.time() < until) {
      Sys.sleep(2)
      for (button in c("confirm_load_session", "confirm_replace_session"))
        app$press(driver, e2e_input_id("proteomics", "da", button))
      heard <- app$said(driver)
    }
    e2e_wait_for_idle(driver, timeout = 600000L)
    app$change(driver)
    e2e_switch_workflow_tab(driver, "proteomics", "session_summary")
    e2e_click_summary_action(driver, "proteomics", "copy_publication")
    e2e_wait_for_idle(driver, timeout = 600000L)
    # No differential analysis has been run here: the app asks, and the copy waits for the answer.
    expect_match(app$said(driver), "Run it first, or go on without it?", fixed = TRUE)
    e2e_click_input_id(driver, e2e_input_id("proteomics", "summary", "without_da_go"), timeout = 600000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
    after <- app$held()
    cat("\n---- copy said:", app$said(driver), "\n---- held before:", before$list, "; after:", after$list, "\n")
    expect_false(identical(diaNativeComparisons(after$list), diaNativeComparisons(before$list)))
    copied <- list.files(dirname(dirname(app$paths$source_dir)), "[.]msdia[.]tar$", recursive = TRUE, full.names = TRUE)
    copied <- copied[grepl("results_summary", copied, fixed = TRUE) & !grepl("backup", copied, fixed = TRUE)]
    expect_identical(unname(tools::md5sum(utils::tail(sort(copied), 1L))), unname(tools::md5sum(utils::tail(app$files(), 1L))))
  })
})
