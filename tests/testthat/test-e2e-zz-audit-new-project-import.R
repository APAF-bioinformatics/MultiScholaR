library(testthat)
# Audit only: the first import in a new project, repeated. Before the press: the files in the project's results folder.
# When the import does not finish: the open question, the page's messages, the button, the app's log. Made-up data only.
.zz_page <- function(driver) as.character(driver$get_js(paste0(
  "(function(){var q=Array.from(document.querySelectorAll('.modal-body, .modal-title, .shiny-notification'))",
  ".map(function(e){return e.className+': '+e.innerText;}).join(' | ');",
  "var b=document.querySelector('[data-testid=\"prot-import-process\"]');",
  "return q+' || button '+(b ? b.className+' disabled='+b.disabled+' value='+",
  "(window.jQuery(b).data('val')) : 'absent')+' || busy '+document.documentElement.className;})()")))

for (round in 1:5) for (lane_id in c("prot_dia", "prot_dia_limpa", "prot_tmt", "prot_lfq")) local({
  lane_id <- lane_id
  case_id <- sprintf("ZZ-IMPORT-%s-%d", lane_id, round)
  test_that(case_id, {
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[[lane_id]]
    root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    paths <- e2e_proteomics_project_paths(root, case_id)
    say <- function(what, value) message(sprintf("---- %s %s %s: %s", format(Sys.time(), "%H:%M:%OS2"), case_id, what,
      paste(value, collapse = " ; ")))
    files <- function() {
      found <- list.files(paths$results_dir, recursive = TRUE, all.files = TRUE, full.names = TRUE)
      paste(sub(paste0(paths$results_dir, "/"), "", found, fixed = TRUE), format(file.mtime(found), "%H:%M:%OS2"))
    }
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    withr::defer(e2e_stop_driver(driver))
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    say("files at the setup tab", files())
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(driver, lane)
    if (identical(lane_id, "prot_dia_limpa"))
      e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    say("files before the press", files())
    say("page before the press", .zz_page(driver))
    e2e_click_process_import(driver, "proteomics")
    done <- tryCatch({
      e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 90000L)
      TRUE
    }, error = function(e) FALSE)
    say("import finished", done)
    if (!done) {
      say("files after the wait", files())
      say("page after the wait", .zz_page(driver))
      logs <- tryCatch(as.data.frame(driver$get_logs()), error = function(e) NULL)
      if (!is.null(logs)) say("app log", utils::tail(paste(logs$location, logs$level, logs$message), 60))
    }
    expect_true(done)
  })
})
