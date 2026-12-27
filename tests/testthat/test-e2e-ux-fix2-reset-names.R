library(testthat)

# In the running app: every Reset choice on the Design page, pressed twice with nothing to reset and twice with
# something to reset, leaves the session alive.

.uxrn_lane <- function(lane_id, omic) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  root <- file.path(tempdir(), paste0("uxrn-", lane_id, "-", Sys.getpid()))
  dir.create(root)
  prot <- identical(omic, "proteomics")
  driver <- e2e_new_app_driver(case_id = paste0("UXRN-", lane_id), launch_surface = "run_app", timeout = 90000L,
    load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  id <- function(input) e2e_input_id(omic, "design", paste0("builder-", input))
  idle <- function() e2e_wait_for_idle(driver, timeout = 120000L)
  set <- function(input, value) e2e_set_input_and_idle(driver, id(input), value, timeout = 90000L)
  click <- function(input) {
    e2e_click_input_id(driver, id(input), timeout = 90000L)
    idle()
  }
  alive <- function() driver$get_js(
    "Shiny.shinyapp.isConnected() && !document.getElementById('shiny-disconnected-overlay')")
  said <- function() paste(driver$get_js(
    "Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' | ')"),
    collapse = "")
  reset <- function(scope, info, shows = NULL) {
    driver$run_js("document.querySelectorAll('.shiny-notification').forEach(function(e){e.remove();});")
    set("main_tabs", "Settings")
    set("reset_scope", scope)
    e2e_click_input_id(driver, id("reset_changes"), timeout = 90000L)
    e2e_wait_for_input_id(driver, id("confirm_reset"), timeout = 60000L)
    click("confirm_reset")
    Sys.sleep(1)
    expect_true(isTRUE(alive()), info = paste(lane_id, scope, info))
    text <- if (is.null(shows)) said() else e2e_read_until(said, shows)
    cat("UXRN", lane_id, scope, info, "| alive:", isTRUE(alive()), "| said:", gsub("[[:space:]]+", " ", text), "\n")
    text
  }
  e2e_with_failure_artifacts(driver, lane_id, {
    e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
    e2e_select_omics(driver, omic, assert_digest = TRUE, timeout = 60000L)
    e2e_complete_project_setup(driver, "uxrn", root, timeout = 60000L)
    Sys.sleep(3)
    if (prot) {
      guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, "uxrn"))
      e2e_wait_for_selector(driver, "prot-import-process", timeout = 180000L)
      idle()
    }
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, omic)
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 180000L)
    design <- e2e_read_lane_design(lane)
    e2e_switch_workflow_tab(driver, omic, if (prot) "design_matrix" else "design", timeout = 120000L)
    e2e_wait_for_input_id(driver, id("reset_scope"), timeout = 120000L)
    idle()

    scopes <- c("sample_names", "removed_samples", "factors", "contrasts", "formula", "last_save", "all")
    for (scope in scopes) for (press in 1:2) {
      text <- reset(scope, paste("nothing to reset", press),
        if (scope == "sample_names") "Nothing was reset: no sample has been renamed")
      if (scope == "sample_names") expect_match(text, "Nothing was reset: no sample has been renamed", fixed = TRUE)
    }
    samples <- function() unlist(driver$get_js(sprintf(
      "Object.keys(document.getElementById('%s').selectize.options)", id("sample_to_rename"))))
    for (scope in scopes) {
      set("main_tabs", "Rename Samples")
      first <- setdiff(samples(), "")[[1L]]
      e2e_set_selectize_values(driver, id("sample_to_rename"), first, timeout = 60000L, multiple = FALSE)
      set("new_sample_name", paste0("uxrn_", scope))
      click("rename_sample")
      set("main_tabs", "Factors")
      set("new_factor", "KO")
      click("add_factor")
      reset(scope, "something to reset 1")
      reset(scope, "something to reset 2")
      reset("all", "back to the start")
    }
    expect_true(isTRUE(alive()))
  })
}

test_that("UXRN DIA: every Reset choice leaves the session alive", {
  .uxrn_lane("prot_dia", "proteomics")
})

test_that("UXRN lipidomics: every Reset choice leaves the session alive", {
  .uxrn_lane("lipid_canonical", "lipidomics")
})
