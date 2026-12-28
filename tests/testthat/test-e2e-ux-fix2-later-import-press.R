library(testthat)

# In the running app: Continue with an empty label, and Import Existing Design's Import without a folder, each say what is
# missing where it was pressed. Lines starting `UXP` are what was found.

.uxm_text <- function(driver, id) gsub("[[:space:]]+", " ", driver$get_js(sprintf(
  "(function(){var e=document.getElementById(%s); return e ? e.innerText : 'absent';})()",
  jsonlite::toJSON(id, auto_unbox = TRUE))))

.uxm_press <- function(omic) {
  skip_if_no_e2e_browser()
  root <- file.path(tempdir(), paste0("uxm-", omic, "-", Sys.getpid()))
  dir.create(root)
  driver <- e2e_new_app_driver(case_id = paste0("UXP-", omic), launch_surface = "run_app", timeout = 90000L,
    load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  e2e_with_failure_artifacts(driver, paste0("UXP-", omic), {
    e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
    e2e_select_omics(driver, omic, timeout = 60000L)
    e2e_click_testid(driver, "btn-start-analysis", timeout = 60000L)
    e2e_wait_for_js(driver, paste0("(function(){var e=document.getElementById('experiment_label');",
      "return !!e && e.offsetParent !== null && !!window.jQuery(e).data('shinyInputBinding');})()"), timeout = 60000L)
    e2e_set_input_and_idle(driver, "experiment_label", "", timeout = 60000L)
    e2e_click_testid(driver, "btn-confirm-setup", timeout = 60000L)
    said <- e2e_read_until(function() .uxm_text(driver, "experiment_label_problem"), "name for the experiment", 60000L)
    cat("\nUXP", omic, "under the label box:", said, "\n")
    expect_match(said, "Continue did nothing: type a name for the experiment.", fixed = TRUE)
    e2e_set_input_and_idle(driver, "project_dir", root, timeout = 60000L)
    e2e_set_input_and_idle(driver, "experiment_label", "uxm", timeout = 60000L)
    e2e_click_testid(driver, "btn-confirm-setup", timeout = 60000L)
    e2e_wait_for_idle(driver, timeout = 180000L)
    Sys.sleep(5)
    e2e_switch_workflow_tab(driver, omic, if (identical(omic, "proteomics")) "design_matrix" else "design",
      timeout = 180000L)
    e2e_click_input_id(driver, e2e_input_id(omic, "design", "show_import_modal"), timeout = 120000L)
    e2e_wait_for_input_id(driver, e2e_input_id(omic, "design", "confirm_import"), timeout = 120000L)
    e2e_click_input_id(driver, e2e_input_id(omic, "design", "confirm_import"), timeout = 120000L)
    box <- e2e_input_id(omic, "design", "import_dir_problem")
    said <- e2e_read_until(function() .uxm_text(driver, box), "No folder", 60000L)
    cat("\nUXP", omic, "under the folder box:", said, "\n")
    expect_match(said, "No folder is chosen", fixed = TRUE)
  })
}

test_that("UXP DIA: an empty label and a missing folder are each said", {
  .uxm_press("proteomics")
})
test_that("UXP metabolomics: an empty label and a missing folder are each said", {
  .uxm_press("metabolomics")
})

# The path boxes exist in the desktop form only, so this one runs the app without test mode.
test_that("UXP: an emptied path box says what is still chosen", {
  skip_if_no_e2e_browser()
  root <- file.path(tempdir(), paste0("uxm-box-", Sys.getpid()))
  dir.create(root)
  fasta <- file.path(root, "synthetic.fasta")
  writeLines(c(">sp|P00001|ONE_HUMAN Synthetic OS=Homo sapiens OX=9606 GN=ONE PE=1 SV=1", "MKWVTFISLL"), fasta)
  project <- normalizePath(testthat::test_path("..", ".."))
  installed <- identical(Sys.getenv("MULTISCHOLAR_E2E_INSTALLED"), "1")
  app <- function() {
    setwd(project)
    if (installed) library(MultiScholaR) else {
      pkgload::load_all(export_all = FALSE, helpers = FALSE, attach_testthat = FALSE)
    }
    run_app()
  }
  driver <- shinytest2::AppDriver$new(app, name = "uxp-box", timeout = 90000L, load_timeout = 180000L,
    width = 1440L, height = 1100L)
  withr::defer(e2e_stop_driver(driver))
  e2e_with_failure_artifacts(driver, "UXP-box", {
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, "uxm", root, timeout = 60000L)
    box <- e2e_input_id("proteomics", "import", "fasta_file_typed")
    e2e_wait_for_input_id(driver, box, timeout = 120000L)
    e2e_set_input_and_idle(driver, box, fasta, timeout = 60000L)
    e2e_set_input_and_idle(driver, box, "", timeout = 60000L)
    said <- e2e_read_until(function() gsub("[[:space:]]+", " ", driver$get_js(paste0("Array.from(document.",
      "querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' | ')"))),
      "still chosen", 60000L)
    cat("\nUXP after the box was emptied:", said, "\n")
    expect_match(said, "still chosen", fixed = TRUE)
    expect_match(said, "synthetic.fasta", fixed = TRUE)
  })
})
