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
    e2e_wait_for_selector(driver, "btn-confirm-setup", timeout = 60000L)
    e2e_set_input_and_idle(driver, "experiment_label", "", timeout = 60000L)
    e2e_click_testid(driver, "btn-confirm-setup", timeout = 60000L)
    said <- e2e_read_until(function() .uxm_text(driver, "experiment_label_problem"), "experiment label", 60000L)
    cat("\nUXP", omic, "under the label box:", said, "\n")
    expect_match(said, "Type an experiment label", fixed = TRUE)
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
