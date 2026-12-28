# In the running app: a good file, then a file that cannot be read, then the good file again. The last one is imported.
library(testthat)

test_that("lipidomics: the good file chosen again after an unreadable one is imported", {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["lipid_canonical"]]
  root <- withr::local_tempdir()
  driver <- e2e_new_app_driver(case_id = "UXR-lipid", launch_surface = "run_app", timeout = 90000L,
    load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  e2e_with_failure_artifacts(driver, "UXR-lipid", {
    e2e_wait_for_selector(driver, "tile-lipidomics", timeout = 60000L)
    e2e_select_omics(driver, "lipidomics", timeout = 60000L)
    e2e_complete_project_setup(driver, "uxr", root, timeout = 60000L)
    input <- e2e_input_id("lipidomics", "import", "assay1_file_std")
    button <- e2e_input_id("lipidomics", "import", "process_import")
    disabled <- function() driver$get_js(sprintf("document.getElementById(%s).disabled",
      jsonlite::toJSON(button, auto_unbox = TRUE)))
    page <- function() driver$get_js("document.body.innerText")
    e2e_upload_lane_inputs(driver, lane)
    e2e_wait_for_idle(driver, timeout = 300000L)
    expect_false(disabled())
    bad <- file.path(root, "unreadable.tsv")
    set.seed(1224)
    writeBin(as.raw(sample(1:255, 4000, replace = TRUE)), bad)
    e2e_upload_file(driver, input, bad)
    e2e_wait_for_idle(driver, timeout = 300000L)
    expect_true(disabled())
    expect_match(page(), "This file was not read: unreadable.tsv", fixed = TRUE)
    e2e_upload_file(driver, input, e2e_lane_seed_path(lane))
    e2e_wait_for_idle(driver, timeout = 300000L)
    expect_false(disabled())
    expect_no_match(page(), "This file was not read", fixed = TRUE)
    e2e_click_process_import(driver, "lipidomics")
    e2e_wait_for_step_status(driver, "lipidomics", "setup_import", "complete", timeout = 300000L)
    cat("\nUXR imported after the unreadable file\n")
  })
})
