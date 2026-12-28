library(testthat)

# In the running app: the notice about a FASTA file that could not be read goes when the next import reads a good one.
# Lines starting `UXH` are what was found.

test_that("UXH DIA: the unreadable-FASTA notice goes with the next import", {
  skip_if_no_e2e_browser()
  root <- file.path(tempdir(), paste0("uxh-", Sys.getpid()))
  dir.create(root)
  driver <- e2e_new_app_driver(case_id = "UXH-fasta", launch_surface = "run_app", timeout = 90000L,
    load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  noticed <- function() driver$get_js(paste0("Array.from(document.querySelectorAll('.shiny-notification-content-text'))",
    ".filter(function(e){return e.innerText.indexOf('FASTA file could not be read') >= 0;}).length"))
  e2e_with_failure_artifacts(driver, "UXH-fasta", {
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, "uxh", root, timeout = 60000L)
    lane <- read_e2e_manifest()[["prot_dia"]]
    bad <- file.path(root, "bad.fasta")
    writeLines(c("hello", "world"), bad)
    good <- file.path(.e2e_fixture_root(), lane$fixture_dir, lane$fasta_file)
    without <- lane
    without$fasta_file <- NULL
    fasta <- e2e_input_id("proteomics", "import", "fasta_file_standard")
    e2e_upload_lane_inputs(driver, without)
    e2e_upload_file(driver, fasta, bad)
    e2e_wait_for_idle(driver, timeout = 120000L)
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
    e2e_wait_for_idle(driver, timeout = 180000L)
    cat("\nUXH notices after the bad file:", noticed(), "\n")
    expect_equal(noticed(), 1)
    e2e_upload_file(driver, fasta, good)
    e2e_wait_for_idle(driver, timeout = 120000L)
    e2e_click_process_import(driver, "proteomics")
    Sys.sleep(3)
    driver$get_js(paste0("var b=document.querySelector('[id$=\"reimport_confirm\"]'); if (b) b.click(); true"))
    Sys.sleep(5)
    e2e_wait_for_idle(driver, timeout = 240000L)
    cat("\nUXH notices after the good file:", noticed(), "\n")
    expect_equal(noticed(), 0)
  })
})
