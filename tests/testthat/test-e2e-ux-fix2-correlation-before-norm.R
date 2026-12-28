library(testthat)

# The app: "Apply Correlation Filter" and "Skip" pressed before the normalisation say to run it first.

test_that("E2E-CBN: Apply and Skip before the normalisation say what to do", {
  skip_if_no_e2e_browser()
  for (omic in c("lipidomics", "metabolomics", "proteomics", "transcriptomics")) {
    case_id <- paste0("E2E-CBN-", omic)
    root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    tryCatch(e2e_with_failure_artifacts(driver, case_id, {
      e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
      e2e_select_omics(driver, omic, timeout = 60000L)
      e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
      e2e_switch_workflow_tab(driver, omic, "normalization")
      e2e_wait_for_idle(driver, timeout = 120000L)
      for (button in c("apply_correlation_filter", "skip_correlation_filter")) {
        driver$get_js(paste0("document.querySelectorAll('.shiny-notification').forEach(function(n){n.remove();}); true"))
        e2e_click_input_id(driver, e2e_input_id(omic, "norm", button), timeout = 120000L)
        e2e_wait_for_idle(driver, timeout = 120000L)
        Sys.sleep(2)
        said <- as.character(driver$get_js(paste("Array.from(document.querySelectorAll('.shiny-notification')).map(",
          "function(n){return n.innerText;}).join(' | ')")))
        message(sprintf("%s %s: %s", case_id, button, said))
        expect_match(said, "Run the normalisation first", fixed = TRUE, info = paste(omic, button))
      }
    }), finally = e2e_stop_driver(driver))
  }
})
