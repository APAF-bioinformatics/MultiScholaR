# "Start another project" from a project whose proteomics analysis is finished. The same journey and helpers as
# test-ux-fix2-shell-second-project.R, which reaches its proteomics runs only after the other omics.

test_that("Home: another project is started from one with finished proteomics results, which stay as they were", {
  skip_if_no_e2e_browser()
  for (expression in parse(testthat::test_path("test-ux-fix2-shell-second-project.R"))) {
    if (is.call(expression) && identical(expression[[1L]], as.name("<-"))) eval(expression)
  }
  driver <- e2e_new_app_driver("ux-layout-home-second-prot", launch_surface = "run_app", timeout = 60000L,
    load_timeout = 180000L)
  withr::defer(driver$stop())
  dia <- uxf2Journeys("test-e2e-proteomics-dia.R", driver, environment())
  folder <- dia("E2E-004", "one")
  # finished: the last step's report is there
  expect_gt(length(list.files(folder, pattern = "^DIANN_report_proteomics_.*[.](docx|html|pdf)$", recursive = TRUE)), 0L)
  before <- uxf2Hashes(folder)
  uxf2StartAnother(driver, basename(folder))
  driver$run_js("document.getElementById('proteomics_box').click();")
  Sys.sleep(1)
  root <- file.path(tempdir(), "after-prot")
  dir.create(root, showWarnings = FALSE)
  e2e_complete_project_setup(driver, "next", root, timeout = 60000L)
  e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 120000L)
  expect_identical(uxf2Hashes(folder), before)
})
