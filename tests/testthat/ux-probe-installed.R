library(testthat)

test_that("the app of an installed run starts", {
  driver <- e2e_new_app_driver(case_id = "probe-installed", launch_surface = "run_app", timeout = 90000L,
    load_timeout = 180000L)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
  succeed()
})
