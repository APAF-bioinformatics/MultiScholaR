# UX audit, round two, lane "shell": each journey of the e2e file runs to its report, then every tab of the
# omic's page is measured (helper-ux-fix2-scan.R).

test_that("contrast and keyboard on every tab of a finished analysis: test-e2e-lipidomics-canonical.R", {
  skip_if_no_e2e_browser()
  driver <- e2e_new_app_driver("ux-fix2-shell-pages-lipid", launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  withr::defer(driver$stop())
  run <- uxf2Journeys("test-e2e-lipidomics-canonical.R", driver, environment())
  run("LCMS positive plus negative", "lipid")
  result <- uxf3Scan(driver, "lipidomics")
  expect_gte(result$pages, 5L)
  expect_identical(result$problems, character())
})
