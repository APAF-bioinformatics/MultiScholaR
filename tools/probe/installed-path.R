# Probe, never merged: which folder does the app of an "installed" browser run load? (run-tests script)
Sys.setenv(NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1", MULTISCHOLAR_E2E_RUV_PANEL = "1")
library(testthat)
result <- testthat::test_file("tests/testthat/ux-probe-installed.R", package = "MultiScholaR",
  load_package = "installed", reporter = "summary", stop_on_failure = FALSE)
source(file.path("tests", "testthat", "ux-layout-run-check.R"))
uxRunEnd(result)
