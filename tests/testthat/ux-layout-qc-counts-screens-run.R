# Writes the pictures of test-e2e-ux-layout-qc-counts-screens.R into counts-screens/ (run-tests script).
out <- file.path(getwd(), "counts-screens")
dir.create(out, showWarnings = FALSE)
Sys.setenv(MULTISCHOLAR_SCREENS_DIR = out, NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1",
    MULTISCHOLAR_E2E_RUV_PANEL = "1")
library(testthat)
result <- testthat::test_local(".", filter = "e2e-ux-layout-qc-counts-screens", load_package = "installed",
    stop_on_failure = FALSE, reporter = "summary")
source(file.path("tests", "testthat", "ux-layout-run-check.R"))
uxRunEnd(result)
