# Writes a picture of each omic's step row at 1024 and 640 wide (test-e2e-ux-layout-step-row.R) into layout-step-rows/
# (run-tests script).
out <- file.path(getwd(), "layout-step-rows")
dir.create(out, showWarnings = FALSE)
Sys.setenv(MULTISCHOLAR_STEPROW_DIR = out, NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1")
library(testthat)
result <- testthat::test_local(".", filter = "e2e-ux-layout-step-row", load_package = "installed",
    stop_on_failure = FALSE, reporter = "summary")
print(as.data.frame(result)[c("test", "nb", "failed", "skipped", "error")])
source(file.path("tests", "testthat", "ux-layout-run-check.R"))
uxRunEnd(result)
