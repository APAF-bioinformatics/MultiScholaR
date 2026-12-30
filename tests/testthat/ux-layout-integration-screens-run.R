# Writes the Integration layout screenshots (test-e2e-ux-layout-integration-screens.R) into layout-screens-integration/
# (run-tests script).
out <- file.path(getwd(), "layout-screens-integration")
dir.create(out, showWarnings = FALSE)
Sys.setenv(MULTISCHOLAR_INT_SCREENS_DIR = out, NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1")
library(testthat)
result <- testthat::test_local(".", filter = "e2e-ux-layout-integration-screens", load_package = "installed",
    stop_on_failure = FALSE, reporter = "summary")
print(as.data.frame(result)[c("test", "nb", "failed", "skipped", "error")])
source(file.path("tests", "testthat", "ux-layout-run-check.R"))
uxRunEnd(result)
