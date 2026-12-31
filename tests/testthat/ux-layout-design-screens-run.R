# Writes the layout screenshots (tests/testthat/test-e2e-ux-layout-design-screens.R) into layout-screens/ (run-tests script).
out <- file.path(getwd(), "layout-screens")
dir.create(out, showWarnings = FALSE)
# the app process runs the installed package: the source tree of a scripts job has no built DuckDB manifest
Sys.setenv(MULTISCHOLAR_SCREENS_DIR = out, NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1")
library(testthat)
result <- testthat::test_local(".", filter = "e2e-ux-layout-design-screens", load_package = "installed", stop_on_failure = FALSE,
    reporter = "summary")
print(as.data.frame(result)[c("test", "nb", "failed", "skipped", "error")])
source(file.path("tests", "testthat", "ux-layout-run-check.R"))
uxRunEnd(result)
