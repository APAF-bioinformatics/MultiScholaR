# Writes the layout screenshots (tests/testthat/test-e2e-ux-layout-screens.R) into layout-screens/ (run-tests script).
out <- file.path(getwd(), "layout-screens")
dir.create(out, showWarnings = FALSE)
Sys.setenv(MULTISCHOLAR_SCREENS_DIR = out, NOT_CRAN = "true")
library(testthat)
result <- testthat::test_local(".", filter = "e2e-ux-layout-screens", load_package = "installed", stop_on_failure = FALSE,
    reporter = "summary")
print(as.data.frame(result)[c("test", "nb", "failed", "skipped", "error")])
