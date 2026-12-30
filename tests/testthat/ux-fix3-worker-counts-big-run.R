# These journeys against the installed package (the background worker refuses a source tree). Arguments: the case, and
# for "trim" the engine, "on" or "off".
arguments <- commandArgs(TRUE)
Sys.setenv(NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1", MULTISCHOLAR_E2E_RUV_PANEL = "1",
    COUNTS_BIG_CASE = arguments[[1L]], COUNTS_ENGINE = if (length(arguments) > 1L) arguments[[2L]] else "on")
library(testthat)
result <- testthat::test_local(".", filter = "e2e-ux-fix3-worker-counts-big", load_package = "installed",
    stop_on_failure = FALSE, reporter = "summary")
print(as.data.frame(result)[c("test", "nb", "failed", "skipped", "error")])
source(file.path("tests", "testthat", "ux-layout-run-check.R"))
uxRunEnd(result)
