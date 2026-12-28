# Runs the Normalisation page's worker journeys (ux-layout-norm-worker-free-journeys.R) against the installed package
# (run-tests script): the worker refuses to run from a source tree. Pictures go to ux-norm-worker-shots/ (script `out`).
# A failed expectation fails the script.
Sys.setenv(NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1", MULTISCHOLAR_E2E_RUV_PANEL = "1",
    MULTISCHOLAR_SCREENS_DIR = file.path(getwd(), "ux-norm-worker-shots"))
library(testthat)
result <- testthat::test_file("tests/testthat/ux-layout-norm-worker-free-journeys.R", package = "MultiScholaR",
    load_package = "installed", reporter = "summary", stop_on_failure = FALSE)
table <- as.data.frame(result)
print(table[c("test", "nb", "failed", "skipped", "error")])
if (sum(table$failed) > 0L || any(table$error)) quit(status = 1L)
