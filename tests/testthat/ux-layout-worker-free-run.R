# Runs the worker journeys (tests/testthat/test-e2e-ux-layout-worker-free.R) against the installed package (run-tests
# script): the worker refuses to run from a source tree. With the argument "without" they run without the worker, for
# comparison. Page captures go to ux-worker-shots/ (script `out`). A failed test fails the script.
without <- identical(commandArgs(TRUE), "without")
Sys.setenv(NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1", MULTISCHOLAR_E2E_RUV_PANEL = "1",
    UXW_WITHOUT_WORKER = if (without) "1" else "0",
    MULTISCHOLAR_SCREENS_DIR = file.path(getwd(), "ux-worker-shots"))
library(testthat)
result <- testthat::test_local(".", filter = "e2e-ux-layout-worker-free", load_package = "installed",
    stop_on_failure = FALSE, reporter = "summary")
table <- as.data.frame(result)
print(table[c("test", "nb", "failed", "skipped", "error")])
if (sum(table$failed) > 0L || any(table$error)) quit(status = 1L)
