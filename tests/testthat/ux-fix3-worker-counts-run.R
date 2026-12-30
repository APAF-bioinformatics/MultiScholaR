# Runs the worker counts journey against the installed package (run-tests script): the worker refuses to run from a
# source tree.
Sys.setenv(NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1", MULTISCHOLAR_E2E_RUV_PANEL = "1")
library(testthat)
result <- testthat::test_local(".", filter = "e2e-ux-fix3-worker-counts", load_package = "installed",
    stop_on_failure = FALSE, reporter = "summary")
table <- as.data.frame(result)
print(table[c("test", "nb", "failed", "skipped", "error")])
if (sum(table$failed) > 0L || any(table$error)) quit(status = 1L)
