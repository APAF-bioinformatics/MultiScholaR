# The large-table journeys against the installed package (the background worker refuses a source tree).
Sys.setenv(NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1", COUNTS_BIG_CASE = commandArgs(TRUE)[[1L]])
library(testthat)
result <- as.data.frame(testthat::test_local(".", filter = "e2e-ux-fix3-worker-counts-big", load_package = "installed",
    stop_on_failure = FALSE, reporter = "summary"))
print(result[c("test", "nb", "failed", "skipped", "error")])
stopifnot(sum(result$failed) == 0L, !any(result$error))
