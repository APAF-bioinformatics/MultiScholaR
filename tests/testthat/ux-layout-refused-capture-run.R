# Runs the refused-run journey (tests/testthat/test-e2e-ux-da-refused-run.R) and keeps the page captures (run-tests
# script, `out` ux-refused-shots). A failed test fails the script.
Sys.setenv(NOT_CRAN = "true", MULTISCHOLAR_SCREENS_DIR = file.path(getwd(), "ux-refused-shots"))
library(testthat)
result <- testthat::test_local(".", filter = "e2e-ux-da-refused-run", stop_on_failure = FALSE, reporter = "summary")
table <- as.data.frame(result)
print(table[c("test", "nb", "failed", "skipped", "error")])
if (sum(table$failed) > 0L || any(table$error)) quit(status = 1L)
