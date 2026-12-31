# Audit probe, never to be merged: measures the step row, the factor summary's headings and the top bar in the real app.
out <- file.path(getwd(), "audit-steprow"); dir.create(out, showWarnings = FALSE)
Sys.setenv(NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1")
library(testthat)
result <- testthat::test_local(".", filter = "e2e-audit-steprow", load_package = "installed", stop_on_failure = FALSE, reporter = "summary")
print(as.data.frame(result)[c("test", "nb", "failed", "skipped", "error")])
