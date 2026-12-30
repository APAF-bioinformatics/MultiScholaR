# Runs the audit's worker browser probe (tests/testthat/test-e2e-audit-rna-worker.R) into layout-screens/ (run-tests script).
out <- file.path(getwd(), "layout-screens")
dir.create(out, showWarnings = FALSE)
Sys.setenv(MULTISCHOLAR_SCREENS_DIR = out, NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1")
library(testthat)
result <- testthat::test_local(".", filter = "e2e-audit-rna-worker", load_package = "installed", stop_on_failure = FALSE,
    reporter = "summary")
print(as.data.frame(result)[c("test", "nb", "failed", "skipped", "error")])
