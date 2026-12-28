# Audit of Home: runs tests/testthat/test-e2e-audit-home.R on the installed package (run-tests script).
out <- file.path(getwd(), "audit-home-out")
dir.create(out, showWarnings = FALSE)
Sys.setenv(AUDIT_HOME_OUT = out, NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1")
library(testthat)
result <- testthat::test_local(".", filter = "e2e-audit-home", load_package = "installed", stop_on_failure = FALSE,
    reporter = "summary")
print(as.data.frame(result)[c("test", "nb", "failed", "skipped", "error")])
