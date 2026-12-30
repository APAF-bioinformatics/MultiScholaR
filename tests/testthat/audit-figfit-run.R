# Runs the audit's figure title probe (tests/testthat/test-audit-figfit.R) into figfit-out/ (run-tests script).
out <- file.path(getwd(), "figfit-out")
dir.create(out, showWarnings = FALSE)
Sys.setenv(MULTISCHOLAR_SCREENS_DIR = out, NOT_CRAN = "true")
library(testthat)
result <- testthat::test_local(".", filter = "^audit-figfit$", load_package = "installed", stop_on_failure = FALSE,
    reporter = "summary")
print(as.data.frame(result)[c("test", "nb", "failed", "skipped", "error")])
