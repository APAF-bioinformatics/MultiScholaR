out <- file.path(getwd(), "audit-worker")
dir.create(out, showWarnings = FALSE)
Sys.setenv(MULTISCHOLAR_SCREENS_DIR = out, NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1")
library(testthat)
result <- testthat::test_local(".", filter = "e2e-audit-enrich-worker", load_package = "installed", stop_on_failure = FALSE,
    reporter = "summary")
source("tests/testthat/ux-layout-run-check.R")
uxRunEnd(result)
