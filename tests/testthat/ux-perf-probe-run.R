# Runs test-e2e-ux-perf-probe.R against the installed package (run-tests script); the numbers go to perf-out/.
out <- file.path(getwd(), "perf-out")
dir.create(out, showWarnings = FALSE)
Sys.setenv(MSR_PERF_OUT = out, NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1", MULTISCHOLAR_E2E_RUV_PANEL = "1")
library(testthat)
result <- testthat::test_local(".", filter = "e2e-ux-perf-probe", load_package = "installed", stop_on_failure = FALSE,
    reporter = "summary")
print(as.data.frame(result)[c("test", "nb", "failed", "skipped", "error")])
