# Throwaway: runs the app walk as a test file, so that it starts as the test lanes do.
out <- file.path(getwd(), "ux-out"); dir.create(out, recursive = TRUE, showWarnings = FALSE); out <- normalizePath(out)
Sys.setenv(NOT_CRAN = "true", STEP_OUT = out, MULTISCHOLAR_E2E_ARTIFACT_DIR = file.path(out, "failure-artifacts"))
suppressMessages(pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE))
print(as.data.frame(testthat::test_file("tests/testthat/test-zz-step-run.R", stop_on_failure = TRUE))[c("test", "failed", "error")])
