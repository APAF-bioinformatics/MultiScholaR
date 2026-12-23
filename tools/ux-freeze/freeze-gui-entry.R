# Temporary (UX wrap-up): freeze one omic's GUI-entry oracles on a runner with MULTISCHOLAR_GUI_ENTRY_FREEZE=1.
omic <- commandArgs(trailingOnly = TRUE)[[1L]]
out <- file.path(getwd(), "frz-out")
dir.create(out, showWarnings = FALSE)
Sys.setenv(MULTISCHOLAR_GUI_ENTRY_FREEZE = "1", MULTISCHOLAR_GUI_ENTRY_ORACLE_DIR = out, NOT_CRAN = "true")
pkgload::load_all(".", export_all = TRUE, helpers = TRUE)
result <- as.data.frame(testthat::test_file(sprintf("tests/testthat/test-gui-entry-%s.R", omic), reporter = "summary",
  stop_on_failure = FALSE))
cat("failed", sum(result$failed), "errors", sum(result$error), "passed", sum(result$passed), "\n")
if (sum(result$failed) || sum(result$error)) quit(status = 1L)
