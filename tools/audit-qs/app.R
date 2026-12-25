# Audit tooling, never merged. Rscript tools/audit-qs/app.R <case>
a <- commandArgs(TRUE)
Sys.setenv(NOT_CRAN = "true", AUDIT_CASE = a[[1L]])
pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE)
r <- as.data.frame(testthat::test_file("tests/testthat/test-audit-qs-app.R", reporter = "summary", stop_on_failure = FALSE))
print(r[, c("test", "nb", "failed", "error", "skipped")])
