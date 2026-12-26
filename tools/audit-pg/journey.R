# Audit tooling, never merged: an existing browser journey on the app as the desktop starts it (worker processes), with every
# press of a guarded button given three times (0, 150 and 700 ms). Rscript tools/audit-pg/journey.R <test file>
a <- commandArgs(TRUE); Sys.setenv(NOT_CRAN = "true")
pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE)
root <- getwd(); out <- file.path(root, "tools/audit-pg", paste0("out-", a[[1L]])); dir.create(out, recursive = TRUE, showWarnings = FALSE)
file <- file.path("tests/testthat", a[[1L]]); patched <- file.path("tests/testthat", paste0("test-audit-pg-", a[[1L]]))
inject <- sprintf("AUDIT_OUT <- %s; AUDIT_ROOT <- %s; source(%s, local = TRUE)", deparse(out), deparse(root), deparse(file.path(root, "tools/audit-pg/wrap.R")))
writeLines(c(inject, readLines(file)), patched)
r <- as.data.frame(testthat::test_file(patched, reporter = "summary", stop_on_failure = FALSE))
print(r[, c("test", "nb", "failed", "error", "skipped")])
