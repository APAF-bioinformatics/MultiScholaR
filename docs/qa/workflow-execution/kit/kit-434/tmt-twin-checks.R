# KIT-434: run the twin writer checks on the runner; one row per expectation file result, then fail on any failure.
# Usage: Rscript tmt-twin-checks.R <out dir>
out <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
K <- "docs/qa/workflow-execution/kit/kit-434"
Sys.setenv(TWIN_ROOT = normalizePath("."))
source(file.path(K, "tmt-twin-writer.R"))
library(testthat)
res <- as.data.frame(testthat::test_file(file.path(K, "tests", "test-twin-writer.R"), reporter = "silent", stop_on_failure = FALSE))
utils::write.table(res[, c("test", "nb", "failed", "skipped", "error", "warning")], file.path(out, "twin-checks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(res[, c("test", "nb", "failed", "error")])
if (any(res$failed > 0L) || any(res$error)) quit(status = 1L)
