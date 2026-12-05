# KIT-317 harness fixtures (synthetic inputs only; no public unit, no download, no L0 send).
# Usage (package root): Rscript docs/qa/workflow-execution/kit/kit-317/harness/run-harness-tests.R <out dir>
# Writes <out dir>/harness-tests.tsv (test, nb, failed, skipped, error) and exits 1 when any expectation fails or errors.
out <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
root <- normalizePath(".")
Sys.setenv(K317_ROOT = root)
files <- list.files(file.path(root, "docs/qa/workflow-execution/kit/kit-317/harness/tests"), "^test-.*[.]R$", full.names = TRUE)
res <- do.call(rbind, lapply(files, function(f) {
    r <- as.data.frame(testthat::test_file(f, reporter = "silent", stop_on_failure = FALSE))
    cbind(file = basename(f), r[, intersect(c("test", "nb", "failed", "skipped", "error"), names(r))])
}))
utils::write.table(res, file.path(out, "harness-tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(res, row.names = FALSE)
cat(sprintf("tests=%d expectations=%d failed=%d errors=%d skipped=%d\n", nrow(res), sum(res$nb), sum(res$failed), sum(res$error), sum(res$skipped)))
if (sum(res$failed) > 0 || any(res$error)) quit(status = 1L)
