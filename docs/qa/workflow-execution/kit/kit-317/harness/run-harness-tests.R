# KIT-317 harness fixtures (synthetic inputs only; no public unit, no download, no L0 send).
# Usage (package root): Rscript docs/qa/workflow-execution/kit/kit-317/harness/run-harness-tests.R <out dir>
# Writes <out dir>/harness-tests.tsv (test, nb, failed, skipped, error) and exits 1 when any expectation fails or errors.
out <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
root <- normalizePath(".")
Sys.setenv(K317_ROOT = root)
files <- list.files(file.path(root, "docs/qa/workflow-execution/kit/kit-317/harness/tests"), "^test-.*[.]R$", full.names = TRUE)
fail_msgs <- character()
res <- do.call(rbind, lapply(files, function(f) {
    tr <- testthat::test_file(f, reporter = "silent", stop_on_failure = FALSE)
    for (t in tr) for (e in t$results) if (!inherits(e, c("expectation_success", "expectation_skip")))   # the synthetic tests' own failure text (no data of any run)
        fail_msgs <<- c(fail_msgs, paste0(substr(t$test, 1L, 60L), " :: ", substr(gsub("[\r\n]+", " ", conditionMessage(e)), 1L, 1500L)))
    r <- as.data.frame(tr)
    cbind(file = basename(f), r[, intersect(c("test", "nb", "failed", "skipped", "error"), names(r))])
}))
writeLines(fail_msgs, file.path(out, "failures.txt"))
utils::write.table(res, file.path(out, "harness-tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(res, row.names = FALSE)
cat(sprintf("tests=%d expectations=%d failed=%d errors=%d skipped=%d\n", nrow(res), sum(res$nb), sum(res$failed), sum(res$error), sum(res$skipped)))
if (sum(res$failed) > 0 || any(res$error)) quit(status = 1L)
