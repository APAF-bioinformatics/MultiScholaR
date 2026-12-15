# KIT-295: the pure known-answer tests of the runner on a runner (run-tests `scripts`). Usage: Rscript run-pure-tests.R <out dir>
# Writes pure-tests.tsv (per test: expectations, failures, errors) and pure-failures.txt (one line per failed expectation).
args <- commandArgs(trailingOnly = TRUE)
out <- args[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(K295_ROOT = normalizePath("."))
tf <- "docs/qa/workflow-execution/kit/kit-295/tests/test-k295-pure.R"
rep <- testthat::test_file(tf, reporter = "silent", stop_on_failure = FALSE)
df <- as.data.frame(rep)
utils::write.table(df[, intersect(c("test", "nb", "failed", "skipped", "error", "warning"), names(df))], file.path(out, "pure-tests.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE)
bad <- unlist(lapply(rep, function(tt) lapply(tt$results, function(r) {
    if (inherits(r, c("expectation_failure", "expectation_error"))) sprintf("%s | %s | %s", tt$test, class(r)[[1L]], substr(gsub("[\r\n]+", " ", conditionMessage(r)), 1L, 500L))
})), use.names = FALSE)
writeLines(as.character(bad), file.path(out, "pure-failures.txt"))
cat(sprintf("pure tests: %d tests, %d failed, %d errors, %d expectation failures\n", nrow(df), sum(df$failed > 0), sum(df$error), length(bad)))
