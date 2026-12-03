# KIT-295 fixture test of the cell runner's readers (lifecycle read 2, point 4). A runner job, not a lifecycle
# send: the package's own synthetic e2e fixtures and a small synthetic lipid table. Usage: Rscript fixture-test.R <out dir>
source("docs/qa/workflow-execution/kit/kit-295/k295-lib.R")
k295Prelude()
args <- commandArgs(trailingOnly = TRUE)
out <- args[[1L]]
test_file <- if (length(args) >= 2L) args[[2L]] else "test-k295-readers.R"   # lifecycle read 7: the final-fix test is a second file
dir.create(out, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(K295_ROOT = normalizePath("."))
msgs <- character()
rep <- withCallingHandlers(
    testthat::test_file(file.path("docs/qa/workflow-execution/kit/kit-295/tests", test_file), reporter = "silent",
                        stop_on_failure = FALSE),
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
df <- as.data.frame(rep)
k295Write(df[, intersect(c("test", "nb", "failed", "skipped", "error", "warning"), names(df))], file.path(out, "fixture-tests.tsv"))
bad <- unlist(lapply(rep, function(tt) lapply(tt$results, function(r) {
    if (inherits(r, c("expectation_failure", "expectation_error"))) {
        sprintf("%s | %s | %s", tt$test, class(r)[[1L]], substr(gsub("[\r\n]+", " ", conditionMessage(r)), 1L, 600L))
    }
})), use.names = FALSE)
writeLines(as.character(bad), file.path(out, "fixture-failures.txt"))
writeLines(msgs, file.path(out, "fixture-messages.txt"))
print(df[, c("test", "nb", "failed", "error")], row.names = FALSE)
