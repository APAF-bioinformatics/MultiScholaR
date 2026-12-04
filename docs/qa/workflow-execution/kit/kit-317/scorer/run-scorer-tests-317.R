# KIT-317 scorer re-cut: runs the known-answer tests on a runner (run-tests `scripts`).
# Usage: Rscript run-scorer-tests-317.R <out dir> <new|all>
#   new: only the KIT-317 test file (tests/test-scorer-317.R).
#   all: the KIT-295 scorer tests and the KIT-317 test file.
args <- commandArgs(trailingOnly = TRUE)
out <- args[[1L]]
mode <- if (length(args) >= 2L) args[[2L]] else "all"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
k <- "docs/qa/workflow-execution/kit"
Sys.setenv(K295_ROOT = normalizePath("."))
files <- c(list.files(file.path(k, "kit-295/scorer"), "[.]R$", full.names = TRUE), list.files(file.path(k, "kit-317/scorer"), "[.]R$", full.names = TRUE, recursive = TRUE))
parse_res <- do.call(rbind, lapply(files, function(f) {
    r <- tryCatch({ parse(f); "ok" }, error = function(e) paste("error:", gsub("[\r\n]+", " ", conditionMessage(e))))
    data.frame(file = f, parse = r, stringsAsFactors = FALSE)
}))
utils::write.table(parse_res, file.path(out, "scorer-parse.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
test_files <- file.path(k, "kit-317/scorer/tests/test-scorer-317.R")
if (identical(mode, "all")) test_files <- c(sort(list.files(file.path(k, "kit-295/scorer/tests"), "^test-.*[.]R$", full.names = TRUE)), test_files)
all_rows <- list()
bad <- character()
for (tf in test_files) {
    rep <- testthat::test_file(tf, reporter = "silent", stop_on_failure = FALSE)
    df <- as.data.frame(rep)
    df$file <- basename(tf)
    all_rows[[length(all_rows) + 1L]] <- df[, intersect(c("file", "test", "nb", "failed", "skipped", "error", "warning"), names(df))]
    bad <- c(bad, unlist(lapply(rep, function(tt) lapply(tt$results, function(r) {
        if (inherits(r, c("expectation_failure", "expectation_error"))) {
            sprintf("%s | %s | %s | %s", basename(tf), tt$test, class(r)[[1L]], substr(gsub("[\r\n]+", " ", conditionMessage(r)), 1L, 700L))
        }
    })), use.names = FALSE))
}
res <- do.call(rbind, all_rows)
utils::write.table(res, file.path(out, "scorer-tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(as.character(bad), file.path(out, "scorer-failures.txt"))
print(res[, c("file", "test", "nb", "failed", "error")], row.names = FALSE)
cat(sprintf("scorer tests: %d tests, %d failed, %d errors, %d expectation failures\n", nrow(res), sum(res$failed > 0), sum(res$error), length(bad)))
