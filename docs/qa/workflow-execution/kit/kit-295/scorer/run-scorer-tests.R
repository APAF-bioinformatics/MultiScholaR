# KIT-295 scorer: runs the known-answer tests on a runner (run-tests `scripts`).
# Usage: Rscript run-scorer-tests.R <out dir> <tiny|all>
#   tiny: parse check of every scorer file, the package table, and the PCA, truth-accuracy and round-2 pure test files.
#   all:  the same, with every test file of scorer/tests.
args <- commandArgs(trailingOnly = TRUE)
out <- args[[1L]]
mode <- if (length(args) >= 2L) args[[2L]] else "all"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
sc_dir <- "docs/qa/workflow-execution/kit/kit-295/scorer"
Sys.setenv(K295_ROOT = normalizePath("."))

files <- list.files(sc_dir, "[.]R$", full.names = TRUE)
files <- c(files, list.files(file.path(sc_dir, "tests"), "[.]R$", full.names = TRUE))
parse_res <- do.call(rbind, lapply(files, function(f) {
    r <- tryCatch({ parse(f); "ok" }, error = function(e) paste("error:", gsub("[\r\n]+", " ", conditionMessage(e))))
    data.frame(file = f, parse = r, stringsAsFactors = FALSE)
}))
utils::write.table(parse_res, file.path(out, "scorer-parse.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

pk <- c("testthat", "jsonlite", "digest", "qvalue", "lme4")
pk_res <- data.frame(package = pk, installed = vapply(pk, requireNamespace, logical(1), quietly = TRUE),
                     version = vapply(pk, function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_), character(1)),
                     stringsAsFactors = FALSE)
utils::write.table(pk_res, file.path(out, "scorer-packages.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(pk_res, row.names = FALSE)
print(parse_res, row.names = FALSE)

test_files <- if (identical(mode, "tiny")) {
    file.path(sc_dir, "tests", c("test-scorer-pca.R", "test-scorer-truth.R", "test-scorer-round2.R", "test-scorer-round3.R"))
} else sort(list.files(file.path(sc_dir, "tests"), "^test-.*[.]R$", full.names = TRUE))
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
