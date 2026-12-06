# VAL-410 regeneration: run ONE test file in a fresh process with the frozen-block dump switches set, and copy what it
# writes. Applies nothing. The dump env variables write R code (or, for MULTISCHOLAR_KIT105_W3_DUMP=1, print digests to
# the child's stdout, kept in <tag>.stdout.txt); MULTISCHOLAR_GUI_ENTRY_FREEZE=1 rewrites tests/testdata/gui-entry/*.json,
# which are copied out. The package under test is the working tree (pkgload::load_all, as the run-tests per-file runs).
# Usage (package root): Rscript dump-run.R <out dir> <test file> <ENV_VAR | ENV_VAR=value> ...
#   an ENV_VAR without a value is pointed at <out>/<tag>.<ENV_VAR>.dump (a fresh path).
arguments <- commandArgs(trailingOnly = TRUE)
stopifnot(length(arguments) >= 2L)
out <- arguments[[1L]]; file <- arguments[[2L]]; specs <- arguments[-(1:2)]
dir.create(out, recursive = TRUE, showWarnings = FALSE); out <- normalizePath(out)
root <- normalizePath(".")
tag <- sub("\\.R$", "", file)
env <- character()
for (spec in specs) {
    name <- sub("=.*$", "", spec)
    env[[name]] <- if (grepl("=", spec, fixed = TRUE)) sub("^[^=]*=", "", spec) else file.path(out, paste0(tag, ".", name, ".dump"))
    if (!grepl("=", spec, fixed = TRUE) && file.exists(env[[name]])) file.remove(env[[name]])
}
child <- '
arguments <- commandArgs(trailingOnly = TRUE)
suppressMessages(pkgload::load_all(arguments[[1L]], quiet = TRUE, export_all = TRUE, helpers = TRUE))
reporter <- testthat::ListReporter$new()
started <- Sys.time()
outcome <- tryCatch({ testthat::test_file(arguments[[2L]], reporter = reporter, stop_on_failure = FALSE); "" },
    error = function(e) conditionMessage(e))
results <- reporter$get_results()
kinds <- unlist(lapply(results, function(t) vapply(t$results, function(r) class(r)[[1L]], "")))
row <- data.frame(file = basename(arguments[[2L]]), passed = sum(kinds == "expectation_success"),
    failed = sum(kinds == "expectation_failure"), errors = sum(kinds == "expectation_error") + nzchar(outcome),
    skipped = sum(kinds == "expectation_skip"), seconds = round(as.numeric(difftime(Sys.time(), started, units = "secs")), 1),
    note = substr(gsub("[\\t\\r\\n]+", " ", outcome), 1L, 300L), stringsAsFactors = FALSE)
utils::write.table(row, arguments[[3L]], sep = "\\t", quote = FALSE, row.names = FALSE)
'
script <- file.path(tempdir(), "dump-run-child.R"); writeLines(child, script)
table <- file.path(out, paste0(tag, ".tests.tsv"))
if (length(env)) do.call(Sys.setenv, as.list(env))
status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", script, root, file.path(root, "tests", "testthat", file), table),
    stdout = file.path(out, paste0(tag, ".stdout.txt")), stderr = file.path(out, paste0(tag, ".stderr.txt")))
cat(sprintf("dump-run %s: child exit %s\n", file, status))
changed <- system2("git", c("status", "--porcelain", "tests/testdata/gui-entry"), stdout = TRUE)
for (line in changed) {
    path <- trimws(substring(line, 4L))
    dir.create(file.path(out, "gui-entry"), showWarnings = FALSE)
    file.copy(path, file.path(out, "gui-entry", basename(path)), overwrite = TRUE)
}
sums <- vapply(list.files(out, pattern = "\\.(dump)$|\\.json$", recursive = TRUE, full.names = TRUE),
    function(f) digest::digest(file = f, algo = "sha256"), "")
if (length(sums)) utils::write.table(data.frame(file = sub(paste0(out, "/"), "", names(sums), fixed = TRUE), sha256 = unname(sums)),
    file.path(out, paste0(tag, ".dump-sha256.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
