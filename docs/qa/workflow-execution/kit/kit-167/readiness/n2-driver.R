# KIT-167 N2 driver (VAL-1063, K167P-10): runs the toy lifecycle through the entry script, the
# bad-hash stage and the check, and writes readiness-n2/ (status.tsv, sentinel.tsv, recomputed.tsv)
# beside val-out/. Run from the package root in a run-tests request; then expect-readiness.R.
#
#   Rscript docs/qa/workflow-execution/kit/kit-167/readiness/n2-driver.R <out folder>
#
# The sentinel counts are counts only: the line of a private log is never printed.

args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[[1L]] else "k167-n2-out"
harness <- "docs/qa/workflow-execution/kit/kit-159/harness"
evidence <- "docs/qa/workflow-execution/kit/kit-167/readiness"
sentinel <- "SENTINEL-K167-7f3a9c41d2b8e605"
val_out <- "val-out"
n2_dir <- file.path(val_out, "readiness-n2")
dir.create(n2_dir, recursive = TRUE, showWarnings = FALSE)

runEntry <- function(...) {
    lines <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
        c(file.path(harness, "val-run.R"), ...), stdout = TRUE, stderr = TRUE))
    status <- attr(lines, "status")
    list(exit = if (is.null(status)) 0L else as.integer(status), lines = lines)
}
lastTemplate <- function(lines) {
    t <- grep("^\\[msrval\\]", lines, value = TRUE)
    if (length(t)) t[[length(t)]] else ""
}
steps <- list()
addStep <- function(step, r, run_label = NA_character_) {
    steps[[length(steps) + 1L]] <<- data.frame(
        step = step, exit = as.character(r$exit), line = lastTemplate(r$lines),
        sentinel_in_console = as.character(sum(grepl(sentinel, r$lines, fixed = TRUE))),
        run_written = as.character(!is.na(run_label) && dir.exists(file.path(val_out, "runs", run_label))),
        stringsAsFactors = FALSE)
}

ok <- runEntry("lifecycle", file.path(evidence, "toy-ok"), "lifecycle", "toy-n2", "--dataset", "toy", "--chunks", "4")
addStep("lifecycle_ok", ok, "toy-n2")
bad <- runEntry("lifecycle", file.path(evidence, "toy-bad"), "lifecycle", "toy-badhash-n2", "--dataset", "toy", "--chunks", "4")
addStep("lifecycle_badhash", bad, "toy-badhash-n2")
chk <- runEntry("check", file.path(val_out, "runs", "toy-n2"), "--manifest",
                file.path(evidence, "toy-ok", "lifecycle", "inputs.tsv"), "--phase", "lifecycle")
addStep("check", chk)
utils::write.table(do.call(rbind, steps), file.path(n2_dir, "status.tsv"), sep = "\t", quote = FALSE,
                   row.names = FALSE)

# Sentinel hits in the job's private logs (counts only): the search of the uploaded files is not vacuous
private <- file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "val-private")
files <- list.files(private, recursive = TRUE, full.names = TRUE, all.files = TRUE)
hits <- vapply(files, function(f) {
    sum(grepl(sentinel, readLines(f, warn = FALSE, skipNul = TRUE), fixed = TRUE))
}, numeric(1))
utils::write.table(data.frame(where = "private_logs", hits = as.character(sum(hits)),
                              files = as.character(length(files))),
                   file.path(n2_dir, "sentinel.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# G14: the two probe cells' tables recomputed alone, in this process
source(file.path(evidence, "toy-ok", "lifecycle", "ticket.R"))
probe <- c("u09@ref", "u10@ref")
alone <- vapply(probe, function(cell) {
    f <- tempfile(fileext = ".tsv")
    if (requireNamespace("msrval", lib.loc = file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "val-lib"),
                         quietly = TRUE)) {
        utils::getFromNamespace("valWriteDa", "msrval")(toyRows(sub("@.*$", "", cell)), f)
    }
    if (file.exists(f)) digest::digest(file = f, algo = "sha256") else NA_character_
}, "")
utils::write.table(data.frame(cell = probe, sha256 = unname(alone)), file.path(n2_dir, "recomputed.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE)

dir.create(out, recursive = TRUE, showWarnings = FALSE)
file.copy(val_out, out, recursive = TRUE)
status <- system2(file.path(R.home("bin"), "Rscript"),
                  c(file.path(evidence, "expect-readiness.R"), val_out, "--set", "toy",
                    "--out", file.path(out, "expect-toy.tsv")))
quit(status = 0L)
