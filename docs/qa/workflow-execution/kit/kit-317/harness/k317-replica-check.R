# KIT-317 7.4 / L-05, N-09: the baseline replicas of R6b job b equal job a's. Usage (package root):
#   Rscript <this file> <job a folder> <job b folder> <out dir>
# A job folder is the job's `out` folder: one subfolder per unit, each with `records-summary.tsv`; a file given instead of a folder is read as one
# records-summary.tsv. The replica runs are the `run` column of the `replica-cells.tsv` files of job b's unit folders (written by counted.R for the
# `replica=` token). Writes <out dir>/replica-check.tsv (run, field, result) and <out dir>/replica-runs.txt (the runs the report leaves out: replica
# rows are an instrument condition, never reported; score-job.R copies the list beside its outputs). Prints one count line, no hash. Exit 1 when any
# pair is not equal or missing, or when job b names no replica run.
source("docs/qa/workflow-execution/kit/kit-317/harness/k317-harness-lib.R")
a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 3L) { cat("usage: k317-replica-check.R <job a folder> <job b folder> <out dir>\n"); quit(status = 1L) }
rd <- function(f) utils::read.delim(f, colClasses = "character", na.strings = character(), quote = "", comment.char = "")
summaries <- function(p) {
    fs <- if (dir.exists(p)) list.files(p, "^records-summary[.]tsv$", recursive = TRUE, full.names = TRUE) else p
    if (!length(fs)) return(NULL)
    do.call(rbind, lapply(fs, function(f) { d <- rd(f); d[, intersect(c("run", "pre_sha256", "matrix_pre_sha256"), names(d)), drop = FALSE] }))
}
ra <- summaries(a[[1L]]); rb <- summaries(a[[2L]])
rc <- if (dir.exists(a[[2L]])) list.files(a[[2L]], "^replica-cells[.]tsv$", recursive = TRUE, full.names = TRUE) else character()
runs <- if (length(rc)) unique(unlist(lapply(rc, function(f) rd(f)$run))) else character()
res <- if (is.null(ra) || is.null(rb)) data.frame(run = character(), field = character(), result = character()) else k317ReplicaCompare(ra, rb, runs)
dir.create(a[[3L]], recursive = TRUE, showWarnings = FALSE)
utils::write.table(res, file.path(a[[3L]], "replica-check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(runs, file.path(a[[3L]], "replica-runs.txt"))
cat(sprintf("n=%d n_equal=%d n_not_equal=%d n_missing=%d\n", nrow(res), sum(res$result == "equal"), sum(res$result == "not equal"), sum(res$result == "missing")))
if (!nrow(res) || any(res$result != "equal")) quit(status = 1L)
