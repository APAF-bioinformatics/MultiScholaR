# KIT-317 7.4 / L-05: the baseline replicas of R6b job b equal job a's. Usage (package root):
#   Rscript <this file> <job a records-summary.tsv> <job b records-summary.tsv> <out dir>
# The replica runs are the `replica-cells.tsv` of job b's unit folders; here: every `none` run of job b. Writes <out dir>/replica-check.tsv
# (run, field, result) and prints one count line. No hash is printed. Exit 1 when any pair is not equal or missing.
source("docs/qa/workflow-execution/kit/kit-317/harness/k317-harness-lib.R")
a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 3L) { cat("usage: k317-replica-check.R <a records-summary.tsv> <b records-summary.tsv> <out dir>\n"); quit(status = 1L) }
rd <- function(f) utils::read.delim(f, colClasses = "character", na.strings = character(), quote = "", comment.char = "")
ra <- rd(a[[1L]]); rb <- rd(a[[2L]])
runs <- rb$run[rb$option == "none" & rb$induced == ""]
res <- k317ReplicaCompare(ra, rb, runs)
dir.create(a[[3L]], recursive = TRUE, showWarnings = FALSE)
utils::write.table(res, file.path(a[[3L]], "replica-check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("n=%d n_equal=%d n_not_equal=%d n_missing=%d\n", nrow(res), sum(res$result == "equal"), sum(res$result == "not equal"), sum(res$result == "missing")))
if (!nrow(res) || any(res$result != "equal")) quit(status = 1L)
