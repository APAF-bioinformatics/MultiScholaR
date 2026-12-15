# KIT-295 restart rule R2: the report step's refused-cells.tsv. Usage (package root):
#   Rscript <this file> <out file> <counted script output folder>... [--exclude <replica-runs.txt>]
# Lists every planned cell that did not complete (k317RefusedCells in k317-harness-lib.R), from the cells.tsv and records the counted scripts already wrote.
source("docs/qa/workflow-execution/kit/kit-317/harness/k317-harness-lib.R")
a <- commandArgs(trailingOnly = TRUE)
ex <- character()
if ("--exclude" %in% a) { i <- match("--exclude", a); ex <- trimws(readLines(a[[i + 1L]], warn = FALSE)); a <- a[-c(i, i + 1L)] }
if (length(a) < 2L) { cat("usage: k317-refused-cells.R <out file> <counted output folder>... [--exclude <replica-runs.txt>]\n"); quit(status = 1L) }
res <- tryCatch(k317RefusedCells(a[-1L], exclude = ex[nzchar(ex)]), k317_harness_error = function(e) { cat(class(e)[[1L]], ": ", conditionMessage(e), "\n", sep = ""); quit(status = 1L) })
dir.create(dirname(a[[1L]]), recursive = TRUE, showWarnings = FALSE)
utils::write.table(res, a[[1L]], sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
cat(sprintf("refused-cells: %d refused, %d failed, %d reset\n", sum(res$outcome == "refused"), sum(res$outcome == "failed"), sum(res$outcome == "reset")))
