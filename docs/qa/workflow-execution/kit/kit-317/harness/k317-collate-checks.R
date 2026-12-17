# KIT-295 run 3 report step: one checks.tsv for the results twin. Usage (package root):
#   Rscript <this file> <out file> <counted script output folder>...
# Collates every unit's checks.tsv (k317CollateChecks in k317-harness-lib.R); the figure reader uses the rows with check == da_test_applied_equals_requested.
source("docs/qa/workflow-execution/kit/kit-317/harness/k317-harness-lib.R")
a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 2L) { cat("usage: k317-collate-checks.R <out file> <counted output folder>...\n"); quit(status = 1L) }
res <- tryCatch(k317CollateChecks(a[-1L]), k317_harness_error = function(e) { cat(class(e)[[1L]], ": ", conditionMessage(e), "\n", sep = ""); quit(status = 1L) })
dir.create(dirname(a[[1L]]), recursive = TRUE, showWarnings = FALSE)
utils::write.table(res, a[[1L]], sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
cat(sprintf("checks: %d rows from %d units\n", nrow(res), length(unique(res$unit))))
