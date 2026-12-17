# KIT-317 N-09 / 7.4: the report step that consumes replica-runs.txt. Usage (package root):
#   Rscript <this file> <scored folder> <plan.tsv> <results folder> [<replica-check.tsv of job b>]
# Copies the job's scored outputs into the results folder without the baseline replicas (k317ReportFilter in k317-harness-lib.R).
source("docs/qa/workflow-execution/kit/kit-317/harness/k317-harness-lib.R")
a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 3L) { cat("usage: k317-report-filter.R <scored folder> <plan.tsv> <results folder>\n"); quit(status = 1L) }
res <- tryCatch(k317ReportFilter(a[[1L]], a[[2L]], a[[3L]], if (length(a) >= 4L) a[[4L]]), k317_harness_error = function(e) { cat(class(e)[[1L]], ": ", conditionMessage(e), "\n", sep = ""); quit(status = 1L) })
cat("report filter done\n")
