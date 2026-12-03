# KIT-295: the job-level scorer call (SC-10), the last script of a request. Usage: Rscript score-job.R <out dir>
# K295_SCORER = "score" (counted) or "schema-check" (the redo, counts only); the unit runs of the job wrote their plan rows,
# records, truth files and private tables under RUNNER_TEMP/val-private/ (job/ and cells/).
source("docs/qa/workflow-execution/kit/kit-295/k295-lib.R")
k295Prelude()
source("docs/qa/workflow-execution/kit/kit-295/plan-writer.R")
out <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(K295_ROOT = normalizePath("."))
mode <- Sys.getenv("K295_SCORER", "score")
job <- file.path(k295Tmp(), "val-private", "job")
pf <- list.files(job, "^plan-.*[.]tsv$", full.names = TRUE)
if (!length(pf)) { writeLines("no plan file in the job folder", file.path(out, "scorer-status.txt")); quit(status = 0L) }
plan <- do.call(rbind, lapply(pf, utils::read.delim, colClasses = "character", na.strings = character(), quote = "", check.names = FALSE))
res <- tryCatch({
    k295ScoreJob(plan, file.path(job, "records"), file.path(k295Tmp(), "val-private", "cells"), out, mode = mode)
    "done"
}, error = function(e) { writeLines(paste(class(e)[[1L]], substr(conditionMessage(e), 1L, 300L)), file.path(out, "scorer-error.txt")); "error" })
writeLines(res, file.path(out, "scorer-status.txt"))
