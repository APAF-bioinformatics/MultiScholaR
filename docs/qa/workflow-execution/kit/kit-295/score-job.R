# KIT-295: the job-level scorer call (SC-10), the last script of a request. Usage: Rscript score-job.R <out dir>
# K295_SCORER = "score" (counted), "sealed-score" (the second rehearsal: scored in a private folder, counts only exported) or "schema-check" (the redo, counts only); the unit runs of the job wrote their plan rows,
# records, truth files and private tables under RUNNER_TEMP/val-private/ (job/ and cells/).
source("docs/qa/workflow-execution/kit/kit-295/k295-lib.R")
k295Prelude()
source("docs/qa/workflow-execution/kit/kit-295/plan-writer.R")
if (identical(Sys.getenv("K317_L0"), "1")) {   # KIT-317 M-02: the scorer reads truth; an L0 request never scores
    cat("L0 refusal: k317_l0_score_refused\n")
    stop("k317_l0_score_refused: score-job.R is not run in an L0 request", call. = FALSE)
}
out <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(K295_ROOT = normalizePath("."))
mode <- Sys.getenv("K295_SCORER", "score")
job <- file.path(k295Tmp(), "val-private", "job")
pf <- list.files(job, "^plan-.*[.]tsv$", full.names = TRUE)
if (!length(pf)) { writeLines("no plan file in the job folder", file.path(out, "scorer-status.txt")); quit(status = 0L) }
plan <- do.call(rbind, lapply(pf, utils::read.delim, colClasses = "character", na.strings = character(), quote = "", check.names = FALSE))
# R3-04: the pairing columns at job level and the safeguard; R3-11: the primary check; the nuisance columns a set declares but its design lacks
pr <- k295AddPairing(plan, file.path(k295Tmp(), "val-private", "job", "pairing"))
plan <- pr$plan
k295Write(pr$check, file.path(out, "pairing-check.tsv"))
k295Write(data.frame(run = plan$run, primary_ok = plan$primary_ok, nuisance_missing = plan$nuisance_missing, stringsAsFactors = FALSE),
          file.path(out, "plan-columns.tsv"))
if (mode %in% c("score", "sealed-score") && any(pr$check$status == "UNPAIRED")) writeLines(paste("UNPAIRED:", paste(pr$check$item[pr$check$status == "UNPAIRED"], collapse = ", ")), file.path(out, "scorer-warning.txt"))
res <- tryCatch({
    k295ScoreJob(plan, file.path(job, "records"), file.path(k295Tmp(), "val-private", "cells"), out, mode = mode, private_dir = file.path(k295Tmp(), "val-private", "sealed-score"))
    "done"
}, error = function(e) { writeLines(paste(class(e)[[1L]], substr(conditionMessage(e), 1L, 300L)), file.path(out, "scorer-error.txt")); "error" })
writeLines(res, file.path(out, "scorer-status.txt"))
