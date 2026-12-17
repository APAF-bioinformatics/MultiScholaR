# KIT-295: the job-level scorer call (SC-10), the last script of a request. Usage: Rscript score-job.R <out dir>
# K295_SCORER = "score" (counted), "sealed-score" (the second rehearsal: scored in a private folder, counts only exported) or "schema-check" (the redo, counts only); the unit runs of the job wrote their plan rows,
# records, truth files and private tables under RUNNER_TEMP/val-private/ (job/ and cells/).
source("docs/qa/workflow-execution/kit/kit-295/k295-lib.R")
k295Prelude()
source("docs/qa/workflow-execution/kit/kit-295/plan-writer.R")
l0 <- identical(Sys.getenv("K317_L0"), "1")
if (l0 && !identical(Sys.getenv("K295_SCORER"), "schema-check")) {   # KIT-317 M-02: the scorer reads truth; an ordinary score is never run in L0 (N-04: the sealed schema-check is)
    cat("L0 refusal: k317_l0_score_refused\n")
    stop("k317_l0_score_refused: only the sealed schema-check runs score-job.R in an L0 request", call. = FALSE)
}
out <- commandArgs(trailingOnly = TRUE)[[1L]]
if (l0) {   # N-04: every scored output stays in RUNNER_TEMP/val-private; only the allowlisted schema-check.tsv is exported
    source(file.path(K317_DIR, "k317-cache-lib.R")); source(file.path(K317_DIR, "harness", "k317-harness-lib.R"))
    out_public <- out; out <- k317L0Private(out_public); options(warn = -1L)
    # Q-04: the console of this script goes to a private log; only the fixed lines below are printed
    dir.create(file.path(k295Tmp(), "val-private"), recursive = TRUE, showWarnings = FALSE)
    k317_log <- file(file.path(k295Tmp(), "val-private", "score-job-console.log"), open = "wt")
    sink(k317_log, type = "output"); sink(k317_log, type = "message")
    k317_unsink <- function() { sink(type = "message"); while (sink.number() > 0L) sink() }
    options(error = function() {      # P-07: a classed stop leaves its class (and nothing else) in the export
        k317_unsink()
        cls <- regmatches(geterrmessage(), regexpr("k317_[A-Za-z0-9_]+", geterrmessage())); if (!length(cls)) cls <- "script_error"
        try({ dir.create(out_public, recursive = TRUE, showWarnings = FALSE); writeLines(cls, file.path(out_public, "error-class.txt")); k317L0Guard(out_public) }, silent = TRUE)
        cat("L0 score-job failed:", cls, "\n"); quit(status = 1L)
    })
}
dir.create(out, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(K295_ROOT = normalizePath("."))
mode <- Sys.getenv("K295_SCORER", "score")
job <- file.path(k295Tmp(), "val-private", "job")
pf <- list.files(job, "^plan-.*[.]tsv$", full.names = TRUE)
pf <- pf[!startsWith(basename(pf), "plan-check-")]      # P-08: the plan-check files are not plans
# KIT-317 N-03: a plan the in-job check refused is not scored
pcf <- list.files(job, "^plan-check-.*[.]tsv$", full.names = TRUE)
if (any(vapply(pcf, function(f) nrow(utils::read.delim(f, colClasses = "character", quote = "")) > 0L, NA)))
    stop("k317_plan_check_failed: a plan-check file of the job has rows; nothing is scored", call. = FALSE)
if (!length(pf) && l0) stop("k317_l0_no_plan: the job folder holds no plan file; an L0 schema-check without a plan checks nothing", call. = FALSE)      # P-07
if (!length(pf)) { writeLines("no plan file in the job folder", file.path(out, "scorer-status.txt")); quit(status = 0L) }
plan <- do.call(rbind, lapply(pf, utils::read.delim, colClasses = "character", na.strings = character(), quote = "", check.names = FALSE))
# R3-04: the pairing columns at job level and the safeguard; R3-11: the primary check; the nuisance columns a set declares but its design lacks
pr <- k295AddPairing(plan, file.path(k295Tmp(), "val-private", "job", "pairing"))
plan <- pr$plan
# KIT-435: the per-feature export. The plain files go to a private folder (never `out`) and leave only encrypted to the laptop-only key (D-01, VAL-47). The plan's flags are
# checked against the export table before anything is scored: a flag outside it, or an export cell without one, refuses the job.
features_dir <- file.path(k295Tmp(), "val-private", "features")
unlink(features_dir, recursive = TRUE)
if (identical(Sys.getenv("K295_FEATURE_EXPORT"), "1") || ("export_features" %in% names(plan) && any(plan$export_features != "FALSE"))) {
    fx <- k295FeatureExportCheck(plan)
    k295Write(fx, file.path(out, "feature-export-plan-check.tsv"))
    if (nrow(fx)) stop("k435_export_plan_check_failed: the plan's export flags differ from the export table; nothing is scored", call. = FALSE)
}
k295Write(pr$check, file.path(out, "pairing-check.tsv"))
# KIT-317 T-01: the uploaded plan columns also carry the option and the replica flag (names and flags only), so the report step reads them from this file
is_replica <- if ("replica" %in% names(plan)) plan$replica %in% "TRUE" else rep(FALSE, nrow(plan))
k295Write(data.frame(run = plan$run, option = plan$option, replica = ifelse(is_replica, "TRUE", "FALSE"), primary_ok = plan$primary_ok, nuisance_missing = plan$nuisance_missing, stringsAsFactors = FALSE),
          file.path(out, "plan-columns.tsv"))
if (mode %in% c("score", "sealed-score") && any(pr$check$status == "UNPAIRED")) writeLines(paste("UNPAIRED:", paste(pr$check$item[pr$check$status == "UNPAIRED"], collapse = ", ")), file.path(out, "scorer-warning.txt"))
# KIT-317 N-09: the replica runs of the plan (R6b job b) are listed beside the outputs; the report step leaves them out (an instrument condition, never reported)
writeLines(plan$run[is_replica], file.path(out, "replica-runs.txt"))      # KIT-317 T-02: written in every job, empty when the plan has no replica
k448 <- identical(Sys.getenv("K448_REF"), "1")      # KIT-448: the referenced measures; the regenerated per-feature tables are hashed on the runner and never leave it (not even encrypted)
if (k448) options(k448.paper_keys = file.path(job, "paper-keys-cox.tsv"))
res <- tryCatch({
    k295ScoreJob(plan, file.path(job, "records"), file.path(k295Tmp(), "val-private", "cells"), out, mode = mode, private_dir = file.path(k295Tmp(), "val-private", "sealed-score"),
                 features_dir = features_dir)
    "done"
}, error = function(e) { writeLines(paste(class(e)[[1L]], substr(conditionMessage(e), 1L, 300L)), file.path(out, "scorer-error.txt")); "error" })
writeLines(res, file.path(out, "scorer-status.txt"))
# KIT-435 D-01: encrypt every per-feature file to the laptop-only key (the pinned SPKI hash is the one of .github/k158/install-public.pem, as KIT-282); a failure is an error status, never a plain file in `out`
enc_res <- "none"
if (k448 && !l0 && identical(mode, "score")) {      # KIT-448 (VAL-1125 (g)): only the sha256 and the row count of each regenerated 23-column table leave the job (F1); the plain files are removed
    ff <- list.files(features_dir, "^feature-lfc-.*[.]tsv$", full.names = TRUE)
    k295Write(data.frame(file = basename(ff), sha256 = vapply(ff, k295Sha256, ""), n_rows = vapply(ff, function(f) length(readLines(f, warn = FALSE)) - 1L, 1L), stringsAsFactors = FALSE),
              file.path(out, "ref-feature-hash.tsv"))
    unlink(ff)
    enc_res <- "hashed"
    cat("feature files hashed and removed:", length(ff), "\n")
} else if (!l0 && identical(mode, "score") && length(list.files(features_dir, "^feature-lfc-.*[.]tsv$"))) {
    enc_res <- tryCatch({
        k295EncryptFeatureFiles(features_dir, out, file.path(Sys.getenv("K295_ROOT"), ".github/k158/install-public.pem"),
                                expected_spki = "c8b2e9c68efd5b60baa9bb53cbb19e39511add10d484ac46cebcd68e566e4787")
        "done"
    }, error = function(e) { writeLines(class(e)[[1L]], file.path(out, "feature-export-encrypt-error.txt")); "error" })
    cat("feature files encrypted:", enc_res, "\n")
}
if (l0 && identical(res, "error")) stop("k317_l0_scorer_error: the sealed schema-check failed; its text stays in the private folder", call. = FALSE)      # Q-02
if (l0) {   # N-04: the sealed schema-check's counts, as the allowlisted file only
    sc <- file.path(out, "scorer-schema-check.tsv")
    dir.create(out_public, recursive = TRUE, showWarnings = FALSE)
    if (file.exists(sc)) k317L0ExportTable(sc, file.path(out_public, "schema-check.tsv"))      # P-01: no n_rows, no count column of any kind
    k317L0Guard(out_public)
    k317_unsink(); cat("L0 schema-check complete\n")
}
if (identical(enc_res, "error")) stop("k435_encrypt_failed: see feature-export-encrypt-error.txt; no plain per-feature file was written to the output", call. = FALSE)
