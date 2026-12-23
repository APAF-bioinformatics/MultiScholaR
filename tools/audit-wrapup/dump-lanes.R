# Audit of ux-fix-wrapup-1224 (throwaway branch): run GUI-entry lanes on the tree of one commit and write the content behind
# every recorded output (the oracles hold digests only). Usage: dump-lanes.R <tag> <commit> <lane,lane,...>
args <- commandArgs(trailingOnly = TRUE)
tag <- args[[1L]]; commit <- args[[2L]]; lanes <- strsplit(args[[3L]], ",", fixed = TRUE)[[1L]]
here <- getwd()
out <- file.path(here, "audit-out", tag)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
tree <- file.path(tempdir(), "tree")
stopifnot(system2("git", c("worktree", "add", "--detach", tree, commit)) == 0L)
file.copy(file.path(here, "tools/audit-wrapup/dump-body.R"), file.path(tree, "tests/testthat/test-zz-audit-dump.R"))
Sys.setenv(NOT_CRAN = "true", AUDIT_OUT = out, AUDIT_LANES = paste(lanes, collapse = ","),
    MULTISCHOLAR_GUI_ENTRY_RECORD_DIR = file.path(out, "records"))
setwd(tree)
pkgload::load_all(".", export_all = TRUE, helpers = TRUE)
result <- as.data.frame(testthat::test_file("tests/testthat/test-zz-audit-dump.R", reporter = "summary", stop_on_failure = FALSE))
unlink(file.path(out, "records", "kit411-text"), recursive = TRUE)
cat("commit", system2("git", c("rev-parse", "HEAD"), stdout = TRUE), "failed", sum(result$failed), "errors", sum(result$error),
    "passed", sum(result$passed), "\n")
if (sum(result$error)) quit(status = 1L)
