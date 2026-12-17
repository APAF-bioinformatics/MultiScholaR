# KIT-167 range-mode fold-ins: run the fold-in tests (helper-range.R, test-range-fold.R) against the
# audited base commit, in a worktree of that commit, with the working directory set to the worktree so
# val-tests.R tests the base code (it resolves the harness relative to the working directory).
# No mutants: T-FOLD-3/4/5/11 pin behaviour the base already has (argued in KIT-167.md 27.14).
# Usage: Rscript split-range-fold.R <out dir> <base commit> [test files, default range-fold]
a <- commandArgs(trailingOnly = TRUE)
base <- a[[2L]]
files <- if (length(a) >= 3L) a[[3L]] else "range-fold"
dir.create(a[[1L]], recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(a[[1L]])
harness <- "docs/qa/workflow-execution/kit/kit-159/harness"
tests <- file.path(harness, "msrval/tests/testthat")
wt <- file.path(tempdir(), "base-wt")
system2("git", c("worktree", "add", "--detach", wt, base))
copy <- paste0("test-", strsplit(files, ",", fixed = TRUE)[[1L]], ".R")
file.copy(file.path(tests, c("helper-range.R", copy)), file.path(wt, tests), overwrite = TRUE)
log <- file.path(out, "base.log")
old <- setwd(wt)
st <- system2("Rscript", c(file.path(harness, "val-tests.R"), file.path(out, "base"),
                           "--files", files), stdout = log, stderr = log)
setwd(old)
cat(sprintf("KIT167-SPLIT base=%s exit=%s\n", base, st))
cat(readLines(log), sep = "\n")
