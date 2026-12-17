# KIT-167: run the ticket tests (kit-167/tests, as committed at the head) against the scripts of an earlier
# commit, in a worktree of it with the working directory set there (val-tests.R resolves the harness from
# the working directory). The new and changed tests must fail where the fix is absent.
# Usage: Rscript split-ticket-tests.R <out dir> <base commit>
a <- commandArgs(trailingOnly = TRUE)
base <- a[[2L]]
dir.create(a[[1L]], recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(a[[1L]])
kit <- "docs/qa/workflow-execution/kit"
wt <- file.path(tempdir(), "base-wt")
system2("git", c("worktree", "add", "--detach", wt, base))
file.copy(list.files(file.path(kit, "kit-167/tests"), full.names = TRUE),
          file.path(wt, kit, "kit-167/tests"), overwrite = TRUE)
log <- file.path(out, "base.log")
old <- setwd(wt)
st <- system2("Rscript", c(file.path(kit, "kit-159/harness/val-tests.R"), file.path(out, "base"),
                           "--ticket", file.path(kit, "kit-167")), stdout = log, stderr = log)
setwd(old)
cat(sprintf("KIT167-SPLIT base=%s exit=%s\n", base, st))
cat(readLines(log), sep = "\n")
