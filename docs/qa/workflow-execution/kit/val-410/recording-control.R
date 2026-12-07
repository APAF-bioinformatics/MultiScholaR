# VAL-410 control: run one test file at an OLDER commit (its own tests and stored values, its own helpers) with the dump switches
# set, via dump-run.R from a detached worktree. Question: does the runner at that commit reproduce the stored values (the file's
# own expectations pass) or does it show last-bit/platform drift; and, compared with the dump at the current tree, which leaves
# moved since. Applies nothing.
# Usage (package root, full history): Rscript recording-control.R <commit> <test file> <out dir> <ENV_VAR|ENV_VAR=value> ...
arguments <- commandArgs(trailingOnly = TRUE)
stopifnot(length(arguments) >= 3L)
ref <- arguments[[1L]]; file <- arguments[[2L]]; out <- arguments[[3L]]; specs <- arguments[-(1:3)]
dir.create(out, recursive = TRUE, showWarnings = FALSE); out <- normalizePath(out)
head <- normalizePath(".")
tree <- file.path(tempdir(), "control-tree")
stopifnot(system2("git", c("worktree", "add", "--detach", tree, ref)) == 0L)
runner <- file.path(head, "docs/qa/workflow-execution/kit/val-410/dump-run.R")
old <- setwd(tree)
status <- system2(file.path(R.home("bin"), "Rscript"), c(runner, out, file, specs))
setwd(old)
cat(sprintf("recording-control %s at %s: exit %s\n", file, ref, status))
writeLines(c(paste("commit", system2("git", c("-C", tree, "rev-parse", "HEAD"), stdout = TRUE)), paste("file", file)), file.path(out, "control-meta.txt"))
