# Probe, not for merge: the session made by the code of adf150a93^ (before the every-pair mark), opened by this checkout.
here <- getwd()
keep <- file.path(dirname(here), "old-every-pair-keep")
old <- file.path(dirname(here), "old-every-pair-tree")
system2("git", c("worktree", "add", "--detach", old, "ca1d1ce858a2c76e8a33a5a3899371a3b3e217ed"))
script <- file.path(here, "tools", "probe", "old-every-pair.R")
for (run in list(c("make", old), c("open", here))) {
    setwd(run[[2L]])
    status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", script, run[[1L]], keep, run[[2L]]))
    cat("PROBE phase", run[[1L]], "exit", status, "\n")
}
