# KIT-317 counted-request generation wrapper (generation-only element; not part of the pinned harness head 7f56afa1; freeze commit).
# Same as k317-l0-generate.R (kit-317-l0gen3, b9648228) except for the mode: it runs the unchanged generator k317-make-requests.py in its COUNTED
# mode (no --l0, no baseline arguments) on the runner, with the runner's Rscript for its plan check, with --package-commit = the freeze commit, and copies
# the generated request files, records, skeleton plans and sizing.tsv, a sha256 of each, the generator's exit status and its text output to the out folder.
# No cell value is involved. The freeze commit is passed as the second argument (the commit contains this file, so it cannot be written into it);
# head-check.txt records whether the runner's HEAD equals it (the coordinator compares; the check does not stop the run).
# Usage: Rscript k317-counted-generate.R <out dir> <freeze commit sha (40 hex)>
a <- commandArgs(trailingOnly = TRUE)
out <- a[[1L]]
commit <- a[[2L]]
if (!grepl("^[0-9a-f]{40}$", commit)) stop("the second argument is the 40-hex freeze commit", call. = FALSE)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
head <- suppressWarnings(system2("git", c("rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE))
writeLines(c(paste("commit", commit), paste("head", if (length(head)) head[[1L]] else "unreadable"),
             if (length(head) && identical(head[[1L]], commit)) "equal" else "differs"), file.path(out, "head-check.txt"))
gen <- file.path(tempdir(), "gen")
h <- "docs/qa/workflow-execution/kit/kit-317/harness"
args <- c("-I", file.path(h, "k317-make-requests.py"), "--root", ".", "--out", gen,
          "--package-commit", commit, "--workflow-blob", "d7d75265")
txt <- suppressWarnings(system2("python3", args, stdout = TRUE, stderr = TRUE))
st <- attr(txt, "status"); if (is.null(st)) st <- 0L
writeLines(txt, file.path(out, "generator-output.txt"))
writeLines(as.character(st), file.path(out, "generator-exit.txt"))
if (st == 0L && dir.exists(gen)) {
  fs <- list.files(gen, recursive = TRUE, full.names = FALSE)
  for (f in fs) {
    dir.create(file.path(out, "gen", dirname(f)), showWarnings = FALSE, recursive = TRUE)
    file.copy(file.path(gen, f), file.path(out, "gen", f), overwrite = TRUE)
  }
  sha <- vapply(fs, function(f) {
    r <- system2("sha256sum", file.path(gen, f), stdout = TRUE); sub(" .*", "", r)
  }, "")
  writeLines(paste0(sha, "  ", fs), file.path(out, "generated-sha256.txt"))
}
quit(status = st, save = "no")
