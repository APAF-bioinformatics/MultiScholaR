# KIT-317 L0 generation wrapper (generation-only element; not part of the pinned harness head 7f56afa1; r0.7 re-send of job c).
# Runs the unchanged generator k317-make-requests.py on the runner, with the runner's Rscript for its plan check, and copies the generated
# request files, l0-projection.tsv, a sha256 of each, the generator's exit status and its text output to the out folder. No cell value is involved.
# Usage: Rscript k317-l0-generate.R <out dir>
a <- commandArgs(trailingOnly = TRUE)
out <- a[[1L]]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
gen <- file.path(tempdir(), "gen")
h <- "docs/qa/workflow-execution/kit/kit-317/harness"
args <- c("-I", file.path(h, "k317-make-requests.py"), "--l0", "--root", ".", "--out", gen,
          "--package-commit", "7f56afa1add325ff6ae061275ad50dc3a20795cb",
          "--baseline-root", "docs/qa/kit-317/baseline-091",
          "--manifest-sha256", "08884d4f3463ea6a98cdcc245a41ae89f73982a23eb99c40e911f12ba4b0bbca",
          "--workflow-blob", "d7d75265")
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
