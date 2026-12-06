# KIT-316: the parse check that precedes every simulator request (no R runs on the laptop). Parses every R file of this
# directory and applies each run copy's anchored edits to its pinned base script without running it (K316_DRYRUN=1: an
# anchor that is not found exactly once, a file that is not the pinned one, or a patched text that does not parse stops
# that copy). Exit status 1 when anything fails.   Rscript docs/qa/workflow-execution/kit/kit-316/sim/k316_parse.R
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
bad <- 0L
for (file in list.files(here, pattern = "[.]R$", full.names = TRUE)) {
    message <- tryCatch({ parse(file, keep.source = FALSE); "" }, error = function(e) conditionMessage(e))
    cat(sprintf("%s %s %s\n", if (nzchar(message)) "FAILS " else "parses", basename(file), gsub("[\r\n]+", " ", message)))
    if (nzchar(message)) bad <- bad + 1L
}
base_dir <- file.path(tempdir(), "k316-base")
for (simulator in c("s1", "s2", "s3", "s4")) {
    status <- system2("Rscript", file.path(here, sprintf("k316_%s.R", simulator)), env = c("K316_DRYRUN=1", paste0("K316_BASE_DIR=", base_dir)))
    cat(sprintf("dry run %s: exit %s\n", simulator, status))
    if (!identical(as.integer(status), 0L)) bad <- bad + 1L
}
cat(sprintf("k316 parse check: %d failing\n", bad))
quit(save = "no", status = if (bad) 1L else 0L)
