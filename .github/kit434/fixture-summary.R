#!/usr/bin/env Rscript
# KIT-434 (F434-09): every real consensus estimate logged by the test run, and the fixtures at or below each candidate t.
args <- commandArgs(TRUE); indir <- args[[1]]; outdir <- args[[2]]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
fs <- list.files(indir, pattern = "\\.estimates\\.tsv$", recursive = TRUE, full.names = TRUE)
d <- do.call(rbind, lapply(fs, function(f) tryCatch(utils::read.delim(f, quote = "", stringsAsFactors = FALSE), error = function(e) NULL)))
st <- do.call(rbind, lapply(list.files(indir, pattern = "^status\\.tsv$", recursive = TRUE, full.names = TRUE),
  function(f) utils::read.delim(f, header = FALSE, col.names = c("file", "status"), quote = "")))
utils::write.table(d, file.path(outdir, "estimates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
utils::write.table(st, file.path(outdir, "file-status.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
options(width = 250)
cat("== test files run:", nrow(st), "; with an error or a failure:", sum(!grepl("failed 0 ", st$status) | grepl("error", st$status)), "==\n")
print(st, row.names = FALSE)
cat("\n== real duplicateCorrelation calls logged:", nrow(d), "==\n")
if (nrow(d)) {
  d$estimate <- as.numeric(d$estimate)
  for (t in c(0, 0.05, 0.10)) {
    s <- d[is.finite(d$estimate) & d$estimate <= t, ]
    cat(sprintf("\n-- estimate <= %.2f: %d of %d calls, %d distinct (file, test) --\n", t, nrow(s), nrow(d), nrow(unique(s[c("file", "test")]))))
    if (nrow(s)) print(unique(s[order(s$file, s$test), ]), row.names = FALSE)
  }
  cat("\n-- all calls (file, test, estimate, blocks, observations) --\n"); print(d[order(d$file, d$test), ], row.names = FALSE)
}
