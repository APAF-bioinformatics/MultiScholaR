# KIT-317 S8 artifact checker (A1-04, F-02): every counted job's `input-cache.txt` must show restore_hit=true, will_save=false,
# save_refused=none, blob count and bytes equal to the manifest, and the marker's manifest hash. A job folder without input-cache.txt FAILS.
# Usage: Rscript <this file> <dir of downloaded `scripts` artifacts, one sub-folder per job> <input-manifest.tsv> <expected number of jobs> [<out tsv>]
# Exit 1 when any check fails or fewer job folders than expected. Prints check names and ok flags only.
source("docs/qa/workflow-execution/kit/kit-317/harness/k317-harness-lib.R")
a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 3L || !grepl("^[0-9]+$", a[[3L]])) { cat("usage: k317-check-artifacts.R <artifacts dir> <manifest> <expected jobs> [<out tsv>]\n"); quit(status = 1L) }
jobs <- list.dirs(a[[1L]], recursive = FALSE, full.names = TRUE)
expected <- as.integer(a[[3L]])      # required: 17 for the counted sends (14 requests, three of them split in two)
rows <- lapply(jobs, function(j) {
    f <- list.files(j, "^input-cache[.]txt$", recursive = TRUE, full.names = TRUE)
    lines <- if (length(f) == 1L) readLines(f, warn = FALSE) else NULL
    cbind(job = basename(j), k317CheckInputCache(lines, a[[2L]]))
})
res <- if (length(rows)) do.call(rbind, rows) else data.frame(job = character(), check = character(), ok = logical())
if (length(jobs) != expected) res <- rbind(res, data.frame(job = "(all)", check = "expected number of job folders", ok = FALSE))
if (length(a) >= 4L) utils::write.table(res, a[[4L]], sep = "\t", quote = FALSE, row.names = FALSE)
print(res, row.names = FALSE)
cat(sprintf("jobs=%d failed_checks=%d\n", length(jobs), sum(!res$ok)))
if (!all(res$ok)) quit(status = 1L)
