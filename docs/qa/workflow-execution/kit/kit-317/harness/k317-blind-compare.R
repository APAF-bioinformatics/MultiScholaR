# KIT-317 S15 blind-compare (8.1 (d)): compares, inside the job, the L0 cells' identity fields with the committed 0.9.1 records.
# Usage (package root): Rscript <this file> <out dir> <baseline root> <manifest sha256> <l0-map.tsv> [<l0-identity.tsv>]
#   baseline root     directory, or git:<ref>:<folder> (request fetch_refs: ["v0.9-staging"]); the folder is docs/qa/kit-317/baseline-091
#   manifest sha256   the pinned sha256 of the folder's manifest.tsv; every file read is checked against that manifest
#   l0-identity.tsv   default RUNNER_TEMP/val-private/l0-identity.tsv, written by counted.R in L0 mode
#   K317_MAP_SHA256   (environment, set by the request generator) the pinned sha256 of the map; a different file refuses (k317_map_sha)
# Writes <out dir>/blind-compare.tsv: pair_id, field, result (equal | not equal | missing), parts_differing (names only), then one count line.
# Prints the count line only. No value, hash or count of a cell is printed or written, including in errors (a class and a fixed sentence).
# Exit: 0 written; 2 written with missing > 0 (a mechanics fault under 7.2, not a result); 1 error (class in error-class.txt).
source("docs/qa/workflow-execution/kit/kit-317/harness/k317-harness-lib.R")
a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 4L) { cat("usage: k317-blind-compare.R <out dir> <baseline root> <manifest sha256> <l0-map.tsv> [<l0-identity.tsv>]\n"); quit(status = 1L) }
out <- a[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
r <- tryCatch({
    ident <- if (length(a) >= 5L) a[[5L]] else k317L0IdentityPath()
    if (!file.exists(ident)) k317Halt("k317_identity_absent", "k317_identity_absent: no l0-identity.tsv")
    l0 <- utils::read.delim(ident, colClasses = "character", na.strings = character(), quote = "", comment.char = "", check.names = FALSE)
    pin <- Sys.getenv("K317_MAP_SHA256")
    if (nzchar(pin) && !identical(k317Sha256File(a[[4L]]), pin)) k317Halt("k317_map_sha", "k317_map_sha: the map is not the pinned one")
    map <- utils::read.delim(a[[4L]], colClasses = "character", na.strings = character(), quote = "", comment.char = "", check.names = FALSE)
    reader <- if (any(map$kind == "baseline")) k317BaselineReader(a[[2L]], a[[3L]]) else NULL
    res <- k317BlindCompare(l0, map, reader)
    k317WriteBlind(res, file.path(out, "blind-compare.tsv"))
    k317L0Guard(out)
    cat(k317BlindCountLine(res), "\n")
    if (any(res$result == "missing")) 2L else 0L
}, error = function(e) {
    cls <- class(e)[[1L]]
    if (!startsWith(cls, "k317_")) cls <- "script_error"
    unlink(file.path(out, "blind-compare.tsv"))
    writeLines(cls, file.path(out, "error-class.txt"))
    cat("blind-compare failed:", cls, "\n")
    1L
})
quit(status = r)
