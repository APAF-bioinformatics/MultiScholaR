# KIT-275 R3: runs the regeneration's pure functions on constructed cases and compares them with the predictions derived in Python. Run from the package root by the
# run-tests `scripts` mechanism. Steps: the bound hashes of the counted scripts (sim d972252d, score ee99cbb4, fixture 407949a9) and parse of the new scripts; E0 of the
# generator (e0-diff.py) and e0-r3 (every hunk of the changed scripts against r2.1's tagged, the copies identical); seeds-disjoint; the cases (python3 -I make-regen-selftest.py);
# regen-core.R on each; compare (python3 -I check-regen-selftest.py). Output: K275_REGEN_SELFTEST_OUT (default k275-regen-selftest). Exit 1 on any difference.
options(warnPartialMatchDollar = TRUE)
globalCallingHandlers(warning = function(w) {
    if (grepl("partial match of", tolower(conditionMessage(w)), fixed = TRUE)) stop(paste("partial-match guard:", conditionMessage(w)), call. = FALSE)
})
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]])))
regen <- dirname(here)
kit <- dirname(regen)
work <- Sys.getenv("K275_REGEN_SELFTEST_OUT", "k275-regen-selftest")
dir.create(work, recursive = TRUE, showWarnings = FALSE)
work <- normalizePath(work)
bound <- c("sim-k275.R" = "d972252dee0bb81a", "score-k275.R" = "ee99cbb40e5c621d", "fixture-k275.R" = "407949a9a6c0f90f")
ok_hash <- vapply(names(bound), function(f) {
    sha <- strsplit(system2("sha256sum", shQuote(file.path(kit, f)), stdout = TRUE), " ")[[1L]][[1L]]
    ok <- startsWith(sha, bound[[f]])
    cat(sprintf("bound: %s %s (%s)\n", f, substr(sha, 1L, 16L), if (ok) "as declared" else "DIFFERS"))
    ok
}, logical(1L))
if (!all(ok_hash)) quit(save = "no", status = 1L)
scripts <- c(file.path(regen, c("regen-core.R", "regen-k275.R", "score-regen.R")), file.path(here, "run-regen-selftest.R"))
parsed <- vapply(scripts, function(f) {
    ok <- tryCatch({ parse(file = f); TRUE }, error = function(e) { cat(sprintf("parse: %s FAILED: %s\n", basename(f), conditionMessage(e))); FALSE })
    if (ok) cat(sprintf("parse: %s parses\n", basename(f)))
    ok
}, logical(1L))
if (!all(parsed)) quit(save = "no", status = 1L)
for (tool in list(file.path(kit, "e0-diff.py"), file.path(kit, "e0-r3.py"), file.path(regen, "seeds-disjoint.py"))) {
    out <- system2("python3", c("-I", shQuote(tool)), stdout = TRUE, stderr = TRUE)
    cat(tail(out, 6L), sep = "\n")
    if (!is.null(attr(out, "status")) && attr(out, "status") != 0L) quit(save = "no", status = 1L)
}
made <- system2("python3", c("-I", shQuote(file.path(here, "make-regen-selftest.py")), shQuote(work)), stdout = TRUE, stderr = TRUE)
cat(made, sep = "\n")
Sys.setenv(K275_BOOT_B = "200")
source(file.path(regen, "regen-core.R"), local = FALSE)
readText <- function(path) utils::read.delim(path, stringsAsFactors = FALSE, colClasses = "character", na.strings = "NA")
writeTsv <- function(x, path) utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
index <- readText(file.path(work, "index.tsv"))
for (i in seq_len(nrow(index))) {
    name <- index$case[[i]]
    mode <- index$mode[[i]]
    folder <- file.path(work, "cases", name)
    out <- file.path(work, "out", name)
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    if (identical(mode, "pair")) {
        side <- function(f, status) {
            x <- readText(file.path(folder, f))
            list(table = data.frame(feature = x$feature, logFC = num(x$logFC), t = num(x$t), p = num(x$p), stringsAsFactors = FALSE), v = stats::setNames(num(x$v), x$feature), status = status)
        }
        meta <- readText(file.path(folder, "meta.tsv"))
        xs <- readText(file.path(folder, "x.tsv"))
        pr <- formPair(side("P.tsv", meta$status_p[[1L]]), side("Q.tsv", meta$status_q[[1L]]), stats::setNames(num(xs$x), xs$feature))
        writeTsv(as.data.frame(lapply(pr, function(v) if (length(v) != 1L) NA else v), stringsAsFactors = FALSE), file.path(out, "pair.tsv"))
    } else if (identical(mode, "gate")) {
        g <- gateCompare(readText(file.path(folder, "new.tsv")), readText(file.path(folder, "old.tsv")))
        writeTsv(g, file.path(out, "gate.tsv"))
        writeLines(if (gatePasses(g)) "TRUE" else "FALSE", file.path(out, "gate_passes.txt"))
    } else if (identical(mode, "dup_journey") || identical(mode, "dup_pair")) {
        x <- readText(file.path(folder, "table.tsv"))
        d <- duplicateKeys(x, if (identical(mode, "dup_journey")) ROW_KEY else c("tier", "design", "r", "pair"))
        writeTsv(data.frame(key = d, stringsAsFactors = FALSE), file.path(out, "dups.tsv"))
    } else if (identical(mode, "cells")) {
        pairs <- readText(file.path(folder, "pairs.tsv"))
        pairs$r <- as.character(as.integer(pairs$r) - 2000L)
        gate_ok <- identical(readText(file.path(folder, "gate.tsv"))$gate_ok[[1L]], "TRUE")
        cells <- regenCells(pairs, gate_ok)
        if (!is.null(cells)) writeTsv(cells, file.path(out, "cells.tsv"))
    }
}
checked <- system2("python3", c("-I", shQuote(file.path(here, "check-regen-selftest.py")), shQuote(work)), stdout = TRUE, stderr = TRUE)
cat(checked, sep = "\n")
status <- attr(checked, "status")
quit(save = "no", status = if (is.null(status)) 0L else status)
