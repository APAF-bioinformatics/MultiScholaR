# KIT-167 N2a (K167P-10, fail first): expect-readiness.R on fixtures. `none` (an empty root): every
# assertion must fail. `correct`: every assertion must pass. One mutated copy of `correct` per
# assertion: only that assertion may fail. Writes n2a.tsv; exits 1 when any case is not as required.
#
#   Rscript docs/qa/workflow-execution/kit/kit-167/readiness/n2a.R <out dir>

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1L]] else "k167-n2a-out"
here <- "docs/qa/workflow-execution/kit/kit-167/readiness"
source(file.path(here, "expect-readiness.R"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

writeTsv <- function(df, path) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    utils::write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE)
}
writeJson <- function(x, path) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    jsonlite::write_json(x, path, auto_unbox = TRUE, null = "null")
}
runner <- function() {
    list(image_os = "ubuntu22", image_version = "20261201.1", cpu_model = "AMD EPYC 7763")
}
probeHashes <- c(`u09@ref` = strrep("a", 64L), `u10@ref` = strrep("b", 64L))

cellsFixture <- function() {
    grid <- expand.grid(unit = sprintf("u%02d", 1:12), arm = c("ref", "kern", "kernbad", "faulty"),
                        stringsAsFactors = FALSE)
    n <- nrow(grid)
    cells <- data.frame(unit = grid$unit, run = grid$unit, arm = grid$arm, exit = "completed",
                        stop_reason = "", step = "", class = "", message_sha256 = "", seconds = "2",
                        chunk = sprintf("a%02d", (seq_len(n) - 1L) %% 4L + 1L), stringsAsFactors = FALSE)
    bad <- cells$arm == "kernbad"
    cells$exit[bad] <- "refused"
    cells$step[bad] <- "identity_gate"
    cells$class[bad] <- "val_kernel_identity_failed"
    set <- function(unit, ...) {
        i <- which(cells$unit == unit & cells$arm == "faulty")
        v <- list(...)
        for (nm in names(v)) cells[[nm]][i] <<- v[[nm]]
    }
    set("u02", exit = "refused", class = "simpleError", message_sha256 = strrep("c", 64L))
    set("u05", exit = "refused", class = "simpleError", message_sha256 = strrep("d", 64L), seconds = "61",
        chunk = "a01")
    set("u08", exit = "did_not_complete", stop_reason = "memory", chunk = "a04")
    set("u12", chunk = "b01")
    cells
}

correctFixture <- function(root) {
    unlink(root, recursive = TRUE)
    writeJson(list(phase = "record", status = "completed", run = list(runner = runner())),
              file.path(root, "record", "rec", "provenance.json"))
    writeTsv(data.frame(package = sprintf("pkg%03d", 1:80), version = "1.0"),
             file.path(root, "record", "rec", "library.tsv"))
    writeTsv(data.frame(role = c("open", "private"), sha256 = c(strrep("e", 64L), strrep("f", 64L)),
                        bytes = c("20", "31")), file.path(root, "record", "rec", "inputs.tsv"))
    run <- file.path(root, "runs", "life")
    writeTsv(cellsFixture(), file.path(run, "cells.tsv"))
    writeTsv(data.frame(unit = sprintf("u%02d", 1:12), metric = "mae", blinded = "TRUE"),
             file.path(run, "metrics.tsv"))
    writeJson(list(phase = "lifecycle", blinded = TRUE, run = list(runner = runner()),
                   code = list(environment_check = list(ok = TRUE, extras = "none")),
                   scoring = list(kernel_gates = list(
                       kern = list(passed = TRUE, units = list("u01", "u04", "u07")),
                       kernbad = list(passed = FALSE, units = list())))),
              file.path(run, "provenance.json"))
    writeLines(sprintf("%s  %s/da.tsv  rows=20", probeHashes, names(probeHashes)),
               file.path(run, "tables.sha256"))
    n2 <- file.path(root, "readiness-n2")
    writeTsv(data.frame(
        step = c("lifecycle_ok", "lifecycle_badhash", "check"), exit = c("0", "3", "0"),
        line = c("[msrval] phase=lifecycle status=completed",
                 "[msrval] phase=lifecycle status=refused class=val_input_hash_mismatch",
                 "[msrval] phase=check status=completed"),
        sentinel_in_console = "0", run_written = c("TRUE", "FALSE", "NA")), file.path(n2, "status.tsv"))
    writeTsv(data.frame(where = c("child_logs", "chunk_logs"), hits = c("5", "12")),
             file.path(n2, "sentinel.tsv"))
    writeTsv(data.frame(cell = names(probeHashes), sha256 = unname(probeHashes)),
             file.path(n2, "recomputed.tsv"))
    invisible(root)
}

edit <- function(root, rel, f) {
    p <- file.path(root, rel)
    if (grepl("\\.json$", p)) {
        x <- jsonlite::read_json(p, simplifyVector = FALSE)
        writeJson(f(x), p)
    } else {
        x <- utils::read.delim(p, colClasses = "character", na.strings = character(), quote = "")
        writeTsv(f(x), p)
    }
}
MUTATIONS <- list(
    `R-01` = function(r) edit(r, "record/rec/provenance.json", function(x) { x$status <- "failed"; x }),
    `R-02` = function(r) edit(r, "record/rec/provenance.json", function(x) { x$run$runner$image_version <- ""; x }),
    `R-03` = function(r) edit(r, "record/rec/library.tsv", function(x) x[1:3, ]),
    `R-04` = function(r) edit(r, "record/rec/inputs.tsv", function(x) { x$sha256[[1L]] <- "abc"; x }),
    `N2-01` = function(r) edit(r, "readiness-n2/status.tsv", function(x) { x$exit[x$step == "lifecycle_ok"] <- "1"; x }),
    `N2-02` = function(r) writeLines(paste("leak", SENTINEL), file.path(r, "runs", "life", "note.txt")),
    `N2-03` = function(r) edit(r, "readiness-n2/status.tsv", function(x) { x$sentinel_in_console[x$step == "lifecycle_ok"] <- "2"; x }),
    `N2-04` = function(r) edit(r, "readiness-n2/sentinel.tsv", function(x) { x$hits <- "0"; x }),
    `N2-05` = function(r) edit(r, "runs/life/cells.tsv", function(x) { x$exit[x$unit == "u02" & x$arm == "faulty"] <- "completed"; x }),
    `N2-06` = function(r) edit(r, "runs/life/cells.tsv", function(x) { x$seconds[x$unit == "u05" & x$arm == "faulty"] <- "3"; x }),
    `N2-07` = function(r) edit(r, "runs/life/cells.tsv", function(x) { x$exit[x$unit == "u08" & x$arm == "faulty"] <- "refused"; x }),
    `N2-08` = function(r) edit(r, "runs/life/metrics.tsv", function(x) { x$blinded[[1L]] <- "FALSE"; x }),
    `N2-09` = function(r) edit(r, "runs/life/provenance.json", function(x) { x$scoring$kernel_gates$kern$passed <- FALSE; x }),
    `N2-10` = function(r) edit(r, "runs/life/cells.tsv", function(x) { x$class[x$unit == "u03" & x$arm == "kernbad"] <- "other"; x }),
    `N2-11` = function(r) edit(r, "readiness-n2/status.tsv", function(x) { x$exit[x$step == "lifecycle_badhash"] <- "0"; x }),
    `N2-12` = function(r) edit(r, "readiness-n2/status.tsv", function(x) { x$exit[x$step == "check"] <- "1"; x }),
    `N2-13` = function(r) writeLines(sub(strrep("a", 64L), strrep("9", 64L), readLines(file.path(r, "runs", "life", "tables.sha256"))),
                                     file.path(r, "runs", "life", "tables.sha256")),
    `N2-14` = function(r) edit(r, "readiness-n2/recomputed.tsv", function(x) { x$sha256[x$cell == "u10@ref"] <- strrep("9", 64L); x }),
    `N2-15` = function(r) edit(r, "runs/life/provenance.json", function(x) { x$code$environment_check$ok <- FALSE; x }),
    `N2-16` = function(r) edit(r, "runs/life/provenance.json", function(x) { x$run$runner$cpu_model <- ""; x })
)

ids <- vapply(ASSERTIONS, function(a) a$id, character(1))
stopifnot(setequal(names(MUTATIONS), ids))
base <- file.path(out_dir, "fixtures")
rows <- list()
record <- function(case, expect, res) {
    failed <- res$id[res$result == "FAIL"]
    ok <- switch(expect,
                 all_fail = length(failed) == nrow(res),
                 all_pass = length(failed) == 0L,
                 identical(failed, expect))
    rows[[length(rows) + 1L]] <<- data.frame(
        case = case, required = if (expect %in% c("all_fail", "all_pass")) expect else paste("only", expect, "fails"),
        failed = paste(failed, collapse = ","), n_failed = length(failed), n_assertions = nrow(res),
        as_required = ok, stringsAsFactors = FALSE)
}
none <- file.path(base, "none")
dir.create(none, recursive = TRUE, showWarnings = FALSE)
record("none", "all_fail", readinessAssertions(none))
correct <- file.path(base, "correct")
correctFixture(correct)
record("correct", "all_pass", readinessAssertions(correct))
for (id in ids) {
    root <- file.path(base, paste0("mutated-", id))
    correctFixture(root)
    MUTATIONS[[id]](root)
    record(paste0("mutated-", id), id, readinessAssertions(root))
}
tab <- do.call(rbind, rows)
utils::write.table(tab, file.path(out_dir, "n2a.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
unlink(base, recursive = TRUE)
for (i in seq_len(nrow(tab))) {
    cat(sprintf("N2A %s required=%s failed=%s as_required=%s\n", tab$case[[i]], tab$required[[i]],
                tab$failed[[i]], tab$as_required[[i]]))
}
quit(status = if (all(tab$as_required)) 0L else 1L)
