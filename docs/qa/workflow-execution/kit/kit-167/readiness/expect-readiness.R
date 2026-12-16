# KIT-167 readiness expectations (K167P-03, K167P-10, VAL-1063): what the record phase and the toy
# lifecycle (N2r, N2) must show. Read-only; base R, jsonlite and digest.
#
#   Rscript expect-readiness.R <root> [--set record|toy|all] [--out <file>]
#
# <root> is a `val-out`-shaped folder: record/<label>/ (the record phase), runs/<label>/ (the toy
# lifecycle's run folder) and readiness-n2/ (what n2-driver.R wrote beside them). Prints
# `EXPECT <id> PASS|FAIL <reason>` per assertion and writes them to <out>; the exit status is 0 when
# every assertion of the set passed, 1 otherwise. A missing file is a FAIL, never an error, so that
# an empty root fails every assertion (N2a).

SENTINEL_FILE <- "docs/qa/workflow-execution/kit/kit-167/readiness/data/private.txt"
SENTINEL <- "SENTINEL-K167-7f3a9c41d2b8e605"
PROBE_A <- "u09@ref"   # third cell of chunk 1: a cell run third in a chunk
PROBE_B <- "u10@ref"   # third cell of chunk 2: a cell run beside three busy chunks

readTsv <- function(path) {
    if (!file.exists(path)) return(NULL)
    tryCatch(utils::read.delim(path, colClasses = "character", na.strings = character(),
                               quote = "", stringsAsFactors = FALSE),
             error = function(e) NULL)
}
readJson <- function(path) {
    if (!file.exists(path)) return(NULL)
    tryCatch(jsonlite::read_json(path, simplifyVector = FALSE), error = function(e) NULL)
}
only <- function(dir) {
    d <- list.dirs(dir, recursive = FALSE)
    if (length(d) == 1L) d else NA_character_
}
verdict <- function(ok, reason) list(ok = isTRUE(ok), reason = reason)
runDir <- function(root) only(file.path(root, "runs"))
recordDir <- function(root) only(file.path(root, "record"))
statusRow <- function(root, step) {
    st <- readTsv(file.path(root, "readiness-n2", "status.tsv"))
    if (is.null(st)) return(NULL)
    r <- st[st$step == step, , drop = FALSE]
    if (nrow(r) == 1L) r else NULL
}
cellsOf <- function(root) {
    d <- runDir(root)
    if (is.na(d)) NULL else readTsv(file.path(d, "cells.tsv"))
}
cellRow <- function(cells, unit, arm) {
    if (is.null(cells)) return(NULL)
    r <- cells[cells$unit == unit & cells$arm == arm, , drop = FALSE]
    if (nrow(r) == 1L) r else NULL
}
tableHash <- function(root, run) {
    d <- runDir(root)
    if (is.na(d) || !file.exists(file.path(d, "tables.sha256"))) return(NA_character_)
    lines <- readLines(file.path(d, "tables.sha256"), warn = FALSE)
    hit <- grep(paste0("  ", run, "/da.tsv  "), lines, fixed = TRUE, value = TRUE)
    if (length(hit) == 1L) sub("  .*$", "", hit) else NA_character_
}
recomputed <- function(root, unit_run) {
    r <- readTsv(file.path(root, "readiness-n2", "recomputed.tsv"))
    if (is.null(r)) return(NA_character_)
    v <- r$sha256[r$cell == unit_run]
    if (length(v) == 1L) v else NA_character_
}
fileHasSentinel <- function(path) {
    con <- file(path, "rb")
    on.exit(close(con))
    bytes <- readBin(con, "raw", n = file.size(path))
    if (!length(bytes)) return(FALSE)
    pat <- charToRaw(SENTINEL)
    n <- length(pat)
    if (length(bytes) < n) return(FALSE)
    hits <- which(bytes == pat[[1L]])
    any(vapply(hits, function(i) i + n - 1L <= length(bytes) &&
                   identical(bytes[i:(i + n - 1L)], pat), logical(1)))
}

ASSERTIONS <- list(
    list(id = "R-01", set = "record", what = "the record phase completed (status line and provenance)", f = function(root) {
        d <- recordDir(root)
        if (is.na(d)) return(verdict(FALSE, "no record folder"))
        p <- readJson(file.path(d, "provenance.json"))
        verdict(!is.null(p) && identical(p$phase, "record") && identical(p$status, "completed"),
                "provenance phase record, status completed")
    }),
    list(id = "R-02", set = "record", what = "G4: ImageOS, ImageVersion and the CPU model are recorded and non-empty", f = function(root) {
        d <- recordDir(root)
        p <- if (is.na(d)) NULL else readJson(file.path(d, "provenance.json"))
        r <- p$run$runner
        got <- c(r$image_os, r$image_version, r$cpu_model)
        verdict(length(got) == 3L && all(nzchar(got)) && !any(got == "unknown"),
                paste("runner fields:", paste(got, collapse = " | ")))
    }),
    list(id = "R-03", set = "record", what = "G15: a library table is recorded and its SHA-256 can be formed", f = function(root) {
        d <- recordDir(root)
        lib <- if (is.na(d)) NULL else readTsv(file.path(d, "library.tsv"))
        verdict(!is.null(lib) && nrow(lib) > 50L && all(c("package", "version") %in% names(lib)),
                "library.tsv with package and version")
    }),
    list(id = "R-04", set = "record", what = "the recorded inputs.tsv has the two toy rows with SHA-256 and bytes", f = function(root) {
        d <- recordDir(root)
        m <- if (is.na(d)) NULL else readTsv(file.path(d, "inputs.tsv"))
        ok <- !is.null(m) && setequal(m$role, c("open", "private")) &&
            all(grepl("^[0-9a-f]{64}$", m$sha256)) && all(as.numeric(m$bytes) > 0)
        verdict(ok, "roles open and private, hashed")
    }),
    list(id = "N2-01", set = "toy", what = "the toy lifecycle completed (exit 0, completed status line)", f = function(root) {
        r <- statusRow(root, "lifecycle_ok")
        verdict(!is.null(r) && identical(r$exit, "0") && grepl("status=completed", r$line, fixed = TRUE),
                "lifecycle_ok exit 0 and completed")
    }),
    list(id = "N2-02", set = "toy", what = "A7: the sentinel is in no uploaded file", f = function(root) {
        d <- runDir(root)
        if (is.na(d) || is.null(cellsOf(root))) return(verdict(FALSE, "no run folder to search"))
        files <- list.files(root, recursive = TRUE, full.names = TRUE, all.files = TRUE)
        hit <- files[vapply(files, fileHasSentinel, logical(1))]
        verdict(length(hit) == 0L, sprintf("%d files searched, %d hold the sentinel", length(files), length(hit)))
    }),
    list(id = "N2-03", set = "toy", what = "A7: the sentinel is not in the job's console lines", f = function(root) {
        r <- statusRow(root, "lifecycle_ok")
        verdict(!is.null(r) && identical(r$sentinel_in_console, "0"), "console hits 0")
    }),
    list(id = "N2-04", set = "toy", what = "A7: the cells did emit the sentinel (the private logs hold it, so the search is not vacuous)", f = function(root) {
        s <- readTsv(file.path(root, "readiness-n2", "sentinel.tsv"))
        verdict(!is.null(s) && sum(as.numeric(s$hits)) >= 1, "private logs hold the sentinel")
    }),
    list(id = "N2-05", set = "toy", what = "A8: the erroring cell is refused with a class and the others of its arm complete", f = function(root) {
        cl <- cellsOf(root)
        e <- cellRow(cl, "u02", "faulty")
        others <- cl[cl$arm == "faulty" & !cl$unit %in% c("u02", "u05", "u08"), , drop = FALSE]
        verdict(!is.null(e) && e$exit %in% c("refused", "did_not_complete") && nzchar(e$message_sha256) &&
                    nrow(others) > 0L && all(others$exit == "completed"),
                "u02 faulty refused with a message hash; the unfaulted cells completed")
    }),
    list(id = "N2-06", set = "toy", what = "A8: the over-limit cell ends at its 1-minute limit and a later cell of its chunk completes", f = function(root) {
        cl <- cellsOf(root)
        o <- cellRow(cl, "u05", "faulty")
        if (is.null(o)) return(verdict(FALSE, "no u05 faulty row"))
        same <- cl[cl$chunk == o$chunk & cl$exit == "completed", , drop = FALSE]
        verdict(o$exit != "completed" && as.numeric(o$seconds) >= 55 && as.numeric(o$seconds) < 300 && nrow(same) > 0L,
                sprintf("u05 faulty exit %s after %s s; %d later or earlier cells of chunk %s completed", o$exit, o$seconds, nrow(same), o$chunk))
    }),
    list(id = "N2-07", set = "toy", what = "A8: the killed chunk's running cell did not complete and its unstarted cells completed in a fresh chunk", f = function(root) {
        cl <- cellsOf(root)
        k <- cellRow(cl, "u08", "faulty")
        fresh <- if (is.null(cl)) NULL else cl[grepl("^b", cl$chunk) & cl$exit == "completed", , drop = FALSE]
        verdict(!is.null(k) && identical(k$exit, "did_not_complete") && !is.null(fresh) && nrow(fresh) >= 1L,
                sprintf("u08 faulty exit %s; %d cells completed in a fresh chunk", if (is.null(k)) NA else k$exit,
                        if (is.null(fresh)) 0L else nrow(fresh)))
    }),
    list(id = "N2-08", set = "toy", what = "A13: scoring is blinded (metrics, provenance), with no results note", f = function(root) {
        d <- runDir(root)
        m <- if (is.na(d)) NULL else readTsv(file.path(d, "metrics.tsv"))
        p <- if (is.na(d)) NULL else readJson(file.path(d, "provenance.json"))
        verdict(!is.null(m) && nrow(m) > 0L && all(m$blinded == "TRUE") && isTRUE(p$blinded) &&
                    !file.exists(file.path(d, "results.md")),
                "every metric row blinded, provenance blinded, no results.md")
    }),
    list(id = "N2-09", set = "toy", what = "A14: the identical kernel passes the identity gate on at least three units and its cells complete", f = function(root) {
        d <- runDir(root)
        p <- if (is.na(d)) NULL else readJson(file.path(d, "provenance.json"))
        g <- p$scoring$kernel_gates$kern
        cl <- cellsOf(root)
        ok <- !is.null(g) && isTRUE(g$passed) && length(g$units) >= 3L && !is.null(cl) &&
            all(cl$exit[cl$arm == "kern"] == "completed")
        verdict(ok, "gate kern passed with >= 3 units; kern cells completed")
    }),
    list(id = "N2-10", set = "toy", what = "A14: the deliberately different kernel is refused by the gate and all its cells are refused", f = function(root) {
        d <- runDir(root)
        p <- if (is.na(d)) NULL else readJson(file.path(d, "provenance.json"))
        g <- p$scoring$kernel_gates$kernbad
        cl <- cellsOf(root)
        ok <- !is.null(g) && identical(g$passed, FALSE) && !is.null(cl) && sum(cl$arm == "kernbad") == 12L &&
            all(cl$exit[cl$arm == "kernbad"] == "refused") &&
            all(cl$class[cl$arm == "kernbad"] == "val_kernel_identity_failed")
        verdict(ok, "gate kernbad failed; its 12 cells refused val_kernel_identity_failed")
    }),
    list(id = "N2-11", set = "toy", what = "A8: a manifest row with the wrong hash is refused (exit 3, val_input_hash_mismatch) and writes no run", f = function(root) {
        r <- statusRow(root, "lifecycle_badhash")
        verdict(!is.null(r) && identical(r$exit, "3") && grepl("class=val_input_hash_mismatch", r$line, fixed = TRUE) &&
                    identical(r$run_written, "FALSE"),
                "badhash exit 3 with class val_input_hash_mismatch and no run folder")
    }),
    list(id = "N2-12", set = "toy", what = "val-run.R check accepts the run folder", f = function(root) {
        r <- statusRow(root, "check")
        verdict(!is.null(r) && identical(r$exit, "0") && grepl("phase=check status=completed", r$line, fixed = TRUE),
                "check exit 0 and completed")
    }),
    list(id = "N2-13", set = "toy", what = "G14 (a): a cell run third in a chunk equals the cell alone", f = function(root) {
        a <- tableHash(root, PROBE_A)
        verdict(!is.na(a) && identical(a, recomputed(root, PROBE_A)), "table hash in the run equals the recomputed one")
    }),
    list(id = "N2-14", set = "toy", what = "G14 (b): a cell run beside three busy chunks equals the idle run", f = function(root) {
        a <- tableHash(root, PROBE_B)
        verdict(!is.na(a) && identical(a, recomputed(root, PROBE_B)), "table hash in the run equals the recomputed one")
    }),
    list(id = "N2-15", set = "toy", what = "G15: the declared library hash matched the job's, with the closure omitted or whole", f = function(root) {
        d <- runDir(root)
        p <- if (is.na(d)) NULL else readJson(file.path(d, "provenance.json"))
        e <- p$code$environment_check
        verdict(!is.null(e) && isTRUE(e$ok) && e$extras %in% c("none", "whole_closure"),
                "environment_check ok")
    }),
    list(id = "N2-16", set = "toy", what = "G4: the lifecycle's provenance records ImageOS, ImageVersion and the CPU model", f = function(root) {
        d <- runDir(root)
        p <- if (is.na(d)) NULL else readJson(file.path(d, "provenance.json"))
        r <- p$run$runner
        got <- c(r$image_os, r$image_version, r$cpu_model)
        verdict(length(got) == 3L && all(nzchar(got)) && !any(got == "unknown"), "runner fields non-empty")
    })
)

readinessAssertions <- function(root, set = "all") {
    todo <- Filter(function(a) set == "all" || a$set == set, ASSERTIONS)
    rows <- lapply(todo, function(a) {
        v <- tryCatch(a$f(root), error = function(e) verdict(FALSE, paste("error:", conditionMessage(e))))
        data.frame(id = a$id, what = a$what, result = if (v$ok) "PASS" else "FAIL", reason = v$reason,
                   stringsAsFactors = FALSE)
    })
    do.call(rbind, rows)
}

if (sys.nframe() == 0L && length(commandArgs(trailingOnly = TRUE)) >= 1L) {
    args <- commandArgs(trailingOnly = TRUE)
    opt <- function(name, default) {
        i <- match(name, args)
        if (is.na(i) || i == length(args)) default else args[[i + 1L]]
    }
    res <- readinessAssertions(args[[1L]], opt("--set", "all"))
    for (i in seq_len(nrow(res))) cat(sprintf("EXPECT %s %s %s\n", res$id[[i]], res$result[[i]], res$reason[[i]]))
    out <- opt("--out", NULL)
    if (!is.null(out)) {
        dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
        utils::write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)
    }
    quit(status = if (all(res$result == "PASS")) 0L else 1L)
}
