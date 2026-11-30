# KIT-285 step 8: the Windows memory measurement of the native precursor rollup and the sample filter's physical mode, one step per
# fresh R process, results printed as "K285M ..." lines (nothing is uploaded). Usage (from the package root, with the bundle's R):
#   Rscript --vanilla packaging/verify/k285-memory/driver.R work=<short folder> [series=all|instrument]
# 1. The instrument is proved first (its lifecycle): a planted 1 GiB in R's heap must be seen by the peak working set and by gc();
#    a planted 1 GiB in a DuckDB table outside R's heap must be seen by the peak working set and NOT by gc(). A failed check stops the run.
# 2. The stores (the KIT-283 catalogue: S1, S3, S5, D4, D5 for the rollup; F3, F5 rolled for the filter) are generated in separate processes.
# 3. Each run copies its store afresh and measures in its own R process. No generation runs in a measuring process.
source("packaging/verify/k285-memory/common.R")
STORES <- do.call(rbind, lapply(list(
    list("S1", 8, 140, 4, "run", "input"), list("S3", 12, 4729, 4, "run", "input"), list("S5", 300, 2436, 4, "run", "input"),
    list("D4", 12, 5000, 25, "run", "input"), list("D5", 12, 5000, 40, "run", "input"),
    list("F3", 12, 4729, 4, "run", "rolled"), list("F5", 300, 2436, 4, "run", "rolled")),
    function(x) data.frame(id = x[[1L]], samples = x[[2L]], proteins = x[[3L]], peptides = x[[4L]], order = x[[5L]], stage = x[[6L]],
        stringsAsFactors = FALSE)))
PLAN <- data.frame(store = c("S1", "S3", "S5", "D4", "D5", "F3", "F5"), op = c(rep("rollup", 5L), "filter", "filter"),
    reps = c(2L, 3L, 3L, 3L, 3L, 3L, 3L), stringsAsFactors = FALSE)
rscript <- file.path(R.home("bin"), "Rscript.exe")
say <- function(...) cat("K285M ", sprintf(...), "\n", sep = "")
run_r <- function(args, log) {
    result <- processx::run(rscript, c("--vanilla", args), error_on_status = FALSE, stdout = log, stderr = "2>&1")
    result$status
}
read_lines <- function(log) if (file.exists(log)) readLines(log, warn = FALSE) else character()
show <- function(log, pattern) cat(grep(pattern, read_lines(log), value = TRUE), sep = "\n")

instrument <- function(work) {
    one <- function(op) {
        json <- file.path(work, paste0("plant_", op, ".json"))
        log <- sub("json$", "log", json)
        run_r(c(file.path(KIT285_DIR, "measure.R"), paste0("op=", op), paste0("out=", json)), log)
        show(log, "^(measure|baseline)")
        if (file.exists(json)) jsonlite::read_json(json, simplifyVector = TRUE) else NULL
    }
    heap <- one("plant_heap")
    extern <- one("plant_extern")
    verdicts <- character()
    if (!is.null(heap)) verdicts <- c(verdicts, sprintf("CHECK a  (1 GiB in R's heap): peak_wset above baseline %.3f GiB, R heap peak +%.0f MiB: %s",
        heap$peak_wset_above_baseline_bytes / GiB, heap$r_heap_peak_above_baseline_mib,
        if (heap$peak_wset_above_baseline_bytes / GiB > 0.9 && heap$r_heap_peak_above_baseline_mib > 900) "PASS" else "FAIL"))
    else verdicts <- c(verdicts, "CHECK a: FAIL (no record)")
    if (!is.null(extern)) verdicts <- c(verdicts, sprintf("CHECK a' (1 GiB in DuckDB, outside R's heap): peak_wset above baseline %.3f GiB, R heap peak +%.0f MiB: %s",
        extern$peak_wset_above_baseline_bytes / GiB, extern$r_heap_peak_above_baseline_mib,
        if (extern$peak_wset_above_baseline_bytes / GiB > 0.9 && extern$r_heap_peak_above_baseline_mib < 100) "PASS" else "FAIL"))
    else verdicts <- c(verdicts, "CHECK a': FAIL (no record)")
    for (v in verdicts) say("%s", v)
    all(grepl("PASS$", verdicts))
}

main <- function() {
    a <- kitArgs()
    work <- a[["work"]]
    series <- if ("series" %in% names(a)) a[["series"]] else "all"
    dir.create(work, recursive = TRUE, showWarnings = FALSE)
    ns <- asNamespace("MultiScholaR")
    for (f in c("diaRollupNativeInfo", "workflowFastWriterInfo")) tryCatch(get(f, ns)(), error = function(e)
        stop(sprintf("INSTRUMENT FAILURE (environment gate): %s() refused: %s", f, conditionMessage(e)), call. = FALSE))
    memory <- tryCatch(ps::ps_system_memory(), error = function(e) NULL)
    say("host: %s; R %s; cores %d; physical memory %s GiB; MultiScholaR %s; fastduckdb %s (%s); duckdb %s; work folder %s",
        Sys.getenv("PROCESSOR_IDENTIFIER"), R.version.string, parallel::detectCores(),
        if (is.null(memory)) "NA" else sprintf("%.1f", memory[["total"]] / GiB), as.character(utils::packageVersion("MultiScholaR")),
        as.character(utils::packageVersion("fastduckdb")), utils::packageDescription("fastduckdb")$RemoteSha %||% "?",
        as.character(utils::packageVersion("duckdb")), work)
    if (!instrument(work)) stop("INSTRUMENT FAILURE: the planted memory checks did not pass; no measurement was taken", call. = FALSE)
    if (identical(series, "instrument")) return(invisible())
    rows <- list()
    for (i in seq_len(nrow(PLAN))) {
        spec <- STORES[STORES$id == PLAN$store[[i]], ]
        out <- file.path(work, spec$id)
        log <- paste0(out, ".gen.log")
        started <- proc.time()[["elapsed"]]
        status <- run_r(c(file.path(KIT285_DIR, "gen-store.R"), paste0("out=", out), paste0("samples=", spec$samples),
            paste0("proteins=", spec$proteins), paste0("peptides=", spec$peptides), paste0("order=", spec$order),
            "style=plain", paste0("stage=", spec$stage)), log)
        show(log, "^gen-store")
        say("store %s: exit %s in %.0f s", spec$id, status, proc.time()[["elapsed"]] - started)
        if (!identical(status, 0L)) next
        for (rep in seq_len(PLAN$reps[[i]])) {
            copy <- file.path(work, paste0("run-", spec$id, "-", rep))
            unlink(copy, recursive = TRUE)
            parent <- file.path(work, paste0("copy-", spec$id, "-", rep))
            dir.create(parent)
            stopifnot(file.copy(out, parent, recursive = TRUE), file.rename(file.path(parent, spec$id), copy))
            unlink(parent, recursive = TRUE)
            json <- file.path(work, paste0("run-", spec$id, "-", rep, ".json"))
            log <- sub("json$", "log", json)
            op <- PLAN$op[[i]]
            wall <- proc.time()[["elapsed"]]
            status <- run_r(c(file.path(KIT285_DIR, "measure.R"), paste0("op=", op), paste0("store=", copy), paste0("out=", json),
                if (op == "rollup") "backend=P14" else "mode=physical"), log)
            wall <- proc.time()[["elapsed"]] - wall
            unlink(copy, recursive = TRUE)
            show(log, "^(measure|baseline|condition|page_hash)")
            m <- if (file.exists(json)) jsonlite::read_json(json, simplifyVector = TRUE) else NULL
            rows[[length(rows) + 1L]] <- data.frame(store = spec$id, op = op, rep = rep, exit = status,
                status = m$status %||% "no_result", seconds = m$seconds %||% NA, wall = round(wall, 1),
                peak_wset_gib = (m$peak_wset_above_baseline_bytes %||% NA) / GiB, peak_commit_gib = (m$peak_pagefile_above_baseline_bytes %||% NA) / GiB,
                hidden = m$peak_hidden %||% NA, page_hash = if (is.null(m$page_hashes)) NA_character_ else digest::digest(m$page_hashes, algo = "sha256"),
                stringsAsFactors = FALSE)
        }
        unlink(out, recursive = TRUE)
    }
    table <- do.call(rbind, rows)
    say("run table (peak above baseline in GiB: working set and commit; min and max over the repetitions)")
    for (key in unique(paste(table$store, table$op))) {
        t <- table[paste(table$store, table$op) == key, ]
        say("%s: runs %d, status %s, seconds %.1f-%.1f, peak_wset %.3f-%.3f, peak_commit %.3f-%.3f, hidden %s, page hashes identical across reps: %s",
            key, nrow(t), paste(unique(t$status), collapse = "/"), min(t$seconds), max(t$seconds), min(t$peak_wset_gib), max(t$peak_wset_gib),
            min(t$peak_commit_gib), max(t$peak_commit_gib), paste(unique(t$hidden), collapse = "/"), length(unique(t$page_hash)) == 1L)
    }
}
`%||%` <- function(x, y) if (is.null(x) || !length(x) || is.na(x)) y else x
main()
