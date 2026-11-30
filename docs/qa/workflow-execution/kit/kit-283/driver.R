# KIT-283 step one: the run orchestrator (one series per run-tests script). Every input store is built by
# gen-store.R in its own process; every measured run gets a FRESH copy of its store and its own R process
# (measure.R) in its own cgroup scope (run-scoped.sh); this process only copies, starts, collects and tabulates.
# Usage: Rscript docs/qa/workflow-execution/kit/kit-283/driver.R series=<m0|m1-sizes|m1-depth|m1-filter|m2-s6> out=<dir>
# Results: <out>/results.tsv (one row per measured run, rewritten after every run), <out>/runs/*.json,
# <out>/stores.tsv (generation seconds per store), <out>/checks.txt (M0 planted checks), <out>/env.txt.
source("docs/qa/workflow-execution/kit/kit-283/common.R")
KIT283_SCRIPTS <- c(gen = file.path(KIT283_DIR, "gen-store.R"), measure = file.path(KIT283_DIR, "measure.R"),
    wrapper = file.path(KIT283_DIR, "run-scoped.sh"))
ROUTES <- c(reference = "legacy", native = "P14")

# Store catalogue: samples x proteins x 8 rows per protein and sample (4 peptides x 2 forms). Row counts are exact.
STORES <- data.frame(
    id = c("S1", "S2", "S3", "S4", "S5", "O2", "D1", "D3", "D4", "D5", "D4p", "E2", "W3", "F1", "F3", "F5", "S6"),
    samples = c(8, 12, 12, 12, 300, 300, 12, 12, 12, 12, 12, 200, 12, 8, 12, 300, 300),
    proteins = c(140, 2400, 4729, 10000, 2436, 2436, 2500, 20000, 31250, 50000, 31250, 600, 20000, 140, 4729, 2436, 10000),
    order = c("run", "run", "run", "run", "run", "protein", "run", "run", "run", "run", "protein", "run", "run",
        "run", "run", "run", "run"),
    style = c(rep("plain", 12), "diann", rep("plain", 4)),
    stage = c(rep("input", 13), "rolled", "rolled", "rolled", "input"),
    stringsAsFactors = FALSE)
# S4 is also D2 (12 x 80,000) and E1 (12 runs of 80,000): one store serves the three rows.

stamp <- function(...) cat(format(Sys.time(), "%H:%M:%S"), sprintf(...), "\n", sep = " ")
rscript <- file.path(R.home("bin"), "Rscript")

series <- function(name) {
    rows <- function(store, op, reps, route = NULL, label = name) {
        grid <- expand.grid(rep = seq_len(reps), route = route, stringsAsFactors = FALSE)
        data.frame(series = label, store = store, op = op, rep = grid$rep, route = grid$route, stringsAsFactors = FALSE)
    }
    r <- function(store, reps) rows(store, "rollup", reps, names(ROUTES))
    f <- function(store, reps) rows(store, "filter", reps, c("legacy", "physical"))
    switch(name,
        "m0" = rbind(r("S1", 2), r("S2", 2), f("F1", 1)),
        "m1-sizes" = rbind(r("S1", 2), r("S2", 2), r("S3", 3), r("S4", 2), r("S5", 3), r("O2", 2), r("E2", 2)),
        "m1-depth" = rbind(r("D1", 2), r("S4", 2), r("D3", 2), r("D4", 2), r("D4p", 2), r("D5", 2), r("W3", 2)),
        "m1-filter" = rbind(f("F3", 3), f("F5", 3)),
        "m2-s6" = r("S6", 1),
        stop("unknown series"))
}

# Counterbalanced order inside one pair: odd repetitions reference first, even repetitions native first
# (three repetitions give R N | N R | R N, the audit's six slots).
orderRows <- function(plan) {
    first <- plan$route == ifelse(plan$op == "rollup", "reference", "legacy")
    plan$slot <- ifelse(xor(first, plan$rep %% 2L == 0L), 1L, 2L)
    plan[order(match(plan$store, unique(plan$store)), plan$rep, plan$slot), ]
}

buildStore <- function(spec, work) {
    out <- file.path(work, spec$id)
    if (dir.exists(out)) return(out)
    started <- proc.time()[["elapsed"]]
    log <- paste0(out, ".gen.log")
    status <- system2(rscript, c("--vanilla", KIT283_SCRIPTS[["gen"]], paste0("out=", out), paste0("samples=", spec$samples),
        paste0("proteins=", spec$proteins), paste0("order=", spec$order), paste0("style=", spec$style),
        paste0("stage=", spec$stage)), stdout = log, stderr = log)
    seconds <- proc.time()[["elapsed"]] - started
    cat(utils::tail(readLines(log, warn = FALSE), 3L), sep = "\n")
    stamp("store %s: exit %s in %.0fs", spec$id, status, seconds)
    attr(out, "status") <- status
    attr(out, "seconds") <- seconds
    out
}

measureOne <- function(row, source_store, out_dir, work, scope) {
    id <- sprintf("%s_%s_%s_%s%d", row$series, row$store, row$op, row$route, row$rep)
    copy <- file.path(work, paste0("run-", id))
    json <- file.path(out_dir, "runs", paste0(id, ".json"))
    log <- file.path(out_dir, "runs", paste0(id, ".log"))
    unlink(copy, recursive = TRUE)
    status <- system2("cp", c("-a", "--reflink=auto", shQuote(source_store), shQuote(copy)))
    stopifnot(identical(status, 0L), dir.exists(copy))
    args <- c(KIT283_SCRIPTS[["measure"]], paste0("op=", row$op), paste0("store=", copy), paste0("out=", json),
        if (row$op == "rollup") paste0("backend=", ROUTES[[row$route]]) else paste0("mode=", row$route))
    started <- proc.time()[["elapsed"]]
    status <- system2("bash", c(KIT283_SCRIPTS[["wrapper"]], rscript, "--vanilla", args), stdout = log, stderr = log,
        env = paste0("KIT283_SCOPE=", scope))
    wall <- proc.time()[["elapsed"]] - started
    unlink(copy, recursive = TRUE)
    cat(grep("^(measure|baseline|events|condition)", readLines(log, warn = FALSE), value = TRUE), sep = "\n")
    result <- if (file.exists(json)) jsonlite::read_json(json, simplifyVector = TRUE) else NULL
    list(id = id, row = row, exit = status, wall = wall, result = result)
}

cell <- function(x) if (is.null(x) || !length(x)) NA else x[[1L]]

tabulateRuns <- function(done, gens, out_dir) {
    lines <- lapply(done, function(d) {
        m <- d$result
        g <- gens[[d$row$store]]
        data.frame(id = d$id, series = d$row$series, store = d$row$store, op = d$row$op, route = d$row$route,
            rep = d$row$rep, exit = d$exit, status = cell(m$status), peak_kind = cell(m$peak_kind),
            condition_class = cell(m$condition$class), condition_message = cell(m$condition$message),
            rows_in = cell(g$rows), samples = cell(g$samples), rows_per_sample_max = cell(g$rows_per_sample_max),
            bytes_per_row = cell(g$bytes_per_row_largest_group), rows_out = cell(m$rows_out),
            seconds = cell(m$seconds), wall_seconds = round(d$wall, 1), overhead_seconds = round(d$wall - cell(m$seconds), 1),
            vmhwm_gib = cell(m$vmhwm_bytes) / GiB, baseline_vmrss_gib = cell(m$baseline_vmrss_bytes) / GiB,
            peak_above_baseline_gib = cell(m$peak_above_baseline_bytes) / GiB,
            end_rss_anon_gib = cell(m$end_of_run_rss_anon_bytes) / GiB, end_rss_file_gib = cell(m$end_of_run_rss_file_bytes) / GiB,
            r_heap_peak_above_baseline_gib = cell(m$r_heap_peak_above_baseline_mib) / 1024,
            cgroup_memory_peak_gib = cell(m$cgroup_memory_peak_bytes) / GiB, cgroup_reason = cell(m$cgroup_reason),
            events = paste(m$events, collapse = " "), pages = cell(m$pages),
            page_hash_sha256 = if (is.null(m$page_hashes)) NA else digest::digest(m$page_hashes, algo = "sha256"),
            summary_sha256 = cell(m$summary_sha256), stringsAsFactors = FALSE)
    })
    table <- do.call(rbind, lines)
    table$status[is.na(table$status)] <- "no_result"
    # Identity: within (store, op, rep), the two routes' page hashes must be equal; across repetitions too.
    key <- paste(table$store, table$op)
    table$identical_to_partner <- vapply(seq_len(nrow(table)), function(i) {
        same <- table[key == key[i] & table$rep == table$rep[i] & table$route != table$route[i], ]
        if (!nrow(same) || is.na(table$page_hash_sha256[i]) || is.na(same$page_hash_sha256[1L])) NA else
            identical(table$page_hash_sha256[i], same$page_hash_sha256[1L])
    }, logical(1))
    utils::write.table(table, file.path(out_dir, "results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    table
}

hostFacts <- function(out_dir) {
    text <- c(paste("date", format(Sys.time(), tz = "UTC", usetz = TRUE)), paste("R", R.version.string),
        paste("kernel", Sys.info()[["release"]]), paste("machine", Sys.info()[["machine"]]),
        paste("nproc", parallel::detectCores()), grep("^(MemTotal|MemAvailable|SwapTotal):", readLines("/proc/meminfo"), value = TRUE),
        grep("^model name", readLines("/proc/cpuinfo"), value = TRUE)[1L],
        paste("MultiScholaR", as.character(utils::packageVersion("MultiScholaR"))),
        paste("arrow", as.character(utils::packageVersion("arrow"))), paste("duckdb", as.character(utils::packageVersion("duckdb"))),
        paste("fastduckdb", as.character(utils::packageVersion("fastduckdb"))),
        paste("blas", paste(La_library(), extSoftVersion()[["BLAS"]])),
        paste("disk free (work, GiB)", system2("df", c("-BG", "--output=avail", shQuote(Sys.getenv("RUNNER_TEMP", tempdir()))), stdout = TRUE)[2L]),
        paste("git", system2("git", c("rev-parse", "HEAD"), stdout = TRUE)))
    native <- tryCatch({ asNamespace("MultiScholaR")$diaRollupNativeInfo(); "native rollup: available" },
        error = function(e) paste("native rollup: REFUSED", conditionMessage(e)))
    writeLines(c(text, native), file.path(out_dir, "env.txt"))
    cat(text, native, sep = "\n")
}

scopeProbe <- function() {
    probe <- system2("bash", c(KIT283_SCRIPTS[["wrapper"]], "bash", "-c",
        shQuote("cat /sys/fs/cgroup/$(sed -n 's/^0:://p' /proc/self/cgroup)/memory.peak")),
        stdout = TRUE, stderr = TRUE, env = "KIT283_SCOPE=1")
    ok <- is.null(attr(probe, "status")) && length(probe) >= 1L && grepl("^[0-9]+$", utils::tail(probe, 1L))
    stamp("cgroup scope probe: %s (%s)", if (ok) "per-run scope works" else "NOT available, runs are plain",
        paste(utils::tail(probe, 2L), collapse = " | "))
    if (ok) "1" else "0"
}

# --- M0's planted checks (4.3): the instrument is proved before any long run ---
planted <- function(out_dir, work, scope, table, done) {
    runPlant <- function(op, extra = character(), store = NULL) {
        json <- file.path(out_dir, "runs", paste0("plant_", op, paste(extra, collapse = "_"), ".json"))
        log <- sub("json$", "log", json)
        if (!is.null(store)) {
            copy <- file.path(work, paste0("plant-", basename(json)))
            stopifnot(identical(system2("cp", c("-a", "--reflink=auto", shQuote(store), shQuote(copy))), 0L))
            on.exit(unlink(copy, recursive = TRUE), add = TRUE)
            store <- copy
        }
        system2("bash", c(KIT283_SCRIPTS[["wrapper"]], rscript, "--vanilla", KIT283_SCRIPTS[["measure"]], paste0("op=", op),
            paste0("out=", json), extra, if (!is.null(store)) paste0("store=", store)), stdout = log, stderr = log,
            env = paste0("KIT283_SCOPE=", scope))
        cat(grep("^(measure|baseline|condition)", readLines(log, warn = FALSE), value = TRUE), sep = "\n")
        if (file.exists(json)) jsonlite::read_json(json, simplifyVector = TRUE) else NULL
    }
    verdict <- character()
    say <- function(...) { line <- sprintf(...); verdict <<- c(verdict, line); cat(line, "\n") }
    heap <- runPlant("plant_heap")
    extern <- runPlant("plant_extern")
    if (!is.null(heap)) say("CHECK a  (1 GiB in R's heap): planted 1.000 GiB; VmHWM above baseline %.3f GiB, R heap peak +%.0f MiB, cgroup memory.peak %.3f GiB (%s): %s",
        heap$peak_above_baseline_bytes / GiB, heap$r_heap_peak_above_baseline_mib, heap$cgroup_memory_peak_bytes / GiB, heap$cgroup_reason,
        if (heap$peak_above_baseline_bytes / GiB > 0.9 && heap$r_heap_peak_above_baseline_mib > 900) "PASS" else "FAIL")
    if (!is.null(extern)) say("CHECK a' (1 GiB in DuckDB, outside R's heap): planted 1.000 GiB; VmHWM above baseline %.3f GiB, R heap peak +%.0f MiB, cgroup memory.peak %.3f GiB (%s): %s",
        extern$peak_above_baseline_bytes / GiB, extern$r_heap_peak_above_baseline_mib, extern$cgroup_memory_peak_bytes / GiB, extern$cgroup_reason,
        if (extern$peak_above_baseline_bytes / GiB > 0.9 && extern$r_heap_peak_above_baseline_mib < 100) "PASS" else "FAIL")
    s1 <- file.path(work, "S1")
    refusal <- runPlant("rollup", c("backend=P14", "plant=refusal"), s1)
    failure <- runPlant("rollup", c("backend=legacy", "plant=failure"), s1)
    if (!is.null(refusal)) say("CHECK c  (planted refusal recorded as refused, with a peak labelled before refusal): status=%s peak_kind=%s class=%s: %s",
        refusal$status, refusal$peak_kind, refusal$condition$class, if (identical(refusal$status, "refused") && identical(refusal$peak_kind, "before_refused")) "PASS" else "FAIL")
    if (!is.null(failure)) say("CHECK c' (planted failure recorded as failed, not as refused): status=%s class=%s: %s",
        failure$status, failure$condition$class, if (identical(failure$status, "failed")) "PASS" else "FAIL")
    # (b): alter one page hash of a reference output; the comparison must report a difference.
    ref <- Filter(function(d) d$row$store == "S1" && d$row$op == "rollup" && d$row$route == "reference" && d$row$rep == 1L, done)
    nat <- Filter(function(d) d$row$store == "S1" && d$row$op == "rollup" && d$row$route == "native" && d$row$rep == 1L, done)
    if (length(ref) && length(nat) && !is.null(ref[[1L]]$result$page_hashes)) {
        a <- ref[[1L]]$result$page_hashes
        b <- nat[[1L]]$result$page_hashes
        altered <- a
        substr(altered[[1L]], 1L, 1L) <- if (substr(altered[[1L]], 1L, 1L) == "0") "1" else "0"
        say("CHECK b  (identity comparison must fail on an altered page hash): untouched equal=%s, altered equal=%s: %s",
            identical(a, b), identical(altered, b), if (identical(a, b) && !identical(altered, b)) "PASS" else "FAIL")
    } else say("CHECK b: FAIL (S1 reference and native outputs missing)")
    # (d) the pair at S1 and S2 is identical; (e) no generation in the measuring process.
    pairs <- table[table$op == "rollup" & table$store %in% c("S1", "S2"), ]
    say("CHECK d  (pair identical at S1 and S2): %d of %d runs equal to their partner: %s", sum(pairs$identical_to_partner %in% TRUE), nrow(pairs),
        if (all(pairs$identical_to_partner %in% TRUE)) "PASS" else "FAIL")
    before <- vapply(done, function(d) cell(d$result$baseline_vmhwm_before_reset_bytes) / GiB, numeric(1))
    say("CHECK e  (VmHWM right after baseline, GiB; package load and store open only, no generation): min %.3f max %.3f over %d runs: %s",
        min(before, na.rm = TRUE), max(before, na.rm = TRUE), length(before), if (max(before, na.rm = TRUE) < 2) "PASS" else "FAIL")
    say("CGROUP: memory.peak per run: %s", paste(unique(table$cgroup_reason), collapse = " / "))
    writeLines(verdict, file.path(out_dir, "checks.txt"))
}

main <- function() {
    a <- kitArgs()
    name <- a[["series"]]
    out_dir <- a[["out"]]
    dir.create(file.path(out_dir, "runs"), recursive = TRUE)
    work <- file.path(Sys.getenv("RUNNER_TEMP", tempdir()), paste0("kit283-", name))
    dir.create(work, recursive = TRUE, showWarnings = FALSE)
    hostFacts(out_dir)
    scope <- scopeProbe()
    plan <- orderRows(series(name))
    needed <- unique(plan$store)
    gens <- list()
    store_log <- data.frame()
    done <- list()
    table <- NULL
    for (id in needed) {
        spec <- STORES[STORES$id == id, ]
        stopifnot(nrow(spec) == 1L)
        # Disk: only the stores of one series are kept; a run's copy is deleted after the run.
        path <- buildStore(spec, work)
        gens[[id]] <- if (file.exists(paste0(path, ".gen.json"))) jsonlite::read_json(paste0(path, ".gen.json"), simplifyVector = TRUE) else list()
        store_log <- rbind(store_log, data.frame(store = id, exit = attr(path, "status") %||% 0L, seconds = attr(path, "seconds") %||% NA,
            rows = gens[[id]]$rows %||% NA, rows_after_rollup = gens[[id]]$rows_after_rollup %||% NA, input_sha256 = gens[[id]]$input_sha256 %||% NA))
        utils::write.table(store_log, file.path(out_dir, "stores.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    }
    for (i in seq_len(nrow(plan))) {
        row <- plan[i, ]
        source_store <- file.path(work, row$store)
        if (!dir.exists(source_store)) { stamp("skip %s: store missing (generation failed; recorded in stores.tsv)", row$store); next }
        stamp("run %d of %d: %s %s %s rep %d", i, nrow(plan), row$store, row$op, row$route, row$rep)
        done[[length(done) + 1L]] <- measureOne(row, source_store, out_dir, work, scope)
        table <- tabulateRuns(done, gens, out_dir)
    }
    if (name == "m0") planted(out_dir, work, scope, table, done)
    stamp("series %s finished: %d runs; status counts: %s", name, length(done),
        paste(names(table(table$status, useNA = "ifany")), table(table$status, useNA = "ifany"), collapse = ", "))
}
`%||%` <- function(x, y) if (is.null(x) || !length(x) || is.na(x)) y else x
main()
