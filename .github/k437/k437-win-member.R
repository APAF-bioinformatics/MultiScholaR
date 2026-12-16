# KIT-437 series W: one DIA journey member on Windows, in the packaged bundle's own R process and shipped environment (run through
# packaging/verify/windows-clean-run.ps1 -NoBundleArgument), the KIT-209 journey body unchanged except for the memory instrument
# (the Linux reads of /proc and the cgroup are replaced by ps::ps_memory_info(), KIT-285's counters; the build-commit file check is replaced by
# the bundle's recorded package commit). Results are printed as "K437W ..." lines only (nothing is uploaded; synthetic data).
# Usage (from the repository root): Rscript --vanilla .github/k437/k437-win-member.R member=<life|W2> work=<folder>
#   life = L5b (300-sample corpus, 120 s time limit), L5a (8 samples with the KIT-285 plants in the journey process), W1 (8 samples)
#   W2   = 300 samples, limit 10,800 s
GiB <- 1024^3
say <- function(...) cat("K437W ", sprintf(...), "\n", sep = "")
`%||%` <- function(a, b) if (is.null(a) || !length(a) || (length(a) == 1L && is.na(a))) b else a
args <- commandArgs(TRUE)
stopifnot(all(grepl("^[a-z_0-9]+=", args)))
args <- stats::setNames(sub("^[a-z_0-9]+=", "", args), sub("=.*$", "", args))
work <- args[["work"]]
dir.create(work, recursive = TRUE, showWarnings = FALSE)
repo <- normalizePath(".", mustWork = TRUE)
rscript <- file.path(R.home("bin"), "Rscript.exe")

memory <- tryCatch(ps::ps_system_memory(), error = function(e) NULL)
package_commit <- utils::packageDescription("MultiScholaR")$`Config/MultiScholaR/SourceCommit` %||% NA_character_
say("host: %s; cores %d; physical memory %s GiB; R %s; MultiScholaR %s, commit %s; fastduckdb %s; duckdb %s; bundle %s",
    Sys.getenv("PROCESSOR_IDENTIFIER"), parallel::detectCores(), if (is.null(memory)) "NA" else sprintf("%.1f", memory[["total"]] / GiB),
    R.version.string, as.character(utils::packageVersion("MultiScholaR")), package_commit,
    as.character(utils::packageVersion("fastduckdb")), as.character(utils::packageVersion("duckdb")), Sys.getenv("MSR_BUNDLE"))
lib <- dirname(normalizePath(find.package("MultiScholaR"), mustWork = TRUE))

# --- The journey script for Windows: the KIT-209 body, patched at fixed anchors (a missing or repeated anchor stops the run) -------------
patch_journey <- function(source_path, target_path) {
    lines <- readLines(source_path, warn = FALSE)
    replace_function <- function(lines, header, body) {
        start <- which(lines == header)
        if (length(start) != 1L) stop("INSTRUMENT FAILURE: anchor not found once: ", header)
        end <- start + which(lines[(start + 1L):length(lines)] == "}")[[1L]]
        c(lines[seq_len(start - 1L)], body, lines[(end + 1L):length(lines)])
    }
    lines <- replace_function(lines, "k209_status_mib <- function(field) {", c(
        "k209_proc <- function() {",
        "    m <- ps::ps_memory_info()",
        "    need <- c(\"wset\", \"peak_wset\", \"pagefile\", \"peak_pagefile\")",
        "    if (!all(need %in% names(m))) stop(\"INSTRUMENT FAILURE: ps_memory_info() lacks \", paste(setdiff(need, names(m)), collapse = \", \"))",
        "    stats::setNames(as.numeric(m[need]), need)",
        "}",
        "k209_status_mib <- function(field) {",
        "    m <- k209_proc()",
        "    round(switch(field, VmRSS = m[[\"wset\"]], VmHWM = m[[\"peak_wset\"]], NA_real_) / 1048576, 1)",
        "}",
        "k209_commit_mib <- function(which) round(k209_proc()[[if (identical(which, \"peak\")) \"peak_pagefile\" else \"pagefile\"]] / 1048576, 1)"))
    lines <- replace_function(lines, "k209_cgroup_procs <- function() {", "k209_cgroup_procs <- function() NA_integer_")
    text <- paste(lines, collapse = "\n")
    once <- function(text, from, to, all = FALSE) {
        n <- lengths(regmatches(text, gregexpr(from, text, fixed = TRUE)))
        if (n == 0L || (!all && n != 1L)) stop("INSTRUMENT FAILURE: anchor found ", n, " times: ", from)
        gsub(from, to, text, fixed = TRUE)
    }
    text <- once(text, "writeLines(\"5\", \"/proc/self/clear_refs\")", "invisible(NULL)", all = TRUE)
    text <- once(text, "identical(dirname(k209_loaded_from), normalizePath(k209_args$lib, mustWork = TRUE))",
        "identical(normalizePath(dirname(k209_loaded_from)), normalizePath(k209_args$lib, mustWork = TRUE))")
    text <- once(text, "k209_lib_commit <- trimws(readLines(file.path(k209_args$lib, \"k209-build-commit.txt\"), n = 1L))",
        "k209_lib_commit <- k209_args$commit")
    text <- once(text, "exit_vmrss_mib = k209_status_mib(\"VmRSS\"),",
        "exit_vmrss_mib = k209_status_mib(\"VmRSS\"), peak_commit_mib = k209_commit_mib(\"peak\"), commit_mib = k209_commit_mib(\"now\"),")
    text <- once(text, "vmhwm_after_reset_mib = k209_status_mib(\"VmHWM\"), load_s =",
        "vmhwm_after_reset_mib = k209_status_mib(\"VmHWM\"), peak_commit_mib = k209_commit_mib(\"peak\"), commit_mib = k209_commit_mib(\"now\"), load_s =")
    plants <- c(
        "if (isTRUE(k209_args$plants)) {",
        "    # KIT-285's plants in the journey process (1 GiB in R's heap; 1 GiB in a DuckDB table outside it), each read while held, against a",
        "    # baseline read before it. The peak counters cannot be reset, so the held working set is the gate (the peak is reported beside it).",
        "    k437_plant <- function(label, allocate, outside_heap) {",
        "        base_heap <- sum(gc(full = TRUE, reset = TRUE)[, 2L])",
        "        base <- k209_proc()",
        "        release <- allocate()",
        "        now <- k209_proc()",
        "        heap_peak <- sum(gc()[, 6L]) - base_heap",
        "        held <- (now[[\"wset\"]] - base[[\"wset\"]]) / 1024^3",
        "        verdict <- if (held > 0.9 && (if (outside_heap) heap_peak < 100 else heap_peak > 900)) \"PASS\" else \"FAIL\"",
        "        cat(sprintf(\"K437W plant %s: held working set above baseline %.3f GiB; peak working set above baseline %.3f GiB; R heap peak above baseline %.0f MiB; baseline working set %.3f GiB, peak %.3f GiB: %s\\n\",",
        "            label, held, (now[[\"peak_wset\"]] - base[[\"wset\"]]) / 1024^3, heap_peak, base[[\"wset\"]] / 1024^3, base[[\"peak_wset\"]] / 1024^3, verdict))",
        "        release()",
        "        invisible(gc(full = TRUE))",
        "    }",
        "    k437_plant(\"heap\", function() { x <- numeric(1024^3 / 8); x[seq(1L, length(x), by = 512L)] <- 1; function() invisible(x) }, FALSE)",
        "    k437_plant(\"duckdb\", function() {",
        "        con <- DBI::dbConnect(duckdb::duckdb())",
        "        DBI::dbExecute(con, \"CREATE TABLE planted AS SELECT random() AS x FROM range(134217728)\")",
        "        function() DBI::dbDisconnect(con, shutdown = TRUE)",
        "    }, TRUE)",
        "}",
        "")
    text <- once(text, "invisible(gc(full = TRUE))\nk209_g0 <- gc(full = TRUE, reset = TRUE)",
        paste0(paste(plants, collapse = "\n"), "invisible(gc(full = TRUE))\nk209_g0 <- gc(full = TRUE, reset = TRUE)"))
    writeLines(text, target_path)
}
journey_base <- file.path(repo, ".github/k437/k209-journey.R")
journey_win <- file.path(work, "k209-journey-win.R")
patch_journey(journey_base, journey_win)
say("journey script: base sha256 %s; Windows copy sha256 %s", digest::digest(file = journey_base, algo = "sha256"), digest::digest(file = journey_win, algo = "sha256"))

# --- Corpus generation (a separate R process; its memory is not the journey's) ---------------------------------------------------------
count_lines <- function(path) {
    con <- file(path, "r")
    on.exit(close(con))
    n <- 0
    repeat {
        chunk <- readLines(con, n = 1e6, warn = FALSE)
        if (!length(chunk)) break
        n <- n + length(chunk)
    }
    n
}
corpus <- function(key) {
    dir <- file.path(work, "corpus", key)
    if (dir.exists(dir)) return(dir)
    dir.create(dirname(dir), showWarnings = FALSE, recursive = TRUE)
    started <- proc.time()[["elapsed"]]
    result <- processx::run(rscript, c("--vanilla", file.path(repo, ".github/k437/k209-corpus.R"), key, dir, repo, file.path(work, "corpora.tsv")),
        error_on_status = FALSE, stdout = file.path(work, paste0("corpus-", key, ".log")), stderr = "2>&1")
    if (!identical(result$status, 0L)) {
        cat(utils::tail(readLines(file.path(work, paste0("corpus-", key, ".log")), warn = FALSE), 20L), sep = "\n")
        stop("INSTRUMENT FAILURE: corpus ", key, " failed (exit ", result$status, ")")
    }
    say("corpus %s: generated in %.0f s; report rows %.0f", key, proc.time()[["elapsed"]] - started, count_lines(file.path(dir, "report.tsv")) - 1)
    dir
}

# --- One member -------------------------------------------------------------------------------------------------------------------------
member <- function(id, key, unit, limit, plants = FALSE) {
    corpus_dir <- corpus(key)
    out <- file.path(work, id)
    run_dir <- file.path(work, paste0("run-", id))
    dir.create(file.path(run_dir, "tmp"), recursive = TRUE, showWarnings = FALSE)
    arg_file <- file.path(work, paste0(id, ".args.json"))
    jsonlite::write_json(list(id = id, unit = unit, route = "DIA", corpus = key, format = "diann", corpus_dir = corpus_dir,
        build = "C", commit = package_commit, lib = lib, rep = 1L, order = "C", inject = NULL, fingerprint = FALSE, work = file.path(run_dir, "work"),
        harness = file.path(repo, "tools/profiling/workflow_kit.R"), out = out, plants = plants), arg_file, auto_unbox = TRUE, null = "null")
    log <- paste0(out, ".log")
    started <- proc.time()[["elapsed"]]
    result <- processx::run(rscript, c("--vanilla", journey_win, arg_file), error_on_status = FALSE, timeout = limit, cleanup_tree = TRUE,
        stdout = log, stderr = "2>&1", env = c("current", TMPDIR = file.path(run_dir, "tmp")))
    wall <- proc.time()[["elapsed"]] - started
    record <- if (file.exists(paste0(out, ".json"))) jsonlite::read_json(paste0(out, ".json"), simplifyVector = FALSE) else NULL
    baseline <- if (file.exists(paste0(out, ".baseline.json"))) jsonlite::read_json(paste0(out, ".baseline.json"), simplifyVector = FALSE) else NULL
    marks <- if (!is.null(record)) record$marks else if (file.exists(paste0(out, ".marks.json"))) jsonlite::read_json(paste0(out, ".marks.json"), simplifyVector = FALSE)$marks else list()
    outcome <- if (!is.null(record) && identical(record$status, "completed")) "completed" else if (!is.null(record)) "error" else if (isTRUE(result$timeout)) "stopped: time limit" else
        if (!is.null(baseline)) sprintf("stopped: exit %s (after the baseline)", result$status) else sprintf("failed before the baseline (exit %s)", result$status)
    if (file.exists(log) && !identical(outcome, "completed")) for (line in utils::tail(readLines(log, warn = FALSE), 25L)) say("member %s log| %s", id, substr(line, 1L, 300L))
    if (file.exists(log)) for (line in grep("^K437W plant", readLines(log, warn = FALSE), value = TRUE)) cat(sprintf("K437W member %s %s\n", id, sub("^K437W ", "", line)))
    say("member %s: outcome %s; exit %s; process wall %.1f s; limit %d s; samples key %s", id, outcome, result$status, wall, limit, key)
    if (!is.null(baseline)) say("member %s baseline: wset %.1f MiB, peak_wset %.1f MiB, commit %.1f MiB, peak_commit %.1f MiB, heap %.1f MiB, load %.1f s", id,
        baseline$baseline$vmrss_mib, baseline$baseline$vmhwm_after_reset_mib, baseline$baseline$commit_mib %||% NA, baseline$baseline$peak_commit_mib %||% NA,
        baseline$baseline$heap_mib, baseline$baseline$load_s)
    running <- 0
    for (mark in marks) {
        running <- max(running, mark$vmhwm_mib)
        say("member %s step %02d %-28s %-9s state %s; peak_wset (running) %.1f MiB; wset at exit %.1f MiB; peak_commit (running) %.1f MiB; commit at exit %.1f MiB; heap max used %.1f MiB; %.2f s",
            id, mark$index, mark$step, mark$status, mark$state %||% "NA", mark$vmhwm_mib, mark$exit_vmrss_mib, mark$peak_commit_mib %||% NA, mark$commit_mib %||% NA,
            mark$heap_max_used_mib, mark$seconds)
    }
    if (!is.null(record)) say("member %s record: status %s; error step %s class %s; message %s; final wall %.1f s", id, record$status, record$error$step %||% "none",
        record$error$class %||% "none", gsub("[\r\n]+", " ", substr(record$error$message %||% "none", 1L, 200L)), record$final$wall_s)
    if (!is.null(baseline) && length(marks)) say("member %s peak_hidden: %s (running peak %.1f MiB against the load-time peak %.1f MiB)", id,
        running <= baseline$baseline$vmhwm_after_reset_mib, running, baseline$baseline$vmhwm_after_reset_mib)
    invisible(NULL)
}

what <- args[["member"]]
if (identical(what, "life")) {
    member("L5b", "full", "K300", 120L)
    unlink(file.path(work, "run-L5b"), recursive = TRUE)
    member("L5a", "screen", "K8", 1800L, plants = TRUE)
    member("W1", "screen", "K8", 1800L)
} else if (identical(what, "W2")) {
    member("W2", "full", "K300", 10800L)
} else stop("member must be life or W2")
