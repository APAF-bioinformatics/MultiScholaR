# KIT-361 lifecycle gate (installed package; Linux through run-tests `scripts`, Windows through its own workflow).
# Usage: Rscript tools/kit361-gate/lifecycle.R [<bundle>] <out-dir>
#
# No STRING call and no real key: the "service" is a local listener that accepts connections and never answers, and the
# key is an invented sentinel. Nothing leaves the machine. Checks (one row each in <out-dir>/lifecycle.tsv):
#  L1  the real body in a real child, against the listener: a plain refusal (service unreachable), no sentinel in the
#      outcome, the task folder (child.log, result.rds decoded) or this script's own output;
#  L2  positive control of the scanner: a child that writes the sentinel to its console and into its result is found,
#      in child.log (raw) and in result.rds (decoded; the compressed bytes alone do not show it);
#  L3  parent death: a parent Rscript with a fresh temporary folder launches the real body (the child waits on the
#      listener); the parent is killed hard; the child is gone within 10 s; the whole folder tree and the parent's own
#      stdout and stderr hold no sentinel. Linux: SIGKILL. Windows: `taskkill /T /F`, and TerminateProcess of the parent
#      alone;
#  L4  positive control of the parent-death scan: the same harness with a parent whose child leaks the sentinel is found.

args <- commandArgs(TRUE)
# The last argument is the output folder (the Windows launcher passes the bundle folder first).
out <- if (length(args)) args[[length(args)]] else file.path(tempdir(), "kit361-lifecycle")
tools <- Sys.getenv("TEST_TOOLS")
if (nzchar(tools) && dir.exists(tools)) .libPaths(c(.libPaths(), tools))
Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out, winslash = "/")
ns <- asNamespace("MultiScholaR")
KEY <- "kit361-lifecycle-sentinel-not-a-real-key-Rt8k"
windows <- identical(.Platform$OS.type, "windows")
rscript <- file.path(R.home("bin"), if (windows) "Rscript.exe" else "Rscript")
rows <- list()
record <- function(check, ok, detail = "") {
    rows[[length(rows) + 1L]] <<- data.frame(check = check, platform = .Platform$OS.type, pass = isTRUE(ok),
        detail = paste(detail, collapse = " "), stringsAsFactors = FALSE)
    cat(sprintf("%s\t%s\t%s\n", if (isTRUE(ok)) "PASS" else "FAIL", check, paste(detail, collapse = " ")))
}
contains <- function(x) length(grepRaw(KEY, serialize(x, NULL), fixed = TRUE)) > 0L
scan <- function(root) {
    files <- list.files(root, recursive = TRUE, full.names = TRUE, all.files = TRUE)
    files <- files[file.exists(files) & !dir.exists(files)]
    hit <- vapply(files, function(path) {
        size <- file.info(path)$size
        if (!is.na(size) && size > 0 && length(grepRaw(KEY, readBin(path, "raw", size), fixed = TRUE))) return(TRUE)
        decoded <- if (grepl("\\.rds$", path)) tryCatch(readRDS(path), error = function(e) NULL)
        !is.null(decoded) && contains(decoded)
    }, logical(1))
    substring(files[hit], nchar(root) + 2L)
}
ranked <- data.frame(identifier = sprintf("P%05d", 1:12), value = seq(2, -2, length.out = 12), stringsAsFactors = FALSE)
waitUntil <- function(test, seconds, step = 0.2) {
    deadline <- Sys.time() + seconds
    while (!test() && Sys.time() < deadline) Sys.sleep(step)
    test()
}

# --- the listener: accepts connections (the kernel completes them) and never answers ---
writeLines(c("a <- commandArgs(TRUE)", "s <- serverSocket(as.integer(a[1L]))", "writeLines('ready', a[2L])", "Sys.sleep(3600)"),
    file.path(out, "listener.R"))
listener <- NULL
for (attempt in 1:5) {
    port <- sample(20000:60000, 1L)
    ready <- file.path(out, paste0("ready-", attempt))
    listener <- processx::process$new(rscript, c("--vanilla", file.path(out, "listener.R"), port, ready), cleanup = TRUE,
        cleanup_tree = TRUE, stdout = file.path(out, paste0("listener-", attempt, ".log")), stderr = "2>&1")
    if (waitUntil(function() file.exists(ready), 30)) break
    listener$kill()
    listener <- NULL
}
stopifnot(!is.null(listener))
host <- sprintf("https://127.0.0.1:%d", port)
cat("listener on", host, "\n")

# --- L1: the real body in a real child ---
task <- ns$backgroundTaskStart(ns$INTEGRATION_STRING_BACKGROUND_CODE, list(ranked = ranked, species = 9606L,
    options = ns$integrationStringOptions(host = host, timeout_seconds = 3, poll_interval_seconds = 1), api_key = KEY))
finished <- waitUntil(function() !task$is_alive(), 180)
outcome <- task$collect()
log_text <- tryCatch(paste(readLines(file.path(task$dir, "child.log"), warn = FALSE), collapse = "\n"), error = function(e) "")
record("L1 real body, real child: ends", finished && identical(outcome$status, "ok"),
    c(outcome$status, outcome$message, tail(strsplit(log_text, "\n")[[1L]], 3L)))
record("L1 real body: a plain refusal (service unreachable)", identical(outcome$value$kind, "refused") &&
    "integration_enrichment_service_unreachable" %in% outcome$value$class, c(outcome$value$kind, outcome$value$class))
record("L1 no sentinel in the outcome", !contains(outcome))
record("L1 no sentinel in the task folder", identical(scan(task$dir), character()), scan(task$dir))
task$cleanup()
record("L1 the folder is removed at clean-up", !dir.exists(task$dir))

# --- L2: the scanner sees a planted key ---
leak <- ns$backgroundTaskStart("cat(args$api_key, '\\n'); list(echo = args$api_key)", list(api_key = KEY))
waitUntil(function() !leak$is_alive(), 120)
found <- scan(leak$dir)
record("L2 positive control: the scanner finds the key in child.log and in the decoded result",
    all(c("child.log", "result.rds") %in% found), found)
leak$cleanup()

# --- L3 and L4: the parent dies ---
writeLines(c(
    "a <- commandArgs(TRUE)",
    "ns <- asNamespace('MultiScholaR')",
    "key <- Sys.getenv('K361_KEY'); Sys.unsetenv('K361_KEY')",
    "ranked <- data.frame(identifier = sprintf('P%05d', 1:12), value = seq(2, -2, length.out = 12), stringsAsFactors = FALSE)",
    "if (identical(Sys.getenv('K361_MODE'), 'control')) {",
    "    task <- ns$backgroundTaskStart(\"cat(args$api_key, '\\\\n'); list(echo = args$api_key)\", list(api_key = key))",
    "} else {",
    "    task <- ns$backgroundTaskStart(ns$INTEGRATION_STRING_BACKGROUND_CODE, list(ranked = ranked, species = 9606L,",
    "        options = ns$integrationStringOptions(host = sprintf('https://127.0.0.1:%s', a[1L]), timeout_seconds = 600,",
    "            poll_interval_seconds = 1), api_key = key))",
    "}",
    "key <- NULL",
    "writeLines(c(as.character(Sys.getpid()), task$dir), a[2L])",
    "Sys.sleep(1800)"), file.path(out, "parent.R"))

parentDeath <- function(variant, mode = "real") {
    root <- file.path(out, paste0("parent-", variant, "-", mode))
    tmp <- file.path(root, "tmp")
    dir.create(tmp, recursive = TRUE)
    marker <- file.path(root, "marker.txt")
    env <- c("current", TMPDIR = tmp, TMP = tmp, TEMP = tmp, K361_KEY = KEY, K361_MODE = mode,
        R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
    parent <- processx::process$new(rscript, c("--vanilla", file.path(out, "parent.R"), port, marker), env = env,
        stdout = file.path(root, "parent.out"), stderr = file.path(root, "parent.err"), cleanup = FALSE, cleanup_tree = FALSE)
    started <- waitUntil(function() file.exists(marker) && length(readLines(marker, warn = FALSE)) >= 2L, 180)
    label <- sprintf("%s (%s)", variant, mode)
    if (!started) {
        record(paste("L3/L4 parent starts the child:", label), FALSE, c("no marker", tail(readLines(file.path(root, "parent.err"), warn = FALSE), 5L)))
        try(parent$kill(), silent = TRUE)
        return(invisible(NULL))
    }
    info <- readLines(marker, warn = FALSE)
    task_dir <- info[[2L]]
    child_pids <- integer()
    if (identical(mode, "real")) {
        Sys.sleep(5) # the child is inside the request to the listener
        kids <- tryCatch(ps::ps_children(ps::ps_handle(as.integer(info[[1L]])), recursive = TRUE), error = function(e) list())
        for (kid in kids) {
            cmd <- tryCatch(paste(ps::ps_cmdline(kid), collapse = " "), error = function(e) "")
            if (grepl("child.R", cmd, fixed = TRUE)) child_pids <- c(child_pids, ps::ps_pid(kid))
        }
        record(paste("L3 the child is alive before the kill:", label), length(child_pids) >= 1L, child_pids)
    } else {
        waitUntil(function() file.exists(file.path(task_dir, "result.rds")), 120)
    }
    if (identical(variant, "taskkill_tree")) {
        system2("taskkill", c("/PID", info[[1L]], "/T", "/F"), stdout = FALSE, stderr = FALSE)
    } else {
        parent$kill()
    }
    if (identical(mode, "real")) {
        started_at <- Sys.time()
        gone <- waitUntil(function() !any(vapply(child_pids, function(pid) {
            handle <- tryCatch(ps::ps_handle(pid), error = function(e) NULL)
            !is.null(handle) && isTRUE(tryCatch(ps::ps_is_running(handle), error = function(e) FALSE))
        }, logical(1))), 10)
        record(paste("L3 the child is gone within 10 s of the parent's death:", label), gone && length(child_pids) >= 1L,
            sprintf("%.1f s", as.numeric(difftime(Sys.time(), started_at, units = "secs"))))
    }
    Sys.sleep(2)
    hits <- scan(root)
    if (identical(mode, "real")) {
        record(paste("L3 the whole folder tree and the parent's output hold no sentinel:", label), identical(hits, character()), hits)
        # Informational: whether the task folder survives a hard kill (it holds no key; the app's next start does not clean it).
        record(paste("L3 task folder after a hard kill (informational, passes either way):", label), TRUE, dir.exists(task_dir))
    } else {
        record(paste("L4 positive control: the parent-death scan finds a leaking child's key:", label),
            any(grepl("child.log$", hits)) && any(grepl("result.rds$", hits)), hits)
    }
    invisible(NULL)
}
variants <- if (windows) c("taskkill_tree", "terminate_parent") else "sigkill"
for (variant in variants) parentDeath(variant, "real")
parentDeath(variants[[1L]], "control")

try(listener$kill_tree(), silent = TRUE)
result <- do.call(rbind, rows)
utils::write.table(result, file.path(out, "lifecycle.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
unlink(file.path(out, "parent-*"), recursive = TRUE) # the folders hold nothing but the evidence in the table
cat(sprintf("%d checks, %d failed\n", nrow(result), sum(!result$pass)))
if (any(!result$pass)) quit(save = "no", status = 1L)
