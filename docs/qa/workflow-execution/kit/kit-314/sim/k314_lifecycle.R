# KIT-314 section 5.2: the simulator lifecycle test, one invocation per simulator, before any pilot or counted run:
#   Rscript docs/qa/workflow-execution/kit/kit-314/sim/k314_lifecycle.R <s1|s2|s3|s4> <out dir> <cores>
# From the repository root on the merged head (KIT-312, KIT-313 head A, KIT-315 and this ticket), the package loadable, the KIT-313
# scripts under K314_BASE_DIR. It runs the k314 run copy three times and checks what the instrument observed; every check is a row
# of <out dir>/lifecycle-<s>-checks.tsv (check, pass, detail). A failing check is an instrument finding, recorded; the script
# exits 0 unless it crashed. S4 is added after its wiring.
#   complete  cells S8 (= B1), BP25 and BN, 5 runs (9001-9005), arms 1, 2, 7, 17, 51, 52, K314_LIFECYCLE=1:
#             every new arm present with a status and none crashed; the realised mislabelled count equals ceiling(p n) (BP25 3 of
#             12, S8 0); the k314 columns present; B1: arm 51 equals arm 17 row by row on the S8 seeds (exact in S1 and S3, within
#             1e-12 in S2); arm 51 equals a direct package call (S1: the whole DA route; S2: the carrier kernel's state; within
#             1e-12; S3: arm 51 is the direct call); BN returns the refusal (`aliased` for every seed) and no arm row; the run
#             finished (the meta file says so).
#   forced    cell S8, 5 runs, arms 1, 51, 52, K314_FORCE_FAIL=52:9003: that one row is `crashed` with its message in the log, the
#             run's other rows and the other runs are not, and the run finished (a failure observed through to the end).
#   unknown   a cell that does not exist: a non-zero exit status and the message in the output (a failure at start is observed).
args <- commandArgs(TRUE)
if (length(args) < 3L || !args[[1L]] %in% c("s1", "s2", "s3", "s4")) stop("usage: Rscript k314_lifecycle.R <s1|s2|s3|s4> <out dir> <cores>")
simulator <- args[[1L]]
out_dir <- args[[2L]]
cores <- args[[3L]]
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
files <- list(s1 = list(runs = "s1-runs.tsv", log = "s1-runs.log", meta = "s1-runs.meta.txt"),
    s2 = list(runs = "s2-runs.tsv", log = "s2-errors.tsv", meta = "s2-runs.meta.txt"),
    s3 = list(runs = "s3-runs.tsv", log = "s3-events.tsv", meta = "s3-runs.meta.txt"),
    s4 = list(runs = "s4-runs.tsv", log = "s4-notes.tsv", meta = "s4-runs.meta.txt"))[[simulator]]
tolerance <- if (simulator %in% c("s2", "s4")) 1e-12 else 0
measure_columns <- c("n_features", "n_true", "n_calls", "null_p05", "null_p01", "fdp", "power", "bias", "rmse")
checks <- data.frame(check = character(), pass = logical(), detail = character(), stringsAsFactors = FALSE)
addCheck <- function(name, pass, detail = "") checks[nrow(checks) + 1L, ] <<- list(name, isTRUE(pass), as.character(detail)[[1L]])
writeChecks <- function() utils::write.table(checks, file.path(out_dir, sprintf("lifecycle-%s-checks.tsv", simulator)), sep = "\t", quote = FALSE, row.names = FALSE)

# One invocation of the run copy; returns the exit status and the output file.
runCopy <- function(sub_dir, cells, arms, extra_env = character()) {
    target <- file.path(out_dir, sub_dir)
    output <- file.path(out_dir, paste0(sub_dir, ".out"))
    status <- suppressWarnings(system2("Rscript", c(file.path(here, sprintf("k314_%s.R", simulator)), target, "5", "5", cores, cells, "9001"),
        env = c(sprintf("K124_ARMS=%s", arms), "K124_FIRST_RUN=9001", extra_env), stdout = output, stderr = output))
    list(status = status, dir = target, output = output)
}
readTable <- function(path) if (file.exists(path)) utils::read.delim(path, stringsAsFactors = FALSE) else NULL
finished <- function(dir) {
    meta <- file.path(dir, files$meta)
    file.exists(meta) && any(grepl("finished", readLines(meta, warn = FALSE)) & !grepl("not yet", readLines(meta, warn = FALSE)))
}

# ---- complete --------------------------------------------------------------------------------------------------------
complete <- runCopy("complete", "S8,BP25,BN", "1,2,7,17,51,52", "K314_LIFECYCLE=1")
runs <- readTable(file.path(complete$dir, files$runs))
addCheck("complete: the run copy exits 0", identical(as.integer(complete$status), 0L), sprintf("exit status %s; output %s", complete$status, complete$output))
addCheck("complete: the run finished (the meta file says so)", finished(complete$dir), file.path(complete$dir, files$meta))
if (!is.null(runs)) {
    addCheck("complete: the k314 columns are present", all(c("decl_class", "decl_levels", "decl_residual_df", "mislabelled", "k_limit", "w_batch_cancor", "direct_diff") %in% names(runs)))
    # Audit N-01: S4's comparators (arms 1, 7 and 17) are package-route arms: each is present with a status and none is a harness arm
    for (cell in c("S8", "BP25")) for (arm in if (simulator == "s4") c("1", "7", "51", "52") else c("51", "52")) {
        rows <- runs[runs$cell == cell & as.character(runs$arm) == arm, , drop = FALSE]
        addCheck(sprintf("complete: %s arm %s present for runs 9001-9005 with a status", cell, arm),
            setequal(rows$run, 9001:9005) && !anyNA(rows$status), sprintf("%d rows, statuses %s", nrow(rows), paste(unique(rows$status), collapse = ",")))
    }
    addCheck("complete: no row crashed", !any(runs$status == "crashed"), sprintf("%d crashed row(s)", sum(runs$status == "crashed")))
    bp <- runs[runs$cell == "BP25", , drop = FALSE]
    addCheck("complete: BP25 mislabelled count = ceiling(0.25 * 12) = 3 on every row", nrow(bp) > 0L && all(bp$mislabelled == ceiling(0.25 * 12)),
        sprintf("values %s", paste(unique(bp$mislabelled), collapse = ",")))
    b1 <- runs[runs$cell == "S8", , drop = FALSE]
    addCheck("complete: B1 (S8) declared labels equal the true ones (mislabelled 0)", nrow(b1) > 0L && all(b1$mislabelled == 0))
    # B1: arm 51 against arm 17 row by row
    # Audit N-01: S4's arm 17 is the package batch_in_model route like arm 51 (it was the harness's daKernel, which leaves out features the
    # package keeps), so B1 is read on every subset, the full one included. In S1 and S3 it holds by construction (same route).
    a51 <- b1[as.character(b1$arm) == "51", , drop = FALSE]
    a17 <- b1[as.character(b1$arm) == "17", , drop = FALSE]
    keys <- intersect(paste(a51$run, a51$subset), paste(a17$run, a17$subset))
    worst <- NA_real_
    if (length(keys)) {
        m51 <- a51[match(keys, paste(a51$run, a51$subset)), measure_columns, drop = FALSE]
        m17 <- a17[match(keys, paste(a17$run, a17$subset)), measure_columns, drop = FALSE]
        worst <- max(abs(as.matrix(m51) - as.matrix(m17)), na.rm = TRUE)
    }
    addCheck(sprintf("complete: B1 arm 51 equals arm 17 row by row (tolerance %g)", tolerance),
        length(keys) > 0L && all(a51$status == "ok") && all(a17$status == "ok") && is.finite(worst) && worst <= tolerance,
        sprintf("%d rows compared, largest absolute difference of a measure %s; statuses 51 %s, 17 %s", length(keys), format(worst),
            paste(unique(a51$status), collapse = ","), paste(unique(a17$status), collapse = ",")))
    direct <- runs$direct_diff[as.character(runs$arm) == "51" & runs$status == "ok"]
    # Audit N-06: the label says what the call is. S3 (a hand edgeR fit) and S4 (the metabolomics classes) are independent of the route; S1
    # (the same DA route again) and S2 (the carrier's kernel state) run the same kernel: a consistency check, not an independent one.
    addCheck(if (simulator %in% c("s3", "s4")) "complete: arm 51 equals an independent direct call (within 1e-12)" else
        "complete: arm 51 equals a repeated call of the same route (same kernel, not independent; within 1e-12)", length(direct) > 0L && !anyNA(direct) && all(direct <= 1e-12),
        sprintf("%d rows, largest difference of a p-value %s", length(direct), format(suppressWarnings(max(direct, na.rm = TRUE)))))
    if (simulator == "s4") {
        fb <- readTable(file.path(complete$dir, "k314-fallback-check.tsv"))
        addCheck("complete: the table a refused seed is scored with equals arm 1 row by row on the full subset (audit N-09)",
            !is.null(fb) && nrow(fb) > 0L && all(fb$rows > 0L) && all(is.finite(fb$max_diff)) && all(fb$max_diff == 0),
            if (is.null(fb)) "no fallback check table" else sprintf("%d runs, %d rows each at most, largest difference %s", nrow(fb), max(fb$rows), format(max(fb$max_diff))))
    }
    addCheck("complete: BN has no arm row", !any(runs$cell == "BN"))
}
declarations <- readTable(file.path(complete$dir, sprintf("k314-declarations-%s.tsv", simulator)))
addCheck("complete: BN returns the refusal (`aliased`) for every seed", !is.null(declarations) && nrow(declarations) == 5L && all(declarations$decl_class == "aliased"),
    if (is.null(declarations)) "no declarations table" else paste(unique(declarations$decl_class), collapse = ","))

# ---- forced failure ----------------------------------------------------------------------------------------------------
forced <- runCopy("forced", "S8", "1,51,52", "K314_FORCE_FAIL=52:9003")
frows <- readTable(file.path(forced$dir, files$runs))
flog <- file.path(forced$dir, files$log)
addCheck("forced: the run copy exits 0 (the failure is recorded, not fatal)", identical(as.integer(forced$status), 0L), sprintf("exit status %s", forced$status))
addCheck("forced: the run finished", finished(forced$dir))
if (!is.null(frows)) {
    target <- frows$run == 9003 & as.character(frows$arm) == "52"
    addCheck("forced: arm 52 of run 9003 is `crashed`", any(target) && all(frows$status[target] == "crashed"), paste(frows$status[target], collapse = ","))
    others <- !target
    addCheck("forced: no other row crashed", !any(frows$status[others] == "crashed"), sprintf("%d other crashed row(s)", sum(frows$status[others] == "crashed")))
}
addCheck("forced: the failure message is in the log", file.exists(flog) && any(grepl("forced failure", readLines(flog, warn = FALSE))), flog)

# ---- unknown cell: a failure at start ------------------------------------------------------------------------------------------
unknown <- runCopy("unknown", "NOPE", "1")
text <- if (file.exists(unknown$output)) readLines(unknown$output, warn = FALSE) else character()
addCheck("unknown: a non-zero exit status and the message in the output", !identical(as.integer(unknown$status), 0L) && any(grepl("unknown cell", text)),
    sprintf("exit status %s", unknown$status))
writeChecks()
cat(sprintf("lifecycle %s: %d checks, %d failing\n", simulator, nrow(checks), sum(!checks$pass)))
