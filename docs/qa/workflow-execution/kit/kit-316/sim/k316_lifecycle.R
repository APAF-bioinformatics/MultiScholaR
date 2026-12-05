# KIT-316 section 5.2: the simulator lifecycle test, one invocation per script, before any pilot or counted run:
#   Rscript docs/qa/workflow-execution/kit/kit-316/sim/k316_lifecycle.R <s1|s2|s3|s4> <out dir> <cores>
# From the repository root with the package loadable and the branches of the pinned base files fetched (k316_common.R).
# It runs the k316 run copy five times and the unpatched KIT-313 script once, and checks what the instrument observed;
# every check is a row of <out dir>/lifecycle-<s>-checks.tsv (check, pass, detail). A failing check is an instrument
# finding, recorded; the script exits 0 unless it crashed. Every run copy is called with K316_REDACT=1 and
# K316_LIFECYCLE=1: no diagnostic value, no measure and no k is written; the statuses, the seconds, the generator record
# and the largest difference to the direct calls are. <out dir>/lifecycle-<s>-rows.tsv keeps the rows of the five runs
# (the redacted columns as they are: blank, `dg` and `se` their keys alone) and lifecycle-<s>-seconds.tsv the seconds
# per cell and arm.
#   complete  cells C0, CR, T025, R6N12, S8, H65, BN and BA, 5 runs each (9101-9105), arms 1, 2, 7, 8, 17, 31, 51, 52, 61 to 65:
#             the run copy exits 0 and finished; the k316 columns are present; every arm 61, 62 and 63 row is there
#             with a status and none crashed (BN and BA: arms 1 and 61 only; S8 has no arm 63 where it is one of
#             KIT-314's declaration cells, which run no arm 8: every script since k314_s4.R; arm 64 and its
#             reference arm 31 on H65 and on no other cell); an `ok` row holds a status for each of
#             its diagnostics in every assay and at least one value; the seeds equal the rule (100000 + 10000 x cell
#             index + run); arm 61 (D2, D5) and arm 62 (D6, D7) equal the direct calls of the statistics on the same data
#             (within 1e-12); the generator record shows the new cells' settings realised (T025 strength 0.25; CR's
#             factor not orthogonal to the groups; R6N12 12 per group and rho 0.6, realised exactly where the
#             generator fixes the tie); BN's and BA's declared layouts are KIT-314's (`aliased` for its options); the
#             redaction holds (no value, measure or k in the rows). S8, the declared batch: the reference arms 51, 52
#             and 17 and arm 65 run there and on no other cell of this set; an `ok` arm 65 row holds the statuses of
#             D2, D5, D6 and D7 for arm 51 in every assay, and for arm 52 the same or the status that says why not
#             (k = 0: the same as arm 51; refused). The reference arms' `ok` rows hold the three medians against arm 1
#             (the keys `se`, `se_mod`, `half` of the column `se`, per assay; the values are blank here) and arm 51's
#             the unscaled ratio on the features measured in every sample; in transcriptomics the column is blank on
#             every row (the count model's test has no standard error of this form). D8 (implementation audit I-01):
#             on every cell with an arm 63 the supplied list's D8 has, in every assay, the status this script's lists
#             give (`ok`; lipid/metab `outside_validated_size`, its lists are below 50) on at least one `ok` row and
#             `not_computable` on none, for the oracle and the degraded list (a column of `not_computable` fails; the
#             detail holds the reason with its digits masked). The instrument gate (I-03; classic and lipid/metab,
#             whose test is the plain limma fit): where arms 7 and 62 are both `ok` in a run and D7 is `ok`, arm 62's
#             statuses hold `t7.gate.status`, never `fail`, and `pass` on at least one run of every such cell. The gate
#             is judged per feature on the features measured in every sample; the detail holds, per cell, the fewest
#             features compared in a run, the largest relative difference among them and the largest among all
#             features both sides tested (the size of the approximation of a test that is not the exact one).
#   base      the unpatched KIT-313 script, cells C0 and S8, the same 5 runs, arm 1: the data fingerprints equal the
#             run copy's (the existing cells' data did not move).
#   forced    cell C0, 5 runs, arms 1, 61, 62, K316_FORCE_FEW=9102 (that run's arm 61 reads 15 features) and
#             K316_FORCE_FAIL=62:9103: run 9102's arm 61 row is completed (`ok`) with the "not computable" status of
#             D3 and D4 where the other runs have `ok`; run 9103's arm 62 row is `crashed` with the message in the
#             log, no other row is, and the run finished.
#   timeout   cell S8 (a declared batch: two variants), 5 runs, arms 1, 61, K316_DEADLINE=0.002: every arm 61 row is
#             completed (`ok`) with the status `timed_out` for D3, D3 with the batch removed and D4; the run finished.
#   unknown   a cell that does not exist: a non-zero exit status and the message in the output.
args <- commandArgs(TRUE)
if (length(args) < 3L || !args[[1L]] %in% c("s1", "s2", "s3", "s4")) stop("usage: Rscript k316_lifecycle.R <s1|s2|s3|s4> <out dir> <cores>")
simulator <- args[[1L]]
out_dir <- args[[2L]]
cores <- args[[3L]]
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
base_dir <- file.path(tempdir(), "k316-base")
facts <- list(
    s1 = list(base = "s1_classic.R", runs = "s1-runs.tsv", log = "s1-runs.log", meta = "s1-runs.meta.txt", assays = "proteins", s8 = 15L, fixed_tie = TRUE, s8_declared = TRUE, h65 = 22L, d8 = "ok", gate = TRUE),
    s2 = list(base = "s2_limpa.R", runs = "s2-runs.tsv", log = "s2-errors.tsv", meta = "s2-runs.meta.txt", assays = "proteins", s8 = 18L, fixed_tie = FALSE, s8_declared = TRUE, h65 = 25L, d8 = "ok", gate = FALSE),
    s3 = list(base = "s3_trx.R", runs = "s3-runs.tsv", log = "s3-events.tsv", meta = "s3-runs.meta.txt", assays = "genes", s8 = 15L, fixed_tie = TRUE, s8_declared = TRUE, h65 = 22L, d8 = "ok", gate = FALSE),
    s4 = list(base = "s4_lipid_metab.R", runs = "s4-runs.tsv", log = "s4-notes.tsv", meta = "s4-runs.meta.txt", assays = c("pos", "neg"), s8 = 15L, fixed_tie = TRUE, s8_declared = TRUE, h65 = 22L, d8 = "outside_validated_size", gate = TRUE))[[simulator]]
cell_index <- c(C0 = 0L, S8 = facts$s8, H65 = facts$h65, T025 = 43L, CR = 46L, R6N12 = 47L, BN = 37L, BA = 38L)
runs_wanted <- 9101:9105
k316_columns <- c("dg", "dg_n", "dg_status", "dg_time", "dg_mem", "dg_direct", "se", "gen")
measure_columns <- c("n_features", "n_true", "n_calls", "null_p05", "null_p01", "fdp", "power", "bias", "rmse")
checks <- data.frame(check = character(), pass = logical(), detail = character(), stringsAsFactors = FALSE)
addCheck <- function(name, pass, detail = "") checks[nrow(checks) + 1L, ] <<- list(name, isTRUE(pass), gsub("[\t\r\n]+", " ", as.character(detail)[[1L]]))
writeTable <- function(table, name) utils::write.table(table, file.path(out_dir, sprintf(name, simulator)), sep = "\t", quote = FALSE, row.names = FALSE)
writeChecks <- function() writeTable(checks, "lifecycle-%s-checks.tsv")

# One invocation of a script; returns the exit status, the output directory and the console file.
runScript <- function(script, sub_dir, cells, arms, extra_env = character(), extension = ".out") {
    target <- file.path(out_dir, sub_dir)
    output <- file.path(out_dir, paste0(sub_dir, extension))
    status <- suppressWarnings(system2("Rscript", c(script, target, "5", "5", cores, cells, "9101"),
        env = c(sprintf("K124_ARMS=%s", arms), "K124_FIRST_RUN=9101", "OMP_NUM_THREADS=1", "OPENBLAS_NUM_THREADS=1",
            paste0("K316_BASE_DIR=", base_dir), extra_env), stdout = output, stderr = output))
    list(status = status, dir = target, output = output)
}
runCopy <- function(sub_dir, cells, arms, extra_env = character()) {
    runScript(file.path(here, sprintf("k316_%s.R", simulator)), sub_dir, cells, arms, c("K316_REDACT=1", "K316_LIFECYCLE=1", extra_env))
}
readTable <- function(path) if (file.exists(path)) utils::read.delim(path, stringsAsFactors = FALSE, quote = "", comment.char = "") else NULL
finished <- function(dir) {
    meta <- file.path(dir, facts$meta)
    file.exists(meta) && any(grepl("finished", readLines(meta, warn = FALSE)) & !grepl("not yet", readLines(meta, warn = FALSE)))
}
rowsOf <- function(table, cell, arm) table[table$cell == cell & as.character(table$arm) == arm & table$subset == "full", , drop = FALSE]
# The value of a key in a "key=value;key=value" text (NA when the key is absent).
valueOf <- function(text, key) {
    vapply(strsplit(as.character(text), ";", fixed = TRUE), function(pairs) {
        hit <- pairs[startsWith(pairs, paste0(key, "="))]
        if (length(hit)) sub("^[^=]*=", "", hit[[1L]]) else NA_character_
    }, character(1L))
}
hasStatuses <- function(text, diagnostics) {
    keys <- as.vector(outer(facts$assays, diagnostics, function(assay, d) paste0(assay, ".", d, ".status")))
    vapply(as.character(text), function(one) all(vapply(keys, function(key) !is.na(valueOf(one, key)), logical(1L))), logical(1L))
}

# ---- complete --------------------------------------------------------------------------------------------------------
cells <- c("C0", "CR", "T025", "R6N12", "S8", "H65", "BN", "BA")
complete <- runCopy("complete", paste(cells, collapse = ","), "1,2,7,8,17,31,51,52,61,62,63,64,65")
runs <- readTable(file.path(complete$dir, facts$runs))
addCheck("complete: the run copy exits 0", identical(as.integer(complete$status), 0L), sprintf("exit status %s; output %s", complete$status, complete$output))
addCheck("complete: the run finished (the meta file says so)", finished(complete$dir), file.path(complete$dir, facts$meta))
addCheck("complete: the runs table was written", !is.null(runs))
if (!is.null(runs)) {
    writeTable(runs, "lifecycle-%s-rows.tsv")
    addCheck("complete: the k316 columns are present", all(k316_columns %in% names(runs)), paste(setdiff(k316_columns, names(runs)), collapse = ","))
    addCheck("complete: no row crashed", !any(runs$status == "crashed"), sprintf("%d crashed row(s): %s", sum(runs$status == "crashed"),
        paste(unique(paste(runs$cell, runs$arm)[runs$status == "crashed"]), collapse = ", ")))
    expected <- list(`61` = c("d1", "d2", "d5", "d3", "d4"), `62` = c("d2", "d5", "d6", "d7"), `63` = c("d2", "d5", "d6", "d7", "d8"),
        `64` = c("d2", "d5", "d6", "d7"))
    for (cell in cells) for (arm in names(expected)) {
        rows <- rowsOf(runs, cell, arm)
        if ((cell %in% c("BN", "BA") && arm != "61") || (cell == "S8" && arm == "63" && facts$s8_declared) || (arm == "64" && cell != "H65")) {
            addCheck(sprintf("complete: %s runs no arm %s", cell, arm), nrow(rows) == 0L, sprintf("%d rows", nrow(rows)))
            next
        }
        ok <- rows[rows$status == "ok", , drop = FALSE]
        addCheck(sprintf("complete: %s arm %s present for runs 9101-9105 with a status", cell, arm),
            setequal(rows$run, runs_wanted) && nrow(rows) == length(runs_wanted) && !anyNA(rows$status),
            sprintf("%d rows, statuses %s", nrow(rows), paste(names(table(rows$status)), table(rows$status), collapse = ", ")))
        addCheck(sprintf("complete: %s arm %s `ok` rows hold a status for each of %s in every assay and at least one value", cell, arm, paste(expected[[arm]], collapse = ", ")),
            nrow(ok) > 0L && all(hasStatuses(ok$dg_status, expected[[arm]])) && all(as.numeric(ok$dg_n) >= 1) && !anyNA(ok$dg_time),
            sprintf("%d ok rows; statuses of the first: %s", nrow(ok), if (nrow(ok)) ok$dg_status[[1L]] else ""))
    }
    # D8 of the supplied lists (implementation audit I-01): the expected status, and never a column of `not_computable`
    for (cell in cells) {
        rows <- rowsOf(runs, cell, "63")
        ok <- rows[rows$status == "ok", , drop = FALSE]
        if (!nrow(rows)) next
        keys <- as.vector(outer(c("", "degraded."), facts$assays, function(label, assay) paste0(label, assay, ".d8.status")))
        found <- lapply(stats::setNames(keys, keys), function(key) valueOf(ok$dg_status, key))
        main <- found[paste0(facts$assays, ".d8.status")]
        reasons <- unlist(lapply(sub("[.]status$", ".reason.status", keys), function(key) valueOf(ok$dg_status, key)))
        addCheck(sprintf("complete: %s arm 63's D8 is `%s` in every assay on at least one `ok` row and `not_computable` on none", cell, facts$d8),
            nrow(ok) > 0L && all(vapply(main, function(values) any(values == facts$d8, na.rm = TRUE), logical(1L))) &&
                !any(unlist(found) == "not_computable", na.rm = TRUE),
            sprintf("%d ok rows; %s; first reason: %s", nrow(ok),
                paste(vapply(names(found), function(key) paste0(key, " ", paste(names(table(found[[key]])), table(found[[key]]), collapse = ",")), ""), collapse = "; "),
                if (any(!is.na(reasons))) reasons[!is.na(reasons)][[1L]] else "none"))
    }
    # the scorer's instrument gate (I-03): arm 7's unmoderated ratio against arm 62's D7 product, judged in the run copy
    if (facts$gate) {
        gates <- list()
        for (cell in cells) {
            a62 <- rowsOf(runs, cell, "62"); a62 <- a62[a62$status == "ok" & hasStatuses(a62$dg_status, "d7"), , drop = FALSE]
            a7 <- rowsOf(runs, cell, "7"); a7 <- a7[a7$status == "ok", , drop = FALSE]
            a62 <- a62[a62$run %in% a7$run, , drop = FALSE]
            a62 <- a62[vapply(a62$dg_status, function(text) all(vapply(facts$assays, function(assay) identical(valueOf(text, paste0(assay, ".d7.status")), "ok"), logical(1L))), logical(1L)), , drop = FALSE]
            if (nrow(a62)) {
                gates[[cell]] <- valueOf(a62$dg_status, "t7.gate.status")
                number <- function(key) suppressWarnings(as.numeric(valueOf(a62$dg_status, key)))
                top <- function(values) if (any(is.finite(values))) formatC(max(values, na.rm = TRUE), digits = 3L, format = "g") else "none"
                compared <- number("t7.gate.n.status")
                sizes[[cell]] <- paste0("fewest compared ", if (any(is.finite(compared))) min(compared, na.rm = TRUE) else "none",
                    ", largest difference ", top(number("t7.gate.largest.status")), ", over all features ", top(number("t7.gate.all.status")))
            }
        }
        tally <- paste(vapply(names(gates), function(cell) paste0(cell, " ", paste(names(table(gates[[cell]], useNA = "ifany")), table(gates[[cell]], useNA = "ifany"), collapse = ","),
            " (", sizes[[cell]], ")"), ""), collapse = "; ")
        sizes <- list()
        addCheck("complete: the instrument gate is read on every run with arms 7 and 62 `ok` and D7 `ok`, and never fails",
            length(gates) > 0L && !anyNA(unlist(gates)) && !any(unlist(gates) == "fail"), tally)
        addCheck("complete: the instrument gate is `pass` on at least one run of every such cell (per feature, on the features measured in every sample)",
            length(gates) > 0L && all(vapply(gates, function(values) any(values == "pass", na.rm = TRUE), logical(1L))), tally)
    }
    reference <- runs[as.character(runs$arm) == "31", , drop = FALSE]
    addCheck("complete: the reference arm 31 runs on H65 for runs 9101-9105 and on no other cell",
        nrow(reference) > 0L && all(reference$cell == "H65") && setequal(reference$run, runs_wanted),
        sprintf("%d rows in %s", nrow(reference), paste(unique(reference$cell), collapse = ",")))
    # the declared batch (S8): the reference arms 51, 52 and 17, and arm 65
    batch_arms <- runs[as.character(runs$arm) %in% c("17", "51", "52", "65"), , drop = FALSE]
    addCheck("complete: arms 17, 51, 52 and 65 run on S8 for runs 9101-9105 and on no other cell",
        nrow(batch_arms) > 0L && all(batch_arms$cell == "S8") && all(vapply(c("17", "51", "52", "65"), function(arm) setequal(rowsOf(runs, "S8", arm)$run, runs_wanted), logical(1L))),
        sprintf("%d rows in %s; arms %s", nrow(batch_arms), paste(unique(batch_arms$cell), collapse = ","), paste(sort(unique(as.character(batch_arms$arm))), collapse = ",")))
    a65 <- rowsOf(runs, "S8", "65")
    ok65 <- a65[a65$status == "ok", , drop = FALSE]
    has <- function(text, key) !is.na(valueOf(text, key))
    of_arm <- function(text, label) all(vapply(as.vector(outer(facts$assays, c("d2", "d5", "d6", "d7"), function(assay, d) paste0(label, assay, ".", d, ".status"))),
        function(key) has(text, key), logical(1L)))
    second <- function(text) of_arm(text, "a52.") || has(text, "a52.same_as_a51.status") || has(text, "a52.refused.status") ||
        any(vapply(facts$assays, function(assay) has(text, paste0("a52.", assay, ".refused.status")), logical(1L)))
    addCheck("complete: S8 arm 65 `ok` rows hold the statuses of D2, D5, D6 and D7 for arm 51 in every assay, and for arm 52 the same or why not",
        nrow(ok65) > 0L && all(vapply(ok65$dg_status, function(text) of_arm(text, "a51.") && second(text), logical(1L))) && all(as.numeric(ok65$dg_n) >= 1) && !anyNA(ok65$dg_time),
        sprintf("%d ok rows of %d; statuses of the first: %s", nrow(ok65), nrow(a65), if (nrow(a65)) a65$dg_status[[1L]] else ""))
    # the reference arms' medians against arm 1 (the column `se`: keys only under the redaction)
    reference_rows <- runs[as.character(runs$arm) %in% c("1", "2", "7", "8", "17", "31", "51", "52") & runs$subset == "full" & runs$status == "ok", , drop = FALSE]
    keysOf <- function(text) if (is.na(text) || !nzchar(text)) character() else strsplit(as.character(text), ";", fixed = TRUE)[[1L]]
    if (identical(simulator, "s3")) {
        addCheck("complete: transcriptomics has no standard error of this form: the column `se` is blank on every row",
            all(is.na(runs$se) | !nzchar(as.character(runs$se))), sprintf("%d rows with a value", sum(!is.na(runs$se) & nzchar(as.character(runs$se)))))
    } else {
        prefixes <- if (length(facts$assays) > 1L) paste0(facts$assays, ".") else ""
        wanted <- as.vector(outer(prefixes, c("n", "se", "se_mod", "half"), paste0))
        held <- vapply(reference_rows$se, function(text) all(wanted %in% keysOf(text)), logical(1L))
        addCheck("complete: every `ok` row of the reference arms 1, 2, 7, 8, 17, 31, 51, 52 holds the three medians against arm 1 in every assay",
            nrow(reference_rows) > 0L && all(held), sprintf("%d of %d rows; without: %s", sum(held), nrow(reference_rows),
                paste(unique(paste(reference_rows$cell, reference_rows$arm)[!held]), collapse = ", ")))
        a51 <- reference_rows[as.character(reference_rows$arm) == "51", , drop = FALSE]
        addCheck("complete: arm 51's `ok` rows hold the unscaled ratio on the features measured in every sample (D1's comparator)",
            nrow(a51) > 0L && all(vapply(a51$se, function(text) all(paste0(prefixes, "unscaled_lo") %in% keysOf(text)), logical(1L))),
            sprintf("%d ok rows; keys of the first: %s", nrow(a51), if (nrow(a51)) a51$se[[1L]] else ""))
    }
    for (cell in c("BN", "BA")) {
        rows <- runs[runs$cell == cell, , drop = FALSE]
        addCheck(sprintf("complete: %s runs arms 1 and 61 only", cell), setequal(as.character(rows$arm), c("1", "61")), paste(unique(rows$arm), collapse = ","))
        addCheck(sprintf("complete: %s's declared layout is `aliased` for KIT-314's options on every row", cell),
            "decl_class" %in% names(rows) && nrow(rows) > 0L && all(rows$decl_class == "aliased"), paste(unique(rows$decl_class), collapse = ","))
    }
    # seeds
    known <- runs[runs$cell %in% names(cell_index), , drop = FALSE]
    addCheck("complete: seed = 100000 + 10000 x cell index + run on every row",
        nrow(known) == nrow(runs) && all(known$seed == 100000L + 10000L * cell_index[known$cell] + known$run),
        paste(unique(sprintf("%s %s", known$cell, known$seed - known$run)), collapse = ", "))
    # the direct calls
    for (arm in c("61", "62")) {
        direct <- suppressWarnings(as.numeric(runs$dg_direct[as.character(runs$arm) == arm & runs$status == "ok"]))
        addCheck(sprintf("complete: arm %s equals the direct calls of the statistics (within 1e-12; every run that has factors or data)", arm),
            sum(!is.na(direct)) > 0L && all(direct[!is.na(direct)] <= 1e-12),
            sprintf("%d of %d ok rows compared, largest difference %s", sum(!is.na(direct)), length(direct), format(suppressWarnings(max(direct, na.rm = TRUE)))))
    }
    # the generator record (one per run: read on arm 1's row)
    gen <- function(cell, key) suppressWarnings(as.numeric(valueOf(rowsOf(runs, cell, "1")$gen, key)))
    addCheck("complete: T025's factor strength is 0.25 and C0's is 3", all(gen("T025", "strength") == 0.25) && all(gen("C0", "strength") == 3),
        sprintf("T025 %s; C0 %s", paste(unique(gen("T025", "strength")), collapse = ","), paste(unique(gen("C0", "strength")), collapse = ",")))
    addCheck("complete: CR's factor is not orthogonal to the groups (every run)", length(gen("CR", "factor_group_cor")) == 5L && all(abs(gen("CR", "factor_group_cor")) > 1e-6),
        sprintf("%d of %d runs", sum(abs(gen("CR", "factor_group_cor")) > 1e-6, na.rm = TRUE), length(gen("CR", "factor_group_cor"))))
    addCheck("complete: R6N12 has 12 per group and rho 0.6", all(gen("R6N12", "n") == 12) && all(gen("R6N12", "rho") == 0.6),
        sprintf("n %s; rho %s", paste(unique(gen("R6N12", "n")), collapse = ","), paste(unique(gen("R6N12", "rho")), collapse = ",")))
    if (facts$fixed_tie) {
        addCheck("complete: the realised tie to the groups is 0 in C0 and 0.6 in R6N12 (the generator fixes it; within 1e-6)",
            all(abs(gen("C0", "factor_group_cor")) < 1e-6) && all(abs(gen("R6N12", "factor_group_cor") - 0.6) < 1e-6),
            sprintf("C0 within %s; R6N12 within %s", format(max(abs(gen("C0", "factor_group_cor")))), format(max(abs(gen("R6N12", "factor_group_cor") - 0.6)))))
    } else {
        addCheck("complete: this script draws every factor without the orthogonalisation (the tie is rho in expectation): the realised tie is recorded per run",
            !anyNA(gen("C0", "factor_group_cor")) && !anyNA(gen("R6N12", "factor_group_cor")))
    }
    # the redaction
    blank <- intersect(c("k", measure_columns, "joint_corr", "factor_corr_max", "se_inflation", "w_batch_cancor"), names(runs))
    addCheck("complete: the redaction holds (no diagnostic value, measure, k or KIT-313/314 statistic in the rows; `dg` and `se` hold keys alone)",
        all(vapply(blank, function(column) all(is.na(runs[[column]]) | !nzchar(as.character(runs[[column]]))), logical(1L))) &&
            !any(grepl("=", runs$se, fixed = TRUE)) && !any(grepl("=", runs$dg, fixed = TRUE)) && any(nzchar(as.character(runs$dg)) & !is.na(runs$dg)),
        paste(c(blank[!vapply(blank, function(column) all(is.na(runs[[column]]) | !nzchar(as.character(runs[[column]]))), logical(1L))],
            if (any(grepl("=", runs$dg, fixed = TRUE))) "dg"), collapse = ","))
    # the seconds per cell and arm (the pilot's first figures)
    seconds <- tryCatch(stats::aggregate(seconds ~ cell + arm, data = runs[runs$subset == "full", c("cell", "arm", "seconds")], FUN = function(v) round(mean(v), 2)),
        error = function(e) NULL)
    if (!is.null(seconds)) writeTable(seconds, "lifecycle-%s-seconds.tsv")
}

# ---- base: the unpatched KIT-313 script, the same seeds ------------------------------------------------------------------
if (file.exists(file.path(base_dir, facts$base))) {
    # the unpatched script cannot be redacted (lipid/metab prints the k of its sharing check): its console is not uploaded
    base <- runScript(file.path(base_dir, facts$base), "base", "C0,S8", "1", extension = ".console")
    base_rows <- readTable(file.path(base$dir, facts$runs))
    addCheck("base: the unpatched script exits 0", identical(as.integer(base$status), 0L), sprintf("exit status %s; output %s", base$status, base$output))
    if (!is.null(base_rows) && !is.null(runs)) for (cell in c("C0", "S8")) {
        one <- unique(base_rows[base_rows$cell == cell, c("run", "fingerprint")])
        two <- unique(runs[runs$cell == cell, c("run", "fingerprint")])
        same <- nrow(one) == 5L && nrow(two) == 5L && identical(one$fingerprint[order(one$run)], two$fingerprint[order(two$run)]) && !anyNA(one$fingerprint)
        addCheck(sprintf("base: %s's data fingerprints equal the unpatched script's on the five seeds", cell), same,
            sprintf("%d and %d rows", nrow(one), nrow(two)))
    } else addCheck("base: the unpatched script wrote its rows", FALSE)
} else addCheck("base: the pinned base script is in the base directory", FALSE, base_dir)

# ---- forced: not computable, and a failure that is no designed refusal ---------------------------------------------------
forced <- runCopy("forced", "C0", "1,61,62", c("K316_FORCE_FEW=9102", "K316_FORCE_FAIL=62:9103"))
frows <- readTable(file.path(forced$dir, facts$runs))
flog <- file.path(forced$dir, facts$log)
addCheck("forced: the run copy exits 0 (the failures are recorded, not fatal)", identical(as.integer(forced$status), 0L), sprintf("exit status %s", forced$status))
addCheck("forced: the run finished", finished(forced$dir))
if (!is.null(frows)) {
    a61 <- rowsOf(frows, "C0", "61")
    few <- a61[a61$run == 9102, , drop = FALSE]
    rest <- a61[a61$run != 9102, , drop = FALSE]
    key <- function(d) paste0(facts$assays[[1L]], ".", d, ".status")
    addCheck("forced: run 9102's arm 61 row is completed (`ok`) with D3 and D4 `not_computable`",
        nrow(few) == 1L && identical(few$status, "ok") && identical(valueOf(few$dg_status, key("d3")), "not_computable") && identical(valueOf(few$dg_status, key("d4")), "not_computable"),
        if (nrow(few)) paste(few$status, few$dg_status) else "no row")
    addCheck("forced: the other runs' arm 61 rows have D3 `ok`", nrow(rest) == 4L && all(valueOf(rest$dg_status, key("d3")) == "ok"),
        paste(unique(valueOf(rest$dg_status, key("d3"))), collapse = ","))
    target <- frows$run == 9103 & as.character(frows$arm) == "62"
    addCheck("forced: arm 62 of run 9103 is `crashed`", any(target) && all(frows$status[target] == "crashed"), paste(frows$status[target], collapse = ","))
    addCheck("forced: no other row crashed", !any(frows$status[!target] == "crashed"), sprintf("%d other crashed row(s)", sum(frows$status[!target] == "crashed")))
}
addCheck("forced: the failure message is in the log", file.exists(flog) && any(grepl("forced failure", readLines(flog, warn = FALSE))), flog)

# ---- timeout ---------------------------------------------------------------------------------------------------------------
timeout <- runCopy("timeout", "S8", "1,61", "K316_DEADLINE=0.002")
trows <- readTable(file.path(timeout$dir, facts$runs))
addCheck("timeout: the run copy exits 0", identical(as.integer(timeout$status), 0L), sprintf("exit status %s", timeout$status))
addCheck("timeout: the run finished", finished(timeout$dir))
if (!is.null(trows)) {
    a61 <- rowsOf(trows, "S8", "61")
    status_of <- function(d) unlist(lapply(facts$assays, function(assay) valueOf(a61$dg_status, paste0(assay, ".", d, ".status"))))
    addCheck("timeout: every arm 61 row is completed (`ok`) with `timed_out` for D3, D3 with the batch removed and D4",
        nrow(a61) == 5L && all(a61$status == "ok") && all(status_of("d3") == "timed_out") && all(status_of("d3_batch") == "timed_out") && all(status_of("d4") == "timed_out"),
        sprintf("%d rows; row statuses %s; first: %s", nrow(a61), paste(unique(a61$status), collapse = ","), if (nrow(a61)) a61$dg_status[[1L]] else ""))
    addCheck("timeout: the cheap part is not affected (D2 has its status)", nrow(a61) > 0L && !anyNA(status_of("d2")), paste(unique(status_of("d2")), collapse = ","))
}

# ---- unknown cell: a failure at start --------------------------------------------------------------------------------------
unknown <- runCopy("unknown", "NOPE", "1")
text <- if (file.exists(unknown$output)) readLines(unknown$output, warn = FALSE) else character()
addCheck("unknown: a non-zero exit status and the message in the output", !identical(as.integer(unknown$status), 0L) && any(grepl("unknown cell|%in%", text)),
    sprintf("exit status %s", unknown$status))
# ---- the crash lines of the new arms -----------------------------------------------------------------------------------------
# For the diagnosis of an instrument failure: the log lines of arms 61 to 65 that are not refusals, of every part, with
# the digits of their texts masked (no k and no value leaves the runner; a cell, run and arm field is kept as it is).
crash_lines <- unlist(lapply(c("complete", "forced", "timeout"), function(part) {
    path <- file.path(out_dir, part, facts$log)
    if (!file.exists(path)) return(character())
    fields <- strsplit(readLines(path, warn = FALSE), "\t", fixed = TRUE)
    keep <- vapply(fields, function(f) any(f %in% c(as.character(61:65), "all")) && !any(f == "refused"), logical(1L))
    vapply(fields[keep], function(f) paste(c(part, ifelse(nchar(f) > 12L, gsub("[0-9]", "#", f), f)), collapse = "\t"), character(1L))
}))
writeLines(c("part\tline", unique(crash_lines)), file.path(out_dir, sprintf("lifecycle-%s-crashes.tsv", simulator)))
writeChecks()
cat(sprintf("lifecycle %s: %d checks, %d failing\n", simulator, nrow(checks), sum(!checks$pass)))
print(checks[!checks$pass, c("check", "detail")], row.names = FALSE)
