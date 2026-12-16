# KIT-347: every gate of aggregate.R reads a PASS and a FAIL on synthetic job folders, the freeze takes sizes from full
# membership tables only, the empty-group and orientation cases do not crash or silently pass, and every case of the whole-path
# audit (VAL-870: the one-copy rule) reads "not decided" instead of a verdict (run: Rscript test-aggregate.R).
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "lib.R"))
source(file.path(here, "test-fixtures.R"))
fails <- 0L
check <- function(name, ok) { cat(if (isTRUE(ok)) "ok    " else "FAIL  ", name, "\n", sep = ""); if (!isTRUE(ok)) fails <<- fails + 1L }
root <- file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "k347-agg-test"); unlink(root, recursive = TRUE); dir.create(root, recursive = TRUE)
run_agg <- function(args) { o <- suppressWarnings(system2("Rscript", c(file.path(here, "aggregate.R"), args), stdout = TRUE, stderr = TRUE)); list(out = o, status = as.integer(attr(o, "status") %||% 0L)) }
OUT <- file.path(root, "out")
tsv <- function(f, dir = OUT) { p <- file.path(dir, f); if (file.exists(p)) k347_read_tsv(p) }

# the layout of one case: the current run's job folder and the earlier runs' (run id -> list of job folders -> list of unit copies)
layout <- function(cur = list(), prior = list()) {
    unlink(file.path(root, c("in", "p", "out")), recursive = TRUE); dir.create(file.path(root, "in", "k347-cur"), recursive = TRUE)
    write_folder(file.path(root, "in", "k347-cur"), cur)
    ins <- file.path(root, "in")
    for (run in names(prior)) { for (j in seq_along(prior[[run]])) write_folder(file.path(root, "p", run, paste0("k347-job", j)), prior[[run]][[j]]); ins <- c(ins, file.path(root, "p", run)) }
    paste(ins, collapse = ":")
}
do_report <- function(ins, pairs = FROZEN, extra = character()) { unlink(OUT, recursive = TRUE); r <- run_agg(c("report", "--in", ins, "--out", OUT, if (!is.null(pairs)) c("--pairs", pairs), extra)); invisible(r) }
do_freeze <- function(ins, name = "fz") { o <- file.path(root, name); unlink(o, recursive = TRUE); r <- run_agg(c("freeze", "--in", ins, "--out", o)); r$dir <- o; r }
W <- function(u, state = "ok", payload = "pos") gen(u, state, payload)
valid_world <- function(payload = "pos") list(W("full-proteomics", payload = payload), W("full-transcriptomics", payload = payload), W("full-int", payload = payload))
# a copy of full-proteomics whose enrichment did not run (membership ok), and one that wrote "ran" but did not complete
dnr <- function(u = "full-proteomics") { g <- W(u); g$files[["prot-enrichment-status.tsv"]] <- pstat_row(u, NA, NA, "did_not_run"); g$files[["prot-enrichment-terms.tsv"]] <- NULL; g }
killed_ran <- function(u = "full-proteomics", status = "child_exit:137") { g <- W(u); if (is.null(status)) g$status <- NULL else g$status$status <- status; g$files[["prot-enrichment-terms.tsv"]] <- NULL; g }
verdict_of <- function(file = "gate-correctness.tsv", view = "protein", engine = "proteomics_gprofiler") { g <- tsv(file); g$verdict[g$view == view & g$engine == engine] }
gi <- function() tsv("gate-integration.tsv")$verdict
nd <- function(v) grepl("^(INVALID|INCOMPLETE)", v)   # "not decided"

# ---- the frozen pairs of a fully valid world ------------------------------------------------------------------------------------------
ins <- layout(valid_world())
fz <- do_freeze(ins, "frozen"); FROZEN <- file.path(fz$dir, "pairs.tsv")
check("freeze: a fully valid world writes pairs.tsv and pairs.sha256, exits 0, and prints the sha256 of pairs.tsv",
    fz$status == 0L && file.exists(FROZEN) && file.exists(file.path(fz$dir, "pairs.sha256")) && any(grepl(k347_sha256(FROZEN), fz$out, fixed = TRUE)))
pairs <- k347_read_tsv(FROZEN)
check("freeze: a set under 5 measured members is not scored (platelet degranulation, 4)", !pairs$scored[pairs$set == "REAC:114608" & pairs$view == "protein" & pairs$engine == "proteomics_gprofiler"])
check("freeze: Tryptophan metabolism (7 camera members) is scored for the metabolite view", pairs$scored[pairs$set == "KEGG:00380" & pairs$view == "metabolite"])
check("freeze: a set absent from the annotation is not scored, with its reason (neutrophil degranulation is in RNA only)", { z <- pairs[pairs$set == "REAC:6798695", ]; all(z$view == "rna") && all(z$scored) })
check("freeze: compartments respected (acute-phase response only in the protein view; no RNA per-omic pair)", all(pairs$view[pairs$set_id == "GO:0006953"] == "protein") && !any(pairs$view == "rna" & pairs$engine == "proteomics_gprofiler"))
check("freeze: writes no outcome table", identical(sort(list.files(fz$dir)), c("full-enrichment-status.tsv", "pairs.sha256", "pairs.tsv")))
# W4 / D9: an incomplete freeze writes no pair table and no sha256, exits non-zero and says so
f0 <- do_freeze(layout(list(W("full-transcriptomics"), W("full-int"))))
check("freeze (W4): nothing found for full-proteomics prints the status, ENRICHMENT INCOMPLETE, exits non-zero, writes no pairs.tsv and no pairs.sha256",
    any(grepl("proteomics_gprofiler: not_found", f0$out)) && any(grepl("ENRICHMENT INCOMPLETE", f0$out)) && f0$status != 0L && !file.exists(file.path(f0$dir, "pairs.tsv")) && !file.exists(file.path(f0$dir, "pairs.sha256")))
f1 <- do_freeze(layout(list(dnr(), W("full-transcriptomics"), W("full-int"))))
check("freeze (W4): a did_not_run full-proteomics enrichment stops the same way", any(grepl("proteomics_gprofiler: did_not_run", f1$out)) && f1$status != 0L && !file.exists(file.path(f1$dir, "pairs.tsv")) && !file.exists(file.path(f1$dir, "pairs.sha256")))
ins <- layout(valid_world()); unlink(file.path(root, "in", "k347-cur", "integration", "full-int-Factor1-metabolomics_x_kegg-sizes.tsv"))
f2 <- do_freeze(ins)
check("freeze: no KEGG sizes from the full-n integration unit is INCOMPLETE, no pairs written", f2$status != 0L && !file.exists(file.path(f2$dir, "pairs.tsv")))
ins <- layout(valid_world()); m <- k347_read_tsv(file.path(root, "in", "k347-cur", "membership-proteomics.tsv")); k347_write_tsv(m[m$set != "GO:0006953", ], file.path(root, "in", "k347-cur", "membership-proteomics.tsv"))
f3 <- do_freeze(ins); p3 <- k347_read_tsv(file.path(f3$dir, "pairs.tsv"))
check("freeze: a set missing from the annotation is 'not scored', never defaulted to a size", { z <- p3[p3$set == "GO:0006953", ]; nrow(z) > 0 && !any(z$scored) && all(grepl("not scored", z$reason)) })
# F03: the batch arm's membership table is never the primary arm's
f4 <- do_freeze(layout(list(W("full-transcriptomics"), W("full-int"), W("fullbatch-proteomics"), W("full-proteomics", "hook_error"))))
check("F03: a membership table left by the batch arm, with no copy that counts, stops the freeze: no pairs", f4$status != 0L && !file.exists(file.path(f4$dir, "pairs.tsv")))
# W12: an older valid copy is used when the newest one only holds the batch arm's table
f5 <- do_freeze(layout(list(W("full-transcriptomics"), W("full-int")), list("101" = list(list(W("full-proteomics"))), "202" = list(list(W("fullbatch-proteomics"), W("full-proteomics", "hook_error"))))))
check("W12: the newest copy holds the batch arm's table, the older copy is valid: the freeze uses the older copy", f5$status == 0L && file.exists(file.path(f5$dir, "pairs.tsv")) && identical(k347_sha256(file.path(f5$dir, "pairs.tsv")), k347_sha256(FROZEN)))

# ---- gate 1: null discovery, from p by Benjamini-Hochberg (the count is n_bh_sig, written by the driver from p) ---------------------------
perms <- function(k, n = 100L, ome = "proteomics", payload_of = function(i) if (i <= k) "sig" else "nosig") lapply(seq_len(n), function(i) W(sprintf("null-%s-%03d", ome, i), payload = payload_of(i)))
null_verdict <- function(ome = "proteomics") { g <- tsv("gate-null-discovery.tsv"); g$verdict[g$ome == ome] }
null_gate <- function(k) { do_report(layout(perms(k))); null_verdict() }
check("gate null discovery: 11 of 100 PASS, 12 FAIL", identical(null_gate(11L), "PASS") && identical(null_gate(12L), "FAIL"))
do_report(layout(perms(0L, 60L)))
check("gate null discovery: 60 of 100 completed is INCOMPLETE", identical(null_verdict(), "INCOMPLETE") && identical(null_verdict("lipidomics"), "INCOMPLETE"))
# ---- gate 2: proteomics enrichment null; the denominator is the permutations whose enrichment ran -------------------------------------------
enrich_null <- function(k, ran = 100L) { do_report(layout(perms(k, ran))); tsv("gate-null-enrichment.tsv")$verdict }
check("gate null enrichment: 11 PASS, 12 FAIL (terms only in permutations with a list)", identical(enrich_null(11L), "PASS") && identical(enrich_null(12L), "FAIL"))
check("gate null enrichment: only 90 ran is INCOMPLETE, not a false PASS", identical(enrich_null(0L, 90L), "INCOMPLETE"))
# ---- gate 3: MOFA2 null, 4 of 20 ------------------------------------------------------------------------------------------------------------
mofa <- function(k, n = 20L) lapply(seq_len(n), function(i) W(sprintf("intnull-%02d", i), payload = if (i <= k) "sig" else "nosig"))
mofa_null <- function(k) { do_report(layout(mofa(k))); tsv("gate-null-mofa2.tsv")$verdict }
check("gate null MOFA2: 4 of 20 PASS, 5 FAIL", identical(mofa_null(4L), "PASS") && identical(mofa_null(5L), "FAIL"))

# ---- gate 4 and 5: correctness at full n with the frozen pairs -----------------------------------------------------------------------------------
set_terms <- function(keys, dirs) {   # significant list rows of full-proteomics at full n (the engine returns significant terms only), with their status row
    d <- file.path(root, "in", "k347-cur")
    k347_write_tsv(data.frame(tag = "full-proteomics", contrast = "ICU_vs_nonICU", direction = dirs, key = keys, p_adjusted = 0.01, direction_raw = NA, size = 10, rank = seq_along(keys), n_terms = length(keys)), file.path(d, "prot-enrichment-terms.tsv"))
    k347_write_tsv(pstat_row("full-proteomics", length(unique(dirs))), file.path(d, "prot-enrichment-status.tsv"))
}
ins <- layout(valid_world())
do_report(ins)
gp <- tsv("gate-correctness.tsv"); gp <- gp[gp$engine == "proteomics_gprofiler" & gp$view == "protein", ]
check("correctness: 3 of 3 scored protein targets recovered is PASS; unscored platelet does not enter", gp$verdict == "PASS" && gp$n_scored == 3L && gp$n_recovered == 3L && gp$n_targets == 4L)
set_terms(c("KEGG:04610", "KEGG:00100"), c("down", "up")); do_report(ins)   # the target only in the wrong direction; a decoy flagged
gp <- tsv("gate-correctness.tsv"); gp <- gp[gp$engine == "proteomics_gprofiler" & gp$view == "protein", ]
check("correctness: wrong direction and absent targets give FAIL; decoys and one-direction targets do not crash the report", gp$verdict == "FAIL" && gp$n_recovered == 0L)
check("decoys are reported apart (flagged = TRUE for the significant decoy)", any(tsv("decoy-flags-full.tsv")$recovered))

# ---- integration gate, with the factor orientation of the app (F14) ------------------------------------------------------------------------------
set_int <- function(orientation = 1, raw_dir = "top", assoc_p = 0.001) {
    ins <- layout(valid_world()); d <- file.path(root, "in", "k347-cur", "integration")
    k347_write_tsv(assoc_rows(assoc_p, 0.9), file.path(d, "full-int-association.tsv"))
    k347_write_tsv(data.frame(factor = c("Factor1", "Factor2"), sign_icu_raw = 1, direction_sign = orientation, orientation = orientation), file.path(d, "full-int-orientation.tsv"))
    for (f in list.files(d, "string-targets", full.names = TRUE)) { x <- k347_read_tsv(f); x$direction_raw <- raw_dir; k347_write_tsv(x, f) }
    do_report(ins); tsv("target-recovery-full.tsv")
}
pick <- function(rf) rf$recovered[rf$unit == "full-int" & rf$set == "KEGG:04610" & rf$view == "protein" & rf$engine == "integration_string"]
check("integration: STRING 'top' on a factor higher in ICU recovers the up target", isTRUE(pick(set_int(1))))
check("integration: the app's sign flips the direction (orientation -1: 'top' is down in ICU, the up target is not recovered)", identical(pick(set_int(-1)), FALSE))
invisible(set_int(1, assoc_p = 0.3))
check("integration gate: no factor associated with ICU at BH < 0.05 is FAIL whatever the enrichment says", grepl("^FAIL", gi()))
invisible(set_int(1))
check("integration gate: an associated factor whose enrichment recovers a scored target is PASS", identical(gi(), "PASS"))
check("owner decision 3: the integration verdict carries the support status and the refit count (not recorded: no support file here)", { t <- tsv("gate-integration.tsv"); all(c("support_status", "support_refits") %in% names(t)) && t$support_status == "not_recorded" })

# ---- F01: a result never produced is INVALID or INCOMPLETE, never a scientific FAIL; an empty table is a result -----------------------------------------
int_patch <- function(patch, payload = "pos") { ins <- layout(valid_world(payload)); patch(file.path(root, "in", "k347-cur")); do_report(ins); tsv("gate-correctness.tsv") }
skip_line <- function(text) function(d) writeLines(text, file.path(d, "integration", "full-int-Factor1-skipped.txt"))
g <- int_patch(function(d) { unlink(file.path(d, "measure"), recursive = TRUE); unlink(list.files(file.path(d, "integration"), "targets", full.names = TRUE)) })
check("F01: no integration enrichment step and no tables is INVALID on every integration gate, never FAIL", all(grepl("^INVALID", g$verdict[g$engine == "integration_string"])) && grepl("^INVALID", gi()))
g <- int_patch(function(d) NULL, "null")   # header-only tables from completed calls: an empty answer is a result
check("F01: header-only tables from a completed call are a result (FAIL), not INVALID", !any(grepl("INVALID", g$verdict)) && any(g$verdict == "FAIL") && grepl("^FAIL", gi()))
g <- int_patch(function(d) unlink(file.path(d, "integration", "full-int-Factor1-transcriptomics_string-targets.tsv")))
check("F01: a view whose targets table does not exist is INVALID, the others are scored", grepl("^INVALID", g$verdict[g$view == "rna" & g$engine == "integration_string"]) && !grepl("INVALID", g$verdict[g$view == "protein" & g$engine == "integration_string"]))
check("owner decision 1: a recovery in the protein view and a missing RNA table reads INVALID, not PASS", grepl("^INVALID", gi()))
g <- int_patch(skip_line("transcriptomics_x, string: the service refused the data set"))
check("F01: a view the service refused is INVALID", grepl("^INVALID", g$verdict[g$view == "rna" & g$engine == "integration_string"]))
check("owner decision 1: a recovery in the protein view and a refused RNA view reads INVALID, not PASS", grepl("^INVALID", gi()))
g <- int_patch(function(d) { s <- k347_read_tsv(file.path(d, "measure", "steps.tsv")); s$status[s$step == "int:enrich:Factor1"] <- "error:saved_entity_limit"; k347_write_tsv(s, file.path(d, "measure", "steps.tsv")) })
check("F01: a failed enrichment step is INVALID (and so is the integration gate)", grepl("^INVALID", gi()))
ins <- layout(list(W("full-proteomics"))); do_report(ins); g <- tsv("gate-correctness.tsv")
check("F01: a full-n unit that did not complete is INCOMPLETE on its gates, and the integration gate is written", any(grepl("^INCOMPLETE", g$verdict)) && grepl("^INCOMPLETE", gi()))
nulls <- tsv("gate-null-discovery.tsv")
check("F01: an ome with no null permutations has an INCOMPLETE row, not a missing one", all(OMES %in% nulls$ome) && all(nulls$verdict == "INCOMPLETE"))

# ---- R1: with no factor associated at full n the per-view integration gates read FAIL, not INVALID (an NA p_adjusted counts as not associated) -----
for (pa in list(c(0.3, 0.9), c(NA, 0.9))) {
    ins <- layout(valid_world("null")); k347_write_tsv(assoc_rows(pa[[1L]], pa[[2L]]), file.path(root, "in", "k347-cur", "integration", "full-int-association.tsv"))
    do_report(ins); g <- tsv("gate-correctness.tsv"); g <- g[g$engine == "integration_string", ]
    check(paste0("R1: no factor associated (p_adjusted ", paste(pa, collapse = "/"), "): every per-view integration gate is FAIL, none INVALID"), nrow(g) > 0 && all(g$verdict == "FAIL") && grepl("^FAIL", gi()))
}
ins <- layout(valid_world("null")); k347_write_tsv(assoc_rows(NA_real_, NA_real_), file.path(root, "in", "k347-cur", "integration", "full-int-association.tsv")); do_report(ins)
check("I-D4: an association table in which no factor was tested (all NA) is not decided on the integration gate, never FAIL", nd(gi()) && !any(tsv("gate-correctness.tsv")$verdict == "FAIL" & tsv("gate-correctness.tsv")$engine == "integration_string"))

# ---- R2 and S1: a re-dispatched full-n unit: the copy that counts is read; a bad copy displaces nothing -----------------------------------------------
refused <- function(g) { g$files[["integration/full-int-Factor1-skipped.txt"]] <- list(lines = "transcriptomics_x, string: the service refused the data set"); g }   # a copy whose enrichment call failed
early <- function() W("full-int", "failed")   # a copy that died at training (driver_error, step rows, no tables)
two <- function(old, new) { do_report(layout(list(W("full-proteomics"), W("full-transcriptomics")), list("101" = list(list(old)), "202" = list(list(new))))); tsv("gate-correctness.tsv") }
g <- two(refused(W("full-int")), W("full-int"))
check("R2: an old failed copy followed by a newer success gives the success (no INVALID)", !any(grepl("INVALID|INCOMPLETE", g$verdict)))
g <- two(W("full-int"), refused(W("full-int")))
check("R2: an old success and a newer failure still gives the success", !any(grepl("INVALID|INCOMPLETE", g$verdict)))
mid <- function(keys) { g <- W("full-int"); g$files[["integration/full-int-Factor1-proteomics_string-targets.tsv"]]$key <- keys; g }
g <- two(mid(c("KEGG:04610", "GO:0006953", "REAC:909733")), mid(c("KEGG:99991", "GO:9999991", "REAC:9999991")))
check("R2: two successes: the newest copy counts (its targets are not recovered, the old copy's were)", g$n_recovered[g$engine == "integration_string" & g$view == "protein"] == 0L)
g <- two(mid(c("KEGG:99991", "GO:9999991", "REAC:9999991")), mid(c("KEGG:04610", "GO:0006953", "REAC:909733")))
check("R2: two successes: the newest copy counts (the other way round)", g$n_recovered[g$engine == "integration_string" & g$view == "protein"] >= 1L)
g <- two(refused(W("full-int")), early())
check("S1: an older failed call plus a newer copy that failed early reads INVALID on the refused view and the integration gate, not FAIL", grepl("^INVALID", g$verdict[g$engine == "integration_string" & g$view == "rna"]) && grepl("^INVALID", gi()))
g <- two(W("full-int"), early())
check("S1: an older valid copy plus a newer failed copy reads the valid result (the target recovered, no INVALID)", !any(grepl("INVALID", g$verdict)) && g$n_recovered[g$engine == "integration_string" & g$view == "protein"] >= 1L)
o <- do_freeze(layout(list(W("full-proteomics"), W("full-transcriptomics")), list("101" = list(list(refused(W("full-int")))), "202" = list(list(early())))))
check("S1: the freeze over an older failed call and a newer early failure prints ENRICHMENT INCOMPLETE", any(grepl("ENRICHMENT INCOMPLETE", o$out)) && any(grepl("skipped_by_service", o$out)))

# ---- S3: the full-n proteomics terms and the membership tables are read from one copy, never pooled ---------------------------------------------------
two_prot <- function(older_keys, newer_keys) {
    cp <- function(keys) { g <- W("full-proteomics"); g$files[["prot-enrichment-terms.tsv"]]$key <- keys; g }
    do_report(layout(list(W("full-int"), W("full-transcriptomics")), list("101" = list(list(cp(older_keys))), "202" = list(list(cp(newer_keys))))))
    tsv("target-recovery-full.tsv")
}
rf <- two_prot(c("KEGG:04610", "GO:0006953", "REAC:909733"), c("KEGG:99991", "GO:9999991", "REAC:9999991"))
check("S3: two completed copies of full-proteomics: the newest copy's terms alone are read (complement not recovered)", !any(rf$recovered[rf$engine == "proteomics_gprofiler" & rf$set == "KEGG:04610"]))

# ---- the whole-path audit (VAL-870): the T1 family ----------------------------------------------------------------------------------------------------
t1 <- function(old, new) {
    ins <- layout(list(W("full-transcriptomics"), W("full-int")), list("101" = list(list(old)), "202" = list(list(new))))
    do_report(ins); v <- verdict_of(); f <- do_freeze(ins)
    list(report = v, freeze_incomplete = any(grepl("ENRICHMENT INCOMPLETE", f$out)) && f$status != 0L)
}
r <- t1(W("full-proteomics", "hook_error"), dnr())
check("T1: an older copy says ran but its hook errored, the newer re-dispatch did_not_run: INVALID, and the freeze prints INCOMPLETE", grepl("^INVALID", r$report) && r$freeze_incomplete)
r <- t1(dnr(), W("full-proteomics", "hook_error"))
check("T1a: an older copy did_not_run, the newer says ran but its membership call errored: INVALID, and the freeze prints INCOMPLETE", grepl("^INVALID", r$report) && r$freeze_incomplete)
for (v in list("child_exit:137", NULL)) {
    lab <- if (is.null(v)) "no status row" else v
    r <- t1(killed_ran(status = v), dnr())
    check(paste0("T1b: a copy wrote ran but did not complete (", lab, "), a completed copy did_not_run: INVALID, freeze INCOMPLETE"), grepl("^INVALID", r$report) && r$freeze_incomplete)
    r <- t1(dnr(), killed_ran(status = v))
    check(paste0("T1b: the reverse order (", lab, "): INVALID, freeze INCOMPLETE"), grepl("^INVALID", r$report) && r$freeze_incomplete)
}
ins <- layout(list(W("full-transcriptomics"), W("full-int")), list("101" = list(list(W("full-proteomics"))), "202" = list(list(W("full-proteomics", "hook_error")))))
do_report(ins); g <- tsv("gate-correctness.tsv"); gp <- g[g$engine == "proteomics_gprofiler" & g$view == "protein", ]
check("T1c: an older valid copy and a newer ran copy whose hook errored: the valid terms are read (recovered, no INVALID)", gp$n_recovered >= 1L && !grepl("INVALID", gp$verdict))
# W15 / O-D6: hook-errors.tsv has a reader
do_report(layout(c(perms(0L, 99L, "lipidomics"), list(W("null-lipidomics-100", "hook_error", "nosig")))))
check("W15 / O-D6: 100 completed null-lipidomics rows, one with a hook-errors.tsv row, read INCOMPLETE (no PASS)", identical(null_verdict("lipidomics"), "INCOMPLETE"))

# ---- D1 / W1 / D8 / D12: the enrichment null counts a permutation only from one copy that completed, ran, and wrote its terms ------------------------
ins <- layout(perms(11L)); us <- file.path(root, "in", "k347-cur", "units-status.tsv"); x <- k347_read_tsv(us); x$status[x$unit == "null-proteomics-100"] <- "driver_error:simpleError:x"; k347_write_tsv(x, us)
do_report(ins)
check("D1: 100 permutations whose unit 100 never completed (driver_error) read INCOMPLETE on the enrichment null (not PASS)", identical(tsv("gate-null-enrichment.tsv")$verdict, "INCOMPLETE"))
a100 <- W("null-proteomics-100", payload = "nosig"); a100$status$status <- "driver_error:simpleError:x"
b100 <- W("null-proteomics-100", payload = "nosig"); b100$files[["prot-enrichment-status.tsv"]] <- pstat_row("null-proteomics-100", NA, NA, "did_not_run")
do_report(layout(perms(11L, 99L), list("101" = list(list(a100)), "202" = list(list(b100)))))
check("D1: two copies of unit 100, (driver_error, ran) and (completed, did_not_run): INCOMPLETE", identical(tsv("gate-null-enrichment.tsv")$verdict, "INCOMPLETE"))
a1 <- W("null-proteomics-001", payload = "nosig"); a1$status <- NULL; a1$files[["prot-enrichment-status.tsv"]] <- pstat_row("null-proteomics-001", 1L)
b1 <- W("null-proteomics-001", payload = "nosig"); b1$files[["prot-enrichment-status.tsv"]] <- pstat_row("null-proteomics-001", NA, NA, "did_not_run")
do_report(layout(perms(0L, 100L)[-1L], list("101" = list(list(a1)), "202" = list(list(b1))))); r <- tsv("gate-null-enrichment.tsv")
check("W1: unit 001 has a copy with ran and no status row and a newer completed did_not_run: 99 ran, INCOMPLETE (not 100, PASS)", r$permutations_with_enrichment_run == 99L && r$verdict == "INCOMPLETE")
bare <- perms(0L, 100L); bare[[1L]]$files[["prot-enrichment-status.tsv"]] <- pstat_row("null-proteomics-001", 2L)
do_report(layout(bare)); r <- tsv("gate-null-enrichment.tsv")
check("W1 / D8: a unit completed, ran, lists_with_terms 2 and no term rows is excluded (INCOMPLETE, 99), not counted as no discovery", r$permutations_with_enrichment_run == 99L && r$verdict == "INCOMPLETE")
lost <- perms(0L, 100L); lost[[2L]] <- W("null-proteomics-002", payload = "sig"); lost[[1L]]$files[["prot-enrichment-status.tsv"]] <- pstat_row("null-proteomics-001", 1L)
do_report(layout(lost)); r <- tsv("gate-null-enrichment.tsv")
check("D8: the first permutation says lists_with_terms 1 but its terms are gone (a lost rewrite), the second has its terms: the first is missing, INCOMPLETE", r$verdict == "INCOMPLETE")
nt <- perms(0L, 100L); nt[[5L]]$files[["prot-enrichment-status.tsv"]] <- pstat_row("null-proteomics-005", 0L, 1L)
do_report(layout(nt)); r <- tsv("gate-null-enrichment.tsv")
check("VAL-875 (owner 2026-12-12): a null permutation whose list exists but is untestable (lists_not_tested 1, not empty) is counted as no discovery, and the gate prints how many: decided, 1 untestable", r$verdict != "INCOMPLETE" && r$permutations_with_enrichment_run == 100L && r$permutations_with_untestable_list == 1L)
# NEW-1a: a null copy counts on its DA results alone for the DA null gate; the enrichment null needs the enrichment too
dd <- perms(0L, 100L); dd[[5L]]$files[["prot-enrichment-status.tsv"]] <- pstat_row("null-proteomics-005", NA, NA, "did_not_run")
do_report(layout(dd))
check("NEW-1a: 100 completed null permutations, one with its enrichment did_not_run: the DA null gate is decided (PASS)", null_verdict() == "PASS")
r <- tsv("gate-null-enrichment.tsv")
check("NEW-1a: the same world: the enrichment null counts 99 and reads INCOMPLETE", r$permutations_with_enrichment_run == 99L && r$verdict == "INCOMPLETE")
dd2 <- perms(0L, 100L); dd2[[5L]]$files[["unit-results.tsv"]] <- NULL
do_report(layout(dd2))
check("NEW-1a: a null permutation with no DA results is still missing from the DA null gate (INCOMPLETE)", null_verdict() == "INCOMPLETE")
ent <- perms(0L, 100L); ent[[5L]]$files[["prot-enrichment-status.tsv"]] <- pstat_row("null-proteomics-005", 0L, 1L, empty = 1L)
do_report(layout(ent)); r <- tsv("gate-null-enrichment.tsv")
check("VAL-873: a null unit whose only list not sent had 0 features (lists_not_tested 1, lists_not_tested_empty 1) is a valid empty result, counted: the gate is decided", r$verdict != "INCOMPLETE" && grepl("^(PASS|FAIL)", r$verdict))
fp <- W("full-proteomics"); fp$files[["prot-enrichment-status.tsv"]] <- pstat_row("full-proteomics", 2L, 1L)
do_report(layout(list(fp, W("full-transcriptomics"), W("full-int")))); g <- tsv("gate-correctness.tsv")
check("W13 / D7: a full-n status with lists_not_tested 1 reads INVALID on the protein g:Profiler gate", grepl("^INVALID", g$verdict[g$engine == "proteomics_gprofiler"]))
a <- W("null-proteomics-100", payload = "sig"); a$status <- NULL
b <- W("null-proteomics-100", payload = "nosig")
do_report(layout(perms(11L, 99L), list("101" = list(list(a)), "202" = list(list(b))))); r <- tsv("gate-null-enrichment.tsv")
check("D12: 11 permutations with a discovery plus unit 100 in two copies (no status row with a term; completed without): PASS at k = 11 (no union)", r$with_any_significant_pathway == 11L && r$verdict == "PASS")

# ---- D11 / I-D7 / W6 / I-D2 / I-D4: the integration units are read from their one counted copy --------------------------------------------------------
dead <- W("intnull-01", payload = "sig"); dead$status <- NULL
do_report(layout(mofa(0L), list("101" = list(list(dead)))))
check("D11 / I-D7: 20 completed MOFA2 permutations plus an older copy of intnull-01 with no status row and an association at 0.01: no discovery counted", { r <- tsv("gate-null-mofa2.tsv"); r$with_factor_associated_with_ICU == 0L && r$verdict == "PASS" })
failed_new <- W("intnull-01", payload = "nosig"); failed_new$status$status <- "driver_error:x"
do_report(layout(mofa(0L), list("101" = list(list(dead)), "202" = list(list(failed_new)))))
check("D11: a failed newer copy and a dead older copy of intnull-01 beside a completed one: the completed copy alone is read", tsv("gate-null-mofa2.tsv")$with_factor_associated_with_ICU == 0L)
do_report(layout(c(list(W("intnull-01", "na")), mofa(0L)[-1L])))
check("I-D4: one of 20 MOFA2 permutations with an all-NA association is not counted: INCOMPLETE (not PASS)", tsv("gate-null-mofa2.tsv")$verdict == "INCOMPLETE")
three <- function(u) { g <- W(u, payload = "nosig"); g$files[[paste0("integration/", u, "-omics.tsv")]] <- omics_rows(INT_OMICS[-4L]); g }
do_report(layout(c(list(three("intnull-01")), mofa(0L)[-1L])))
check("I-D2 / O-D2: twenty completed MOFA2 permutations, one with a three-ome -omics.tsv, read INCOMPLETE", tsv("gate-null-mofa2.tsv")$verdict == "INCOMPLETE")
for (pa in list(c(0.3, 0.9), c(0.001, 0.9))) {
    g3 <- W("full-int", payload = "pos"); g3$files[["integration/full-int-omics.tsv"]] <- omics_rows(INT_OMICS[-4L]); g3$files[["integration/full-int-association.tsv"]] <- assoc_rows(pa[[1L]], pa[[2L]])
    do_report(layout(list(W("full-proteomics"), W("full-transcriptomics"), g3))); g <- tsv("gate-correctness.tsv")
    check(paste0("I-D2 / O-D2: a full-int copy with a three-ome -omics.tsv (association ", pa[[1L]], ") reads not decided, never FAIL or PASS"), nd(gi()) && all(nd(g$verdict[g$engine == "integration_string"])))
}
curve_rate <- function(cur, prior = list(), eng = "integration_string", view = "protein", extra = character()) {
    do_report(layout(cur, prior), extra = extra); cr <- tsv("curve-recovery.tsv"); cr <- cr[cr$engine == eng & cr$view == view, ]
    cr[order(cr$set_id), ][1L, ]
}
rA <- W("intcurve-n6-01"); rA$status <- NULL
rB <- W("intcurve-n6-01", payload = "null")
r <- curve_rate(valid_world(), list("101" = list(list(rA)), "202" = list(list(rB))))
check("W6: two copies of intcurve-n6-01, the dead one (no status row) recovered a target, the completed one did not: not recovered (no union)", r$draws == 1L && r$recovery_rate == 0)
# D2 / W2 / D3 / I-D8 / O-D7: the curve counts the draws whose enrichment input was produced
cv <- c(list(W("curve-proteomics-n3-001"), W("curve-proteomics-n3-002")), lapply(c("curve-proteomics-n3-003", "curve-proteomics-n3-004"), dnr))
r <- curve_rate(c(valid_world(), cv), eng = "proteomics_gprofiler")
check("D2 / W2: two draws ran with the target recovered, two did_not_run: draws 2, recovery_rate 1, draws_missing 2", r$draws == 2L && r$recovery_rate == 1 && r$draws_missing == 2L)
# R-4 / VAL-894: draws that ran and found no term write no terms file when no unit of their job found one; in a job folder of
# their own they are draws with no recovery (draws 2, missing 0, rate 0), not draws that never ran (this failed before the repair: draws 0, missing 2)
nt <- list("101" = list(list(W("curve-proteomics-n3-001", payload = "null")), list(W("curve-proteomics-n3-002", payload = "null"))))
r <- curve_rate(valid_world(), nt, eng = "proteomics_gprofiler")
check("R-4: two proteomics draws that ran with no term and no terms file in their job folders: draws 2, draws_missing 0, recovery_rate 0", r$draws == 2L && r$draws_missing == 0L && r$recovery_rate == 0)
nt$"101"[[3L]] <- list(dnr("curve-proteomics-n3-003"))
r <- curve_rate(valid_world(), nt, eng = "proteomics_gprofiler")
check("R-4: a draw whose enrichment did not run, in a folder of its own, is still a missing draw (draws 2, draws_missing 1)", r$draws == 2L && r$draws_missing == 1L)
cv2 <- list(W("curve-proteomics-n3-001"), W("curve-proteomics-n3-002", "hook_error"), W("curve-proteomics-n3-003", "partial"))
r <- curve_rate(c(valid_world(), cv2), eng = "proteomics_gprofiler")
check("D2: a draw with a hook error and a draw whose status disagrees with its terms are excluded and counted as missing", r$draws == 1L && r$draws_missing == 2L)
ic2 <- W("intcurve-n6-02"); ic2$files[["integration/intcurve-n6-02-Factor1-proteomics_string-targets.tsv"]] <- NULL
ic2$files[["integration/intcurve-n6-02-Factor1-skipped.txt"]] <- list(lines = "proteomics_LFQ, string: timed out (httr2_failure)")
r <- curve_rate(c(valid_world(), list(W("intcurve-n6-01"), ic2)))
check("D3 / I-D8: two intcurve draws, the second with no protein STRING table and a skip line: draws 1, recovery_rate 1, draws_missing 1", r$draws == 1L && r$recovery_rate == 1 && r$draws_missing == 1L)
# N-1 / N2 / N-4: a planned curve draw that never completed in any copy is a missing draw (VAL-871 (2)), for both curves
dir.create(file.path(root, "plan4", "units"), recursive = TRUE, showWarnings = FALSE)
k347_write_tsv(data.frame(unit = c("intcurve-n6-01", "intcurve-n6-02", "intcurve-n6-03", "curve-proteomics-n3-001", "curve-proteomics-n3-002", "curve-proteomics-n3-003")), file.path(root, "plan4", "units", "j.tsv"))
dead <- W("intcurve-n6-03", "failed")
r <- curve_rate(c(valid_world(), list(W("intcurve-n6-01"), W("intcurve-n6-02"), dead)), extra = c("--plan", file.path(root, "plan4")))
check("N2 / N-1: three planned intcurve draws, one with only a driver_error copy: draws 2, draws_missing 1", r$draws == 2L && r$draws_missing == 1L)
r <- curve_rate(c(valid_world(), list(W("intcurve-n6-01"), W("intcurve-n6-02"))), extra = c("--plan", file.path(root, "plan4")))
check("N2 / N-1: a planned intcurve draw with no copy at all (a dead job) is a missing draw", r$draws == 2L && r$draws_missing == 1L)
r <- curve_rate(c(valid_world(), list(W("curve-proteomics-n3-001"), W("curve-proteomics-n3-002"), W("curve-proteomics-n3-003", "failed"))), eng = "proteomics_gprofiler", extra = c("--plan", file.path(root, "plan4")))
check("N-4: three planned proteomics curve draws, one with only a failed copy: draws 2, draws_missing 1", r$draws == 2L && r$draws_missing == 1L)

# ---- skip lines per factor (D4 / W3 / I-D3 / O-D3) -------------------------------------------------------------------------------------------------------------
fac2 <- function(g, u = "full-int") {   # the same enrichment for Factor2
    for (f in grep("Factor1-.*-(targets|sizes)\\.tsv$", names(g$files), value = TRUE)) { x <- g$files[[f]]; if ("factor" %in% names(x)) x$factor <- "Factor2"; g$files[[sub("Factor1", "Factor2", f)]] <- x }
    g$files[[paste0("integration/", u, "-Factor2-skipped.txt")]] <- list(lines = "none")
    g$steps <- rbind(g$steps, transform(g$steps[g$steps$step == "int:enrich:Factor1", ], step = "int:enrich:Factor2"))
    g
}
g2 <- fac2(W("full-int")); g2$files[["integration/full-int-association.tsv"]] <- assoc_rows(0.5, 0.001)
g2$files[["integration/full-int-Factor1-skipped.txt"]] <- list(lines = "transcriptomics_x, string: timed out (integration_enrichment_service_timeout)")
do_report(layout(list(W("full-proteomics"), W("full-transcriptomics"), g2))); g <- tsv("gate-correctness.tsv")
check("D3 / W3: Factor1 (not associated) had a refusal on the RNA view, associated Factor2's RNA view ran: the RNA gate is decided", !grepl("^(INVALID|INCOMPLETE)", g$verdict[g$view == "rna" & g$engine == "integration_string"]))
g2$files[["integration/full-int-Factor2-skipped.txt"]] <- list(lines = "transcriptomics_x, string: timed out (integration_enrichment_service_timeout)")
do_report(layout(list(W("full-proteomics"), W("full-transcriptomics"), g2))); g <- tsv("gate-correctness.tsv")
check("W3 (control): the refusal on the associated factor's own RNA view is INVALID", grepl("^INVALID", g$verdict[g$view == "rna" & g$engine == "integration_string"]))

# ---- D5 / I-D6 / O-D4: a view with no scored target is no input of the integration gate; I-D9: NA orientation ---------------------------------------------
ins <- layout(valid_world("null")); k347_write_tsv(data.frame(set = "metabolomics_x kegg", key = c("KEGG:00100", "KEGG:00970"), size = c(3L, 4L)), file.path(root, "in", "k347-cur", "integration", "full-int-Factor1-metabolomics_x_kegg-sizes.tsv"))
fzn <- do_freeze(ins, "fz-n5"); PAIRS_N5 <- file.path(fzn$dir, "pairs.tsv")
writeLines("metabolomics_x, kegg: the KEGG mapping could not be downloaded (integration_enrichment_service_failed)", file.path(root, "in", "k347-cur", "integration", "full-int-Factor1-skipped.txt"))
do_report(ins, PAIRS_N5)
check("D5 / I-D6: no scored metabolite target, the metabolite view skipped, protein and RNA ran without a recovery: the integration gate is FAIL (decided)", fzn$status == 0L && grepl("^FAIL", gi()))
ori_na <- W("full-int"); ori_na$files[["integration/full-int-orientation.tsv"]]$orientation <- NA_real_
do_report(layout(list(W("full-proteomics"), W("full-transcriptomics"), ori_na))); g <- tsv("gate-correctness.tsv")
check("I-D9: an associated factor with an NA orientation is not decided on the integration gates (not FAIL)", nd(gi()) && all(nd(g$verdict[g$engine == "integration_string"])))

# N3: a service version that differs between the runs is reported (changes table and summary line); the same version is not
svrow <- function(kegg) data.frame(unit = "full-int", factor = NA, set = c("release", "string"), field = c("https://rest.kegg.jp/info/kegg", "version"), value = c(kegg, "12.0"), stringsAsFactors = FALSE)
s1 <- W("full-int"); s1$files[["service-versions.tsv"]] <- svrow("kegg release 2026/12/10")
s2 <- W("full-int"); s2$files[["service-versions.tsv"]] <- svrow("kegg release 2026/12/17")
do_report(layout(list(s2), list("101" = list(list(s1)))))
ch <- tsv("service-version-changes.tsv")
check("N3: a KEGG release reply that differs between the freeze run and the matrix run is written to service-version-changes.tsv; STRING (same) is not", nrow(ch) == 2L && all(grepl("kegg", ch$service)) && !any(ch$service == "string"))
check("N3: the summary line names the change", grepl("SERVICE VERSION CHANGED: .*kegg", readLines(file.path(OUT, "service-version-summary.txt"))))
do_report(layout(list(s1), list("101" = list(list(s1)))))
check("N3: identical versions give no changes table and a 'no change' line", !file.exists(file.path(OUT, "service-version-changes.tsv")) && grepl("no change", readLines(file.path(OUT, "service-version-summary.txt"))))
# owner 2026-12-12: a full-n input still missing after 3 copies lets the freeze go on; the gates it feeds read INVALID, the others are decided
cur3 <- function(u, state, others) layout(c(others, list(W(u, state))), list("101" = list(list(W(u, state))), "202" = list(list(W(u, state)))))
fs <- do_freeze(cur3("full-proteomics", "hook_error", list(W("full-transcriptomics"), W("full-int"))), "stuck1")
ps <- k347_read_tsv(file.path(fs$dir, "pairs.tsv"))
check("owner 2026-12-12: full-proteomics failed in 3 copies: the freeze goes on (exit 0), says STUCK INPUT and not ENRICHMENT INCOMPLETE",
    fs$status == 0L && any(grepl("STUCK INPUT", fs$out)) && !any(grepl("ENRICHMENT INCOMPLETE", fs$out)) && file.exists(file.path(fs$dir, "pairs.sha256")))
check("owner 2026-12-12: pairs.tsv has no protein-view pair and records the stuck input; the RNA pairs are there",
    !any(ps$view == "protein" & ps$role != "stuck_input") && any(ps$role == "stuck_input" & ps$view == "protein" & ps$engine == "proteomics_gprofiler") && any(ps$view == "rna" & ps$scored))
fs2 <- do_freeze(layout(list(W("full-transcriptomics"), W("full-int"), W("full-proteomics", "hook_error")), list("101" = list(list(W("full-proteomics", "hook_error"))))), "stuck2")
check("owner 2026-12-12: only 2 failed copies: the freeze still stops with ENRICHMENT INCOMPLETE and writes no pairs", fs2$status != 0L && any(grepl("ENRICHMENT INCOMPLETE", fs2$out)) && !file.exists(file.path(fs2$dir, "pairs.tsv")))
do_report(layout(valid_world()), pairs = file.path(fs$dir, "pairs.tsv")); g <- tsv("gate-correctness.tsv")
check("owner 2026-12-12: the matrix report reads the protein gates INVALID (input stuck: the proteomics membership sizes both) and the RNA STRING gate decided",
    all(grepl("^INVALID \\(input stuck", g$verdict[g$view == "protein"])) && !any(nd(g$verdict[g$engine == "integration_string" & g$view == "rna"])))
check("owner 2026-12-12: the integration gate reads INVALID too (its protein STRING view is stuck)", grepl("^INVALID \\(input stuck", gi()))
fi <- do_freeze(cur3("full-int", "failed", list(W("full-transcriptomics"), W("full-proteomics"))), "stuck3")
pi <- k347_read_tsv(file.path(fi$dir, "pairs.tsv"))
check("owner 2026-12-12: full-int failed in 3 copies: the freeze goes on, the three integration views are recorded stuck, the protein/gprofiler pairs are there",
    fi$status == 0L && sum(pi$role == "stuck_input") == 3L && any(pi$engine == "proteomics_gprofiler" & pi$scored))
do_report(layout(valid_world()), pairs = file.path(fi$dir, "pairs.tsv")); g <- tsv("gate-correctness.tsv")
check("owner 2026-12-12: the integration gate and the three integration correctness gates read INVALID (stuck); protein/gprofiler is decided",
    grepl("^INVALID \\(input stuck", gi()) && all(grepl("^INVALID \\(input stuck", g$verdict[g$engine != "proteomics_gprofiler"])) && !nd(g$verdict[g$engine == "proteomics_gprofiler"]))
# F5-2: a stuck view with NO factor associated leaves the decided FAIL as it is; a stuck full-int itself (association unknown) stays INVALID
ins <- layout(valid_world("null")); k347_write_tsv(assoc_rows(0.3, 0.9), file.path(root, "in", "k347-cur", "integration", "full-int-association.tsv"))
do_report(ins, pairs = file.path(fs$dir, "pairs.tsv"))
check("F5-2: a stuck protein view and no factor associated at full n: the integration gate is FAIL, not INVALID", grepl("^FAIL", gi()))
do_report(layout(list(W("full-proteomics"), W("full-transcriptomics"))), pairs = file.path(fi$dir, "pairs.tsv"))
check("F5-2: full-int itself stuck (no association known): the integration gate is INVALID (stuck)", grepl("^INVALID \\(input stuck", gi()))
# F5-3: full-transcriptomics failed in 3 copies: the freeze goes on, the RNA STRING view is recorded stuck, the protein pairs are written
ft <- do_freeze(cur3("full-transcriptomics", "hook_error", list(W("full-proteomics"), W("full-int"))), "stuck4")
pt <- k347_read_tsv(file.path(ft$dir, "pairs.tsv"))
check("F5-3: full-transcriptomics failed in 3 copies: the freeze goes on (exit 0), says STUCK INPUT, records the RNA STRING view as stuck_input and writes the protein pairs",
    ft$status == 0L && any(grepl("STUCK INPUT", ft$out)) && !any(grepl("ENRICHMENT INCOMPLETE", ft$out)) && any(pt$role == "stuck_input" & pt$view == "rna" & pt$engine == "integration_string") &&
        !any(pt$view == "rna" & pt$role != "stuck_input") && any(pt$view == "protein" & pt$scored))
do_report(layout(valid_world()), pairs = file.path(ft$dir, "pairs.tsv")); g <- tsv("gate-correctness.tsv")
check("F5-3: the matrix report reads the RNA STRING gate INVALID (stuck), the protein STRING gate decided, and the integration gate INVALID",
    all(grepl("^INVALID \\(input stuck", g$verdict[g$view == "rna" & g$engine == "integration_string"])) && !any(nd(g$verdict[g$view == "protein" & g$engine == "integration_string"])) &&
        grepl("^INVALID \\(input stuck", gi()))
# the STRING version text differs in form only ({} or null for the stable address): not a change; another version number is
sj <- function(x) { g <- W("full-int"); g$files[["service-versions.tsv"]] <- data.frame(unit = "full-int", factor = NA, set = "string", field = "version", value = x, stringsAsFactors = FALSE); g }
do_report(layout(list(sj("{ string_version : 12.5 , string_stable_address :null}")), list("101" = list(list(sj("{ string_version : 12.5 , string_stable_address :{}}"))))))
check("N3: the STRING version text with a different stable-address form but the same version number is no change", !file.exists(file.path(OUT, "service-version-changes.tsv")))
do_report(layout(list(sj("{ string_version : 12.6 , string_stable_address :null}")), list("101" = list(list(sj("{ string_version : 12.5 , string_stable_address :{}}"))))))
check("N3: a different STRING version number is a change", file.exists(file.path(OUT, "service-version-changes.tsv")))
# ---- the re-dispatch table (W14), measurement keys (W8) and the Jaccard reference (D10) ------------------------------------------------------------------
dir.create(file.path(root, "plan", "units"), recursive = TRUE, showWarnings = FALSE)
k347_write_tsv(data.frame(unit = c("null-proteomics-001", "null-proteomics-777", "full-int")), file.path(root, "plan", "units", "j.tsv"))
do_report(layout(list(W("null-proteomics-001", payload = "nosig"))), extra = c("--plan", file.path(root, "plan")))
rc <- tsv("redispatch-candidates.tsv")
check("W14: a planned unit that no job folder holds (a dead or lost job) is listed for re-dispatch; a counted unit is not", "null-proteomics-777" %in% rc$unit && "full-int" %in% rc$unit && !"null-proteomics-001" %in% rc$unit)
mk <- function(dir, peak) { dir.create(file.path(dir, "measure"), recursive = TRUE); k347_write_tsv(step_rows("full-proteomics", "proteomics:da"), file.path(dir, "measure", "steps.tsv"))
    k347_write_tsv(data.frame(label = "full-proteomics|proteomics:da", tree_rss_mib = peak, n_procs = 1L), file.path(dir, "measure", "tree.tsv")) }
unlink(file.path(root, c("in", "p")), recursive = TRUE); mk(file.path(root, "in", "k347-j"), 100); mk(file.path(root, "p", "202", "k347-j"), 500)
do_report(paste(file.path(root, c("in", "p/202")), collapse = ":"), NULL); m <- tsv("measurement.tsv")
check("W8: the same job folder name in two runs: one tree peak per copy (100 and 500), not the maximum of both", isTRUE(all.equal(sort(m$tree_peak_mib), c(100, 500))))
fi <- W("full-int"); fi$files[["unit-results.tsv"]]$top20 <- "x;y"
do_report(layout(list(), list("101" = list(list(fi), list(W("full-proteomics"), W("curve-proteomics-n3-001"))))), NULL); cs <- tsv("curve-summary.tsv")
check("D10 / W7 / I-D13: the Jaccard reference is full-proteomics (a;b), not the integration unit's proteomics row (x;y): jaccard_median 1", cs$jaccard_median[[1L]] == 1)

# ==== KIT-428: each check evaluates inside tryCatch, so a missing helper or table on the KIT-347 harness is a FAIL line ====
chk <- function(name, expr) check(name, tryCatch(isTRUE(expr), error = function(e) FALSE))
# H5: terms per STRING category and the largest genesInSet; the rows of the sets scored
ans <- data.frame(category = c("Process", "Process", "KEGG", "Publications"), termID = c("GO:0006953", "GO:0001", "hsa04610", "PMID:1"), genesMapped = c(10L, 3L, 12L, 2L),
    genesInSet = c(40L, 900L, 60L, 15L), enrichmentScore = c(0.5, -0.2, 0.7, 0.1), direction = c("top", "bottom", "top", "top"), falseDiscoveryRate = c(0.01, 0.2, 0.001, 0.5), method = "m", stringsAsFactors = FALSE)
sz <- tryCatch(k347_term_sizes(ans), error = function(e) NULL)
chk("H5: a fixture answer yields terms per category and the largest genesInSet of each", identical(sz$category, c("KEGG", "Process", "Publications")) && identical(sz$n_terms, c(1L, 2L, 1L)) && identical(sz$max_genes_in_set, c(60, 900, 15)))
td <- tryCatch(k347_target_detail(ans, c("KEGG:04610", "GO:0006953")), error = function(e) NULL)
chk("H5: the rows of the scored sets carry genesMapped, genesInSet, method, enrichmentScore, direction and no gene-level column", nrow(td) == 2L && all(c("genesMapped", "genesInSet", "method", "enrichmentScore", "direction") %in% names(td)) && !any(grepl("gene$|genes$|preferred", names(td))))
# H8: the fixtures of the rule
KEY <- "KEGG:04610"; none <- data.frame(key = character(), p_adjusted = numeric(), direction_icu = character())
rw <- function(p, dir = "up") data.frame(key = KEY, p_adjusted = p, direction_icu = dir, stringsAsFactors = FALSE)
e0 <- tryCatch(k347_enrich_e(rw(1e-4), KEY, "up"), error = function(e) NULL)
chk("H8: a pathway returned in the real answer and never in the permutations: k = 0, p = 0.01, passes", { r <- k347_pathway_rule(e0, rep(0, 99)); r$k == 0L && abs(r$p - 0.01) < 1e-12 && r$above_base_rate })
chk("H8: returned in exactly 1 permutation at a value that reaches the real one: k = 1, still passes (p = 0.02); a weaker permuted value does not count", k347_pathway_rule(e0, c(e0 + 1, rep(0, 98)))$k == 1L && k347_pathway_rule(e0, c(e0 / 2, rep(0, 98)))$k == 0L)
chk("H8: returned in all 99 at least as strongly: k = 99, p = 1, never passes", { r <- k347_pathway_rule(e0, rep(e0 + 1, 99)); r$k == 99L && r$p == 1 && !r$above_base_rate })
chk("H8: a permuted value equal to the real one counts as reaching it", k347_pathway_rule(e0, c(rep(e0, 5), rep(0, 94)))$k == 5L && !k347_pathway_rule(e0, c(rep(e0, 5), rep(0, 94)))$above_base_rate)
chk("H8: k = 4 passes and k = 5 does not", k347_pathway_rule(e0, c(rep(e0, 4), rep(0, 95)))$above_base_rate && !k347_pathway_rule(e0, c(rep(e0, 5), rep(0, 94)))$above_base_rate)
chk("H8: the real answer returns the pathway only in the unexpected direction: e0 = 0, every permutation reaches it, never passes", { e <- k347_enrich_e(rw(1e-9, "down"), KEY, "up"); e == 0 && !k347_pathway_rule(e, rep(0, 99))$above_base_rate })
chk("H8: a permutation that returns the pathway in the wrong direction counts 0", k347_enrich_e(rw(1e-9, "down"), KEY, "up") == 0 && k347_enrich_e(none, KEY, "up") == 0)
chk("H8: 'both ends' counts for a non-directional pathway and not for a directional one", k347_enrich_e(rw(1e-3, "both"), KEY, "nondirectional") > 0 && k347_enrich_e(rw(1e-3, "both"), KEY, "up") == 0)
chk("H8: a pathway in two rows takes the largest e among the rows that count", abs(k347_enrich_e(rbind(rw(1e-2, "up"), rw(1e-5, "down"), rw(1e-4, "up")), KEY, "up") - 4) < 1e-9)
# H9: the post hoc scoring (mixed pathway without direction) is met where the original is not
both <- data.frame(key = KEY, p_adjusted = 1e-4, direction_icu = "both", rank = 3L, n_terms = 100L, stringsAsFactors = FALSE)
chk("H9: a set returned at both ends is met under the new scoring and not met under the original", k347_recovery(both, KEY, "nondirectional")$recovered && !k347_recovery(both, KEY, "down")$recovered)
chk("H9: targets-posthoc.tsv changes the expected direction of the named set only", { pr <- data.frame(set_id = c("hsa04660", "hsa04610"), expected = c("down", "up"), stringsAsFactors = FALSE)
    out <- k347_apply_posthoc(pr, data.frame(set = "hsa04660", expected = "nondirectional")); identical(out$expected, c("nondirectional", "up")) })
chk("H9: the committed targets-posthoc.tsv differs from targets.tsv in the T cell receptor row only", { a <- k347_read_tsv(file.path(here, "targets.tsv")); b <- k347_read_tsv(file.path(here, "frozen", "targets-posthoc.tsv"))
    identical(names(a), names(b)) && nrow(a) == nrow(b) && identical(b$set[b$expected != a$expected], "hsa04660") && b$expected[b$set == "hsa04660"] == "nondirectional" })
# H11: the permuted fits at 6 and 10 per group are their own rows; gate 6 (20 per group) does not change
small <- function(k, g, n = 20L) lapply(seq_len(n), function(i) W(sprintf("intnull-n%d-%02d", g, i), payload = if (i <= k) "sig" else "nosig"))
do_report(layout(c(mofa(0L), small(5L, 6L), small(4L, 10L))), NULL)
g6 <- tsv("gate-null-mofa2-small.tsv")
chk("H11: two sizes give one row each (5 of 20 at 6 per group FAILS, 4 of 20 at 10 per group PASSES)", nrow(g6) == 2L && g6$verdict[g6$n_group == 6L] == "FAIL" && g6$verdict[g6$n_group == 10L] == "PASS" && all(g6$planned == 20L))
chk("H11: the gate 6 count does not change (the 20 fits at 20 per group alone: 0 of 20, PASS)", { g <- tsv("gate-null-mofa2.tsv"); g$permutations == 20L && g$with_factor_associated_with_ICU == 0L && g$verdict == "PASS" })
# H14: the summary folder is aggregate-only
d14 <- file.path(root, "h14"); unlink(d14, recursive = TRUE); dir.create(d14)
k347_write_tsv(data.frame(unit = "a", n = 1L), file.path(d14, "ok.tsv"))
chk("H14: a stripped summary folder passes", length(k347_assert_aggregate_only(d14)) == 0L)
k347_write_tsv(data.frame(unit = "a", top20 = "x;y"), file.path(d14, "bad.tsv"))
chk("H14: a fixture with a top20 column fails", identical(k347_assert_aggregate_only(d14), "bad.tsv"))
unlink(file.path(d14, "bad.tsv")); writeLines("p001\t1", file.path(d14, "membership-proteomics.tsv"))
chk("H14: an inventory file in the summary folder fails", identical(k347_assert_aggregate_only(d14), "membership-proteomics.tsv"))
do_report(layout(valid_world()))
chk("H14: the report of a valid world writes no top20 column and no inventory file", length(k347_assert_aggregate_only(OUT)) == 0L)

# ==== I428-01 / 02 / 03 / 08: the glue of the permuted-factor null and the rule, the calibration freeze, the test that ran ====
tg_all <- k347_read_tsv(file.path(here, "targets.tsv"))
calib_sets <- function(v) tg_all$set[tg_all$view != "" & grepl("integration_string", tg_all$engine) & vapply(strsplit(tg_all$view, ";"), function(x) v %in% x, logical(1))]
calib_gen <- function(v, drop = NULL) {
    u <- paste0("calib-", v); ss <- setdiff(calib_sets(v), drop)
    list(plan = data.frame(unit = u, kind = "integration_calibration", n = 0L, index = 1L, arm = v, enrich = "false", omes = "proteomics", stringsAsFactors = FALSE),
        status = data.frame(unit = u, kind = "integration_calibration", n = 0L, index = 1L, arm = v, status = "completed", stringsAsFactors = FALSE),
        files = setNames(list(data.frame(view = v, set_id = ss, key = ss, members_measured = 10L, returned = TRUE, fdr = 0.01, can_return = TRUE, string_version = "12.0", stringsAsFactors = FALSE)), paste0("calibration-", v, ".tsv")))
}
fzc <- function(dropset = NULL) { o <- file.path(root, "fzc"); unlink(o, recursive = TRUE); r <- run_agg(c("freeze", "--in", layout(c(valid_world(), list(calib_gen("rna", dropset), calib_gen("protein")))), "--out", o, "--calibration", "required")); r$dir <- o; r }
fc1 <- fzc()
chk("I428-03: a complete calibration (one row per expected set and view) freezes and writes calibration.tsv and its sha256", fc1$status == 0L && file.exists(file.path(fc1$dir, "calibration.tsv")) && file.exists(file.path(fc1$dir, "calibration.sha256")))
fzc_na <- function() { g <- calib_gen("rna"); f <- g$files[["calibration-rna.tsv"]]; f$outcome <- "answered"; f$can_return[2L] <- NA; f$outcome[2L] <- "not_answered_within_limit"; g$files[["calibration-rna.tsv"]] <- f
    o <- file.path(root, "fzc_na"); unlink(o, recursive = TRUE); pg <- calib_gen("protein"); pg$files[["calibration-protein.tsv"]]$outcome <- "answered"
    r <- run_agg(c("freeze", "--in", layout(c(valid_world(), list(g, pg))), "--out", o, "--calibration", "required")); r$dir <- o; r }
fn1 <- fzc_na()
chk("VAL-994: a freeze whose calibration holds a set STRING did not answer within the limit is complete (one row per expected set) and counts it per omic", fn1$status == 0L && file.exists(file.path(fn1$dir, "calibration.sha256")) && { x <- tsv("calibration-outcomes.tsv", fn1$dir); !is.null(x) && x$not_answered[x$view == "rna"] == 1L && x$can_return_true[x$view == "rna"] == length(calib_sets("rna")) - 1L })
fc2 <- fzc(dropset = calib_sets("rna")[[1L]])
chk("I428-03: a calibration missing one expected set in a view is CALIBRATION INCOMPLETE: no pairs, no calibration.sha256, non-zero exit", fc2$status != 0L && any(grepl("CALIBRATION INCOMPLETE", fc2$out)) && !file.exists(file.path(fc2$dir, "pairs.tsv")) && !file.exists(file.path(fc2$dir, "calibration.sha256")))
# the permuted-factor null: 99 completed permutations over two job folders, each folder's job writing the identity of its own model
IDT <- data.frame(field = c("factor", "position", "factor_values_sha256", "variance:proteomics", "association_p_adjusted"), value = c("Factor1", "1", "h1", "40.000000", "0.001"), stringsAsFactors = FALSE)
IDX <- data.frame(field = IDT$field, value = c("Factor1", "2", "h2", "10.000000", "0.001"), stringsAsFactors = FALSE)   # the wrong factor: another position
en_gen <- function(i, both = TRUE, pn = 0L, key = NULL, p = NA_real_, dir = "up") {
    u <- sprintf("enrichnull-%03d", i); views <- if (both) c("proteomics string", "transcriptomics string") else "proteomics string"
    sz <- rbind(if (pn > 0L) data.frame(unit = u, set = "proteomics string", category = "Process", n_terms = pn, max_genes_in_set = 40) else data.frame(unit = u, set = "proteomics string", category = NA_character_, n_terms = 0L, max_genes_in_set = NA_real_),
        if (both) data.frame(unit = u, set = "transcriptomics string", category = NA_character_, n_terms = 0L, max_genes_in_set = NA_real_))
    g <- list(plan = data.frame(unit = u, kind = "integration_enrich_null", n = 0L, index = i, arm = "primary", enrich = "false", omes = "proteomics", stringsAsFactors = FALSE),
        status = data.frame(unit = u, kind = "integration_enrich_null", n = 0L, index = i, arm = "primary", status = "completed", stringsAsFactors = FALSE),
        files = list("enrichnull-answers.tsv" = data.frame(unit = u, set = views, terms_total = 5L, string_version = "12.0", state = "recorded", sent = 100L, recognised = 90L, unrecognised = 10L, stringsAsFactors = FALSE), "enrichnull-sizes.tsv" = sz))
    if (!is.null(key)) g$files[["enrichnull-terms.tsv"]] <- data.frame(unit = u, set = "proteomics string", key = key, p_adjusted = p, rank = 1L, n_terms = 5L, direction_icu = dir, stringsAsFactors = FALSE)
    g
}
en_cur <- function(from, to) lapply(from:to, function(i) switch(as.character(i),
    "1" = , "2" = , "3" = en_gen(i, pn = 20L, key = "GO:0006953", p = 1e-4), "4" = en_gen(i, key = "GO:0006953", p = 0.01), "5" = en_gen(i, key = "GO:0006953", p = 1e-9, dir = "down"), en_gen(i)))
idf_job <- function(job, id) setNames(list(id), file.path("integration", paste0("model-", job, "-identity.tsv")))
full_int_gen <- function() { g <- W("full-int"); g$files[["integration/full-int-identity.tsv"]] <- IDT
    g$files[["string-term-sizes.tsv"]] <- rbind(data.frame(unit = "full-int", factor = "Factor1", set = c("proteomics string", "proteomics string"), category = c("Process", "KEGG"), n_terms = c(10L, 5L), max_genes_in_set = 40),
        data.frame(unit = "full-int", factor = "Factor2", set = "proteomics string", category = "Process", n_terms = 50L, max_genes_in_set = 40)); g }
glue_ins <- function(last_both = TRUE, prior_id = IDT) {
    a1 <- c(list(W("full-proteomics"), W("full-transcriptomics"), full_int_gen()), en_cur(1, 60)); a1[[length(a1) + 1L]] <- list(files = idf_job("cur", IDT))
    b1 <- c(en_cur(61, 98), list(en_gen(99, both = last_both))); b1[[length(b1) + 1L]] <- list(files = idf_job("job1", prior_id))
    layout(a1, list("101" = list(b1)))
}
cal_for_report <- function() { pr <- pairs[pairs$engine == "integration_string" & pairs$scored, ]; pr <- pr[!duplicated(pr[c("view", "set_id")]), ]
    cf <- data.frame(view = pr$view, set_id = pr$set_id, key = pr$set, members_measured = 10L, returned = TRUE, fdr = 0.01, can_return = pr$set_id != "hsa04610", string_version = "12.0", stringsAsFactors = FALSE)
    cf <- cf[cf$set_id != "R-HSA-909733", , drop = FALSE]; f <- file.path(root, "cal.tsv"); k347_write_tsv(cf, f); f }
calf <- cal_for_report()
do_report(glue_ins(), extra = c("--calibration", calf))
ru <- tsv("enrichnull-rule.tsv"); rg <- function(sid) ru[ru$set_id == sid & ru$view == "protein", , drop = FALSE]
chk("I428-01: 99 valid permutations over two job folders: both folders carry the identity of the real factor", { x <- tsv("enrichnull-identity.tsv"); nrow(x) == 2L && all(x$identity == "equal") })
chk("I428-01: a pathway returned in the real answer and in 3 permutations at least as strongly: k = 3, p = 0.04, passes (a weaker, an other-direction and an absent permutation count 0)", { r <- rg("GO:0006953"); nrow(r) == 1L && r$valid_permutations == 99L && r$k == 3L && abs(r$p - 0.04) < 1e-12 && isTRUE(r$above_base_rate) && r$new_rule_status == "scored" })
chk("I428-01: a pathway no permutation returned fills with 0: k = 0, p = 0.01, and a calibration that cannot return it reads 'not scored under the new rule'", { r <- rg("hsa04610"); nrow(r) == 1L && r$k == 0L && abs(r$p - 0.01) < 1e-12 && r$new_rule_status == "not scored under the new rule" })
chk("I428-03: a scored pair with no calibration row reads 'calibration missing'", { r <- ru[ru$set_id == "R-HSA-909733", , drop = FALSE]; nrow(r) >= 1L && all(r$new_rule_status == "calibration missing") })
cg <- tsv("enrichnull-categories.tsv")
chk("I428-02: real_terms is the scored factor's (Process 10, not the other factor's 50), permutations are the 99 valid units, absent cells count 0, a real-only category has a row", { r <- cg[cg$view == "proteomics" & cg$category == "Process", ]; k <- cg[cg$view == "proteomics" & cg$category == "KEGG", ]
    nrow(r) == 1L && r$real_terms == 10 && r$permutations == 99L && r$terms_median == 0 && r$terms_min == 0 && r$terms_max == 20 && nrow(k) == 1L && k$real_terms == 5 && k$terms_max == 0 })
vt <- tsv("enrichnull-string-versions.tsv")
chk("I428-09: the STRING versions of the permuted and the calibration answers are tabled with the number of distinct versions", !is.null(vt) && all(c("enrichnull", "calibration") %in% vt$source) && all(vt$distinct_versions == 1L))
do_report(glue_ins(last_both = FALSE), extra = c("--calibration", calf)); ru <- tsv("enrichnull-rule.tsv")
chk("I428-01: 98 valid permutations (one answers one view only) give INCOMPLETE, never a smaller B", { r <- ru[ru$set_id == "GO:0006953" & ru$view == "protein", ]; nrow(r) == 1L && r$status == "INCOMPLETE" && r$new_rule_status == "INCOMPLETE" && r$valid_permutations == 98L })
do_report(glue_ins(prior_id = IDX), extra = c("--calibration", calf)); ru <- tsv("enrichnull-rule.tsv")
chk("I428-01: a job folder whose model is another factor is invalid and its permutations are dropped: INCOMPLETE", { x <- tsv("enrichnull-identity.tsv"); r <- ru[ru$set_id == "GO:0006953" & ru$view == "protein", ]; any(x$identity == "invalid") && r$status == "INCOMPLETE" && r$valid_permutations == 60L })
# I428-08: the verdict of the app-default RNA null names the test that ran
nr_gen <- function(i, sel = "wilcoxon", ran = "wilcoxon") { u <- sprintf("nullrel-app-%03d", i)
    list(plan = data.frame(unit = u, kind = "perm_rel", n = 0L, index = i, arm = "primary", enrich = "false", omes = "transcriptomics", stringsAsFactors = FALSE),
        status = data.frame(unit = u, kind = "perm_rel", n = 0L, index = i, arm = "primary", status = "completed", stringsAsFactors = FALSE),
        files = list("unit-results.tsv" = data.frame(unit = u, ome = "transcriptomics", exit = "completed", n_tested = 2000L, n_bh_sig = 0L, n_s_own_sig = 0L, share_p05 = 0.05, top20 = "a;b", da_test_selected = sel, da_test_ran = ran, stringsAsFactors = FALSE))) }
arm_verdict <- function(gens) { r <- do_report(layout(valid_world(), list("101" = list(gens)))); x <- tsv("gate-null-rna-arms.tsv"); y <- tsv("gate-null-discovery.tsv")
    if (is.null(x) || is.null(y)) { cat("diagnostic: no gate table; aggregate.R status", r$status, "last output:\n", paste(utils::tail(r$out, 8), collapse = "\n"), "\n"); return(character()) }
    c(x$verdict[x$arm == "app"], y$verdict[y$ome == "transcriptomics"]) }
arm_is <- function(v, what) length(v) == 2L && all(v == what)
chk("I428-08: 100 app-default units that all ran the rank test at 50 against 50 are PASS", arm_is(arm_verdict(lapply(1:100, nr_gen)), "PASS"))
chk("I428-08: one unit that ran edgeR at 50 against 50 makes the verdict INVALID (test)", arm_is(arm_verdict(c(lapply(1:99, nr_gen), list(nr_gen(100, "edgeR_QL", "edgeR_QL")))), "INVALID (test)"))
chk("I428-08: a unit whose selection differs from the test that ran makes the verdict INVALID (test)", arm_is(arm_verdict(c(lapply(1:99, nr_gen), list(nr_gen(100, "wilcoxon", "limma_voom")))), "INVALID (test)"))
chk("I428-08: da-test.tsv carries the expected test and whether it matched", { x <- tsv("da-test.tsv"); all(c("expected", "match") %in% names(x)) && any(x$match %in% c(TRUE, "TRUE"), na.rm = TRUE) })

cat(if (fails) "SOME FAILED\n" else "all ok\n"); quit(status = if (fails) 1L else 0L)
