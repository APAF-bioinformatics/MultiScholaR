# KIT-347: every gate of aggregate.R reads a PASS and a FAIL on synthetic job folders, the freeze takes sizes from full
# membership tables only, and the empty-group and orientation cases do not crash or silently pass (run: Rscript test-aggregate.R).
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "lib.R"))
fails <- 0L
check <- function(name, ok) { cat(if (isTRUE(ok)) "ok    " else "FAIL  ", name, "\n", sep = ""); if (!isTRUE(ok)) fails <<- fails + 1L }
root <- file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "k347-agg-test"); unlink(root, recursive = TRUE)
agg <- function(args) suppressWarnings(system2("Rscript", c(file.path(here, "aggregate.R"), args), stdout = TRUE, stderr = TRUE))
fresh_job <- function(name = "j1") { d <- file.path(root, "in", name); dir.create(file.path(d, "integration"), recursive = TRUE); d }
verdict <- function(file, col = "verdict") k347_read_tsv(file.path(root, "out", file))[[col]]
reset <- function() { unlink(root, recursive = TRUE); fresh_job() }
report <- function(extra = character()) invisible(agg(c("report", "--in", file.path(root, "in"), "--out", file.path(root, "out"), extra)))

null_verdict <- function(ome = "proteomics") { g <- k347_read_tsv(file.path(root, "out", "gate-null-discovery.tsv")); g$verdict[g$ome == ome] }
# ---- gate 1: null discovery, from p by Benjamini-Hochberg (the count is n_bh_sig, written by the driver from p) -----------------
null_gate <- function(k) {
    d <- reset(); u <- sprintf("null-proteomics-%03d", 1:100)
    k347_write_tsv(data.frame(unit = u, ome = "proteomics", exit = "completed", n_tested = 2000L, n_bh_sig = c(rep(1L, k), rep(0L, 100L - k)), n_s_own_sig = 0L, share_p05 = 0.05, top20 = "a;b"), file.path(d, "unit-results.tsv"))
    k347_write_tsv(data.frame(unit = u, kind = "perm", n = 0L, index = 1:100, arm = "primary", status = "completed"), file.path(d, "units-status.tsv"))
    report(); null_verdict()
}
check("gate null discovery: 11 of 100 PASS, 12 FAIL", identical(null_gate(11L), "PASS") && identical(null_gate(12L), "FAIL"))
d <- reset(); u <- sprintf("null-proteomics-%03d", 1:60)
k347_write_tsv(data.frame(unit = u, ome = "proteomics", exit = "completed", n_tested = 2000L, n_bh_sig = 0L, n_s_own_sig = 0L, share_p05 = 0.05, top20 = "a"), file.path(d, "unit-results.tsv"))
k347_write_tsv(data.frame(unit = u, kind = "perm", n = 0L, index = 1:60, arm = "primary", status = "completed"), file.path(d, "units-status.tsv"))
report()
check("gate null discovery: 60 of 100 completed is INCOMPLETE", identical(null_verdict(), "INCOMPLETE") && identical(null_verdict("lipidomics"), "INCOMPLETE"))

# ---- gate 2: proteomics enrichment null; the denominator is the permutations whose enrichment ran ------------------------------
enrich_null <- function(k, ran = 100L) {
    d <- reset(); u <- sprintf("null-proteomics-%03d", seq_len(ran))
    k347_write_tsv(data.frame(unit = u, ome = "proteomics", exit = "completed", n_tested = 2000L, n_bh_sig = 0L, n_s_own_sig = 0L, share_p05 = 0.05, top20 = "a"), file.path(d, "unit-results.tsv"))
    k347_write_tsv(data.frame(unit = u, kind = "perm", n = 0L, index = seq_len(ran), arm = "primary", status = "completed"), file.path(d, "units-status.tsv"))
    k347_write_tsv(data.frame(unit = u, status = "ran", lists_with_terms = 0L, lists_not_tested = 0L), file.path(d, "prot-enrichment-status.tsv"))
    if (k > 0) k347_write_tsv(data.frame(tag = u[seq_len(k)], contrast = "c", direction = "up", key = "GO:1", p_adjusted = 0.01, direction_raw = NA, size = 10, rank = 1L, n_terms = 1L), file.path(d, "prot-enrichment-terms.tsv"))
    report(); verdict("gate-null-enrichment.tsv")
}
check("gate null enrichment: 11 PASS, 12 FAIL (terms only in permutations with a list)", identical(enrich_null(11L), "PASS") && identical(enrich_null(12L), "FAIL"))
check("gate null enrichment: only 90 ran is INCOMPLETE, not a false PASS", identical(enrich_null(0L, 90L), "INCOMPLETE"))

# ---- gate 3: MOFA2 null, 4 of 20 --------------------------------------------------------------------------------------------
mofa_null <- function(k) {
    d <- reset(); u <- sprintf("intnull-%02d", 1:20)
    k347_write_tsv(data.frame(unit = u, kind = "integration_perm", n = 20L, index = 1:20, arm = "primary", status = "completed"), file.path(d, "units-status.tsv"))
    for (i in 1:20) k347_write_tsv(data.frame(factor = c("Factor1", "Factor2"), p_value = 0.5, p_adjusted = c(if (i <= k) 0.01 else 0.6, 0.7), status = "ok"), file.path(d, "integration", paste0(u[[i]], "-association.tsv")))
    report(); verdict("gate-null-mofa2.tsv")
}
check("gate null MOFA2: 4 of 20 PASS, 5 FAIL", identical(mofa_null(4L), "PASS") && identical(mofa_null(5L), "FAIL"))

# ---- freeze: sizes from full membership tables; an absent set is not scored; a missing table stops; no outcome is written -----------
freeze_inputs <- function(prot_sets, with_cam = TRUE) {
    d <- reset()
    k347_write_tsv(data.frame(tag = "full-proteomics", view = "proteomics", n_background = 5000L, set = prot_sets$set, term_size_in_background = prot_sets$size, source = "KEGG"), file.path(d, "membership-proteomics.tsv"))
    k347_write_tsv(data.frame(tag = "full-transcriptomics", view = "transcriptomics", n_background = 15000L, set = c("KEGG:04660", "REAC:6798695", "REAC:909733", "KEGG:00100", "KEGG:00970", "KEGG:04146"), term_size_in_background = c(80L, 400L, 60L, 40L, 70L, 60L), source = "KEGG"), file.path(d, "membership-transcriptomics.tsv"))
    if (with_cam) k347_write_tsv(data.frame(set = "metabolomics_x kegg", key = c("KEGG:00380", "KEGG:00100"), size = c(7L, 3L)), file.path(d, "integration", "full-int-Factor1-metabolomics_x_kegg-sizes.tsv"))
    k347_write_tsv(data.frame(unit = c("full-proteomics", "full-transcriptomics", "full-int"), kind = c("full", "full", "integration"), n = 0L, index = 1L, arm = "primary", status = "completed"), file.path(d, "units-status.tsv"))
    d
}
ps <- data.frame(set = c("KEGG:04610", "GO:0006953", "REAC:114608", "REAC:909733", "KEGG:00100", "KEGG:00970", "KEGG:04146"), size = c(60L, 90L, 4L, 30L, 20L, 25L, 15L))
invisible(freeze_inputs(ps))
out <- agg(c("freeze", "--in", file.path(root, "in"), "--out", file.path(root, "out")))
pairs <- k347_read_tsv(file.path(root, "out", "pairs.tsv"))
check("freeze: prints the sha256 of pairs.tsv and writes it", any(grepl(k347_sha256(file.path(root, "out", "pairs.tsv")), out, fixed = TRUE)) && file.exists(file.path(root, "out", "pairs.sha256")))
check("freeze: a set under 5 measured members is not scored (platelet degranulation, 4)", !pairs$scored[pairs$set == "REAC:114608" & pairs$view == "protein" & pairs$engine == "proteomics_gprofiler"])
check("freeze: Tryptophan metabolism (7 camera members) is scored for the metabolite view", pairs$scored[pairs$set == "KEGG:00380" & pairs$view == "metabolite"])
check("freeze: a set absent from the annotation is not scored, with its reason (neutrophil degranulation is in RNA only; here absent from protein)",
    { z <- pairs[pairs$set == "REAC:6798695", ]; all(z$view == "rna") && all(z$scored) })
check("freeze: compartments respected (acute-phase response only in the protein view; no RNA per-omic pair)",
    all(pairs$view[pairs$set_id == "GO:0006953"] == "protein") && !any(pairs$view == "rna" & pairs$engine == "proteomics_gprofiler"))
check("freeze: writes no outcome table", identical(sort(list.files(file.path(root, "out"))), c("full-enrichment-status.tsv", "pairs.sha256", "pairs.tsv")))
check("freeze: prints the status of every full-n enrichment call (none found here), with no outcome, and says to re-dispatch", any(grepl("proteomics_gprofiler: not_found", out)) && any(grepl("ENRICHMENT INCOMPLETE", out)))
invisible(freeze_inputs(ps, with_cam = FALSE))
agg(c("freeze", "--in", file.path(root, "in"), "--out", file.path(root, "out2")))
check("freeze: no KEGG sizes from the full-n integration unit stops, no pairs written", !file.exists(file.path(root, "out2", "pairs.tsv")))
invisible(freeze_inputs(ps[ps$set != "GO:0006953", ]))
agg(c("freeze", "--in", file.path(root, "in"), "--out", file.path(root, "out3")))
p3 <- k347_read_tsv(file.path(root, "out3", "pairs.tsv"))
check("freeze: a set missing from the annotation is 'not scored', never defaulted to a size", { z <- p3[p3$set == "GO:0006953", ]; nrow(z) > 0 && !any(z$scored) && all(grepl("not scored", z$reason)) })

# ---- gate 4 and 5: correctness at full n with the frozen pairs ------------------------------------------------------------------
d <- freeze_inputs(ps)
agg(c("freeze", "--in", file.path(root, "in"), "--out", file.path(root, "frozen")))
frozen <- file.path(root, "frozen", "pairs.tsv")
write_prot <- function(keys, dirs) {   # significant list rows at full n (the engine returns significant terms only)
    k347_write_tsv(data.frame(tag = "full-proteomics", contrast = "ICU_vs_nonICU", direction = dirs, key = keys, p_adjusted = 0.01,
        direction_raw = NA, size = 10, rank = seq_along(keys), n_terms = length(keys)), file.path(d, "prot-enrichment-terms.tsv"))
    k347_write_tsv(data.frame(unit = "full-proteomics", kind = "full", n = 0L, index = 1L, arm = "primary", status = "completed"), file.path(d, "units-status.tsv"))
    k347_write_tsv(data.frame(unit = "full-proteomics", status = "ran", lists_with_terms = 2L, lists_not_tested = 0L), file.path(d, "prot-enrichment-status.tsv"))
}
# scored protein per-omic targets: complement (up), acute-phase (up), interferon (nondirectional); platelet is not scored (4 members)
write_prot(c("KEGG:04610", "GO:0006953", "REAC:909733"), c("up", "up", "down"))
report(c("--pairs", frozen))
g <- k347_read_tsv(file.path(root, "out", "gate-correctness.tsv")); gp <- g[g$engine == "proteomics_gprofiler" & g$view == "protein", ]
check("correctness: 3 of 3 scored protein targets recovered is PASS; unscored platelet does not enter", gp$verdict == "PASS" && gp$n_scored == 3L && gp$n_recovered == 3L && gp$n_targets == 4L)
write_prot(c("KEGG:04610", "KEGG:00100"), c("down", "up"))   # the target only in the wrong direction; a decoy flagged
report(c("--pairs", frozen))
g <- k347_read_tsv(file.path(root, "out", "gate-correctness.tsv")); gp <- g[g$engine == "proteomics_gprofiler" & g$view == "protein", ]
check("correctness: wrong direction and absent targets give FAIL; decoys and one-direction targets do not crash the report", gp$verdict == "FAIL" && gp$n_recovered == 0L)
check("decoys are reported apart (flagged = TRUE for the significant decoy)", { dc <- k347_read_tsv(file.path(root, "out", "decoy-flags-full.tsv")); any(dc$recovered) })

# ---- integration gate, with the factor orientation of the app (F14) ----------------------------------------------------------------
int_case <- function(orientation, raw_dir = "top", assoc_p = 0.01) {
    d <- freeze_inputs(ps)
    agg(c("freeze", "--in", file.path(root, "in"), "--out", file.path(root, "frozen")))
    k347_write_tsv(data.frame(unit = "full-int", kind = "integration", n = 0L, index = 1L, arm = "primary", status = "completed"), file.path(d, "units-status.tsv"))
    k347_write_tsv(data.frame(factor = c("Factor1", "Factor2"), p_value = c(assoc_p, 0.5), p_adjusted = c(assoc_p, 0.9), status = "ok"), file.path(d, "integration", "full-int-association.tsv"))
    k347_write_tsv(data.frame(factor = "Factor1", sign_icu_raw = 1, direction_sign = orientation, orientation = orientation), file.path(d, "integration", "full-int-orientation.tsv"))
    k347_write_tsv(data.frame(tag = "full-int", factor = "Factor1", set = "proteomics string", engine = "string", key = "KEGG:04610", p_adjusted = 0.001, direction_raw = raw_dir, size = NA, rank = 3L, n_terms = 200L),
        file.path(d, "integration", "full-int-Factor1-proteomics_string-targets.tsv"))
    report(c("--pairs", file.path(root, "frozen", "pairs.tsv")))
    k347_read_tsv(file.path(root, "out", "target-recovery-full.tsv"))
}
pick <- function(rf) rf$recovered[rf$unit == "full-int" & rf$set == "KEGG:04610" & rf$view == "protein" & rf$engine == "integration_string"]
check("integration: STRING 'top' on a factor higher in ICU recovers the up target", isTRUE(pick(int_case(1))))
check("integration: the app's sign flips the direction (orientation -1: 'top' is down in ICU, the up target is not recovered)", identical(pick(int_case(-1)), FALSE))
invisible(int_case(1, assoc_p = 0.3))
check("integration gate: no factor associated with ICU at BH < 0.05 is FAIL whatever the enrichment says", grepl("^FAIL", verdict("gate-integration.tsv")))
invisible(int_case(1))
check("integration gate: an associated factor whose enrichment recovers a scored target is PASS", identical(verdict("gate-integration.tsv"), "PASS"))


# ---- F01: a result never produced is INVALID or INCOMPLETE, never a scientific FAIL; an empty table is a result -------------------------------
missing_case <- function(prot_status = "did_not_run", step_status = NULL, tables = NULL, skipped = NULL, units = c("full-proteomics", "full-int")) {
    d <- freeze_inputs(ps)
    agg(c("freeze", "--in", file.path(root, "in"), "--out", file.path(root, "frozen")))
    k347_write_tsv(data.frame(unit = units, kind = ifelse(units == "full-int", "integration", "full"), n = 0L, index = 1L, arm = "primary", status = "completed")[seq_along(units), ], file.path(d, "units-status.tsv"))
    if ("full-proteomics" %in% units) k347_write_tsv(data.frame(unit = "full-proteomics", status = prot_status, lists_with_terms = NA_integer_, lists_not_tested = NA_integer_), file.path(d, "prot-enrichment-status.tsv"))
    if ("full-int" %in% units) {
        k347_write_tsv(data.frame(factor = "Factor1", p_value = 0.001, p_adjusted = 0.001, status = "ok"), file.path(d, "integration", "full-int-association.tsv"))
        k347_write_tsv(data.frame(factor = "Factor1", sign_icu_raw = 1, direction_sign = 1, orientation = 1), file.path(d, "integration", "full-int-orientation.tsv"))
    }
    if (!is.null(step_status)) { dir.create(file.path(d, "measure"), showWarnings = FALSE)
        k347_write_tsv(data.frame(job = "j1", context = "full-int", step = "int:enrich:Factor1", status = step_status), file.path(d, "measure", "steps.tsv")) }
    for (t in tables) writeLines("tag\tfactor\tset\tengine\tkey\tp_adjusted\tdirection_raw\tsize\trank\tn_terms", file.path(d, "integration", paste0("full-int-Factor1-", t, "-targets.tsv")))
    if (!is.null(skipped)) writeLines(skipped, file.path(d, "integration", "full-int-Factor1-skipped.txt"))
    report(c("--pairs", file.path(root, "frozen", "pairs.tsv")))
    list(g = k347_read_tsv(file.path(root, "out", "gate-correctness.tsv")), i = verdict("gate-integration.tsv"))
}
all_tables <- c("proteomics_string", "transcriptomics_string", "metabolomics_x_kegg")
r <- missing_case()   # the auditor's probe: proteomics did_not_run, the integration enrichment step and its tables absent
check("F01: proteomics did_not_run and no integration enrichment is INVALID on every gate, never FAIL",
    all(grepl("^INVALID", r$g$verdict[r$g$engine != "NO"])) && !any(grepl("^FAIL", r$g$verdict)) && grepl("^INVALID", r$i))
r <- missing_case("ran", "ok", all_tables)   # the same tables, header only: an empty answer is a result
check("F01: header-only tables from a completed call are a result (FAIL), not INVALID", !any(grepl("INVALID", r$g$verdict)) && any(r$g$verdict == "FAIL") && grepl("^FAIL", r$i))
r <- missing_case("ran", "ok", c("proteomics_string", "metabolomics_x_kegg"))   # the RNA table was never written
check("F01: a view whose targets table does not exist is INVALID, the others are scored", { g <- r$g; grepl("^INVALID", g$verdict[g$view == "rna" & g$engine == "integration_string"]) && !grepl("INVALID", g$verdict[g$view == "protein" & g$engine == "integration_string"]) })
r <- missing_case("ran", "ok", all_tables, skipped = "transcriptomics_x, string: the service refused the data set")
check("F01: a view the service refused is INVALID", grepl("^INVALID", r$g$verdict[r$g$view == "rna" & r$g$engine == "integration_string"]))
r <- missing_case("ran", "error:saved_entity_limit", all_tables)
check("F01: a failed enrichment step is INVALID (and so is the integration gate)", grepl("^INVALID", r$i))
r <- missing_case(units = "full-proteomics")
check("F01: a full-n unit that did not complete is INCOMPLETE on its gates, and the integration gate is written", any(grepl("^INCOMPLETE", r$g$verdict)) && grepl("^INCOMPLETE", r$i))
nulls <- k347_read_tsv(file.path(root, "out", "gate-null-discovery.tsv"))
check("F01: an ome with no null permutations has an INCOMPLETE row, not a missing one", all(c("proteomics", "transcriptomics", "lipidomics", "metabolomics") %in% nulls$ome) && all(nulls$verdict == "INCOMPLETE"))


# ---- R1: with no factor associated at full n the per-view integration gates read FAIL, not INVALID (an NA p_adjusted counts as not associated) ----------
for (pa in list(c(0.3, 0.9), c(NA, 0.9))) {
    d <- freeze_inputs(ps)
    agg(c("freeze", "--in", file.path(root, "in"), "--out", file.path(root, "frozen")))
    k347_write_tsv(data.frame(unit = c("full-proteomics", "full-int"), kind = c("full", "integration"), n = 0L, index = 1L, arm = "primary", status = "completed"), file.path(d, "units-status.tsv"))
    k347_write_tsv(data.frame(unit = "full-proteomics", status = "ran", lists_with_terms = 1L, lists_not_tested = 0L), file.path(d, "prot-enrichment-status.tsv"))
    k347_write_tsv(data.frame(factor = c("Factor1", "Factor2"), p_value = pa, p_adjusted = pa, status = "ok"), file.path(d, "integration", "full-int-association.tsv"))
    report(c("--pairs", file.path(root, "frozen", "pairs.tsv")))
    g <- k347_read_tsv(file.path(root, "out", "gate-correctness.tsv")); gi <- g[g$engine == "integration_string", ]
    check(paste0("R1: no factor associated (p_adjusted ", paste(pa, collapse = "/"), "): every per-view integration gate is FAIL, none INVALID"), nrow(gi) > 0 && all(gi$verdict == "FAIL") && grepl("^FAIL", verdict("gate-integration.tsv")))
}

# ---- R2: a re-dispatched full-n unit: a result that ran beats a failed copy; among equals the newest run counts; one copy is read ----------------
copy_dir <- function(run, ran, key_up, early = FALSE) {   # one run's folder holding the full-n units of one job
    d <- file.path(root, "p", run, "k347-freeze"); dir.create(file.path(d, "integration"), recursive = TRUE, showWarnings = FALSE)
    if (early) {   # S1: a re-dispatch of full-int that died at training: step rows, a driver_error status, no association and no tables
        k347_write_tsv(data.frame(unit = "full-int", kind = "integration", n = 0L, index = 1L, arm = "primary", status = "driver_error:simpleError:out of memory"), file.path(d, "units-status.tsv"))
        dir.create(file.path(d, "measure"), showWarnings = FALSE)
        k347_write_tsv(data.frame(job = "j", context = "full-int", step = c("int:find_inputs", "int:train_model"), status = c("ok", "error:simpleError")), file.path(d, "measure", "steps.tsv"))
        return(invisible())
    }
    k347_write_tsv(data.frame(set = "metabolomics_x kegg", key = c("KEGG:00380", "KEGG:00100"), size = c(7L, 3L)), file.path(d, "integration", "full-int-Factor1-metabolomics_x_kegg-sizes.tsv"))
    k347_write_tsv(data.frame(unit = c("full-proteomics", "full-int"), kind = c("full", "integration"), n = 0L, index = 1L, arm = "primary", status = "completed"), file.path(d, "units-status.tsv"))
    k347_write_tsv(data.frame(unit = "full-proteomics", status = if (ran) "ran" else "did_not_run", lists_with_terms = 1L, lists_not_tested = 0L), file.path(d, "prot-enrichment-status.tsv"))
    k347_write_tsv(data.frame(factor = "Factor1", p_value = 0.001, p_adjusted = 0.001, status = "ok"), file.path(d, "integration", "full-int-association.tsv"))
    k347_write_tsv(data.frame(factor = "Factor1", sign_icu_raw = 1, direction_sign = 1, orientation = 1), file.path(d, "integration", "full-int-orientation.tsv"))
    dir.create(file.path(d, "measure"), showWarnings = FALSE)
    k347_write_tsv(data.frame(job = "j", context = "full-int", step = "int:enrich:Factor1", status = if (ran) "ok" else "error:saved_entity_limit"), file.path(d, "measure", "steps.tsv"))
    hdr <- data.frame(tag = "full-int", factor = "Factor1", set = "x", engine = "string", key = if (key_up) "KEGG:04610" else "KEGG:99999", p_adjusted = 0.001, direction_raw = "top", size = NA, rank = 1L, n_terms = 10L)
    if (ran) for (t in all_tables) { hdr$set <- gsub("_", " ", t); k347_write_tsv(hdr, file.path(d, "integration", paste0("full-int-Factor1-", t, "-targets.tsv"))) }
}
two_runs <- function(old, new) {   # old = list(ran, key_up[, early]) of run 101, new = of run 202; the current run's jobs hold nothing
    d <- freeze_inputs(ps); agg(c("freeze", "--in", file.path(root, "in"), "--out", file.path(root, "frozen")))
    unlink(file.path(root, "in"), recursive = TRUE); dir.create(file.path(root, "in", "empty"), recursive = TRUE); unlink(file.path(root, "p"), recursive = TRUE)
    copy_dir("101", old[[1L]], old[[2L]], isTRUE(old[3L][[1L]])); copy_dir("202", new[[1L]], new[[2L]], isTRUE(new[3L][[1L]]))
    invisible(agg(c("report", "--in", paste(file.path(root, c("in", "p/101", "p/202")), collapse = ":"), "--out", file.path(root, "out"), "--pairs", file.path(root, "frozen", "pairs.tsv"))))
    k347_read_tsv(file.path(root, "out", "gate-correctness.tsv"))
}
g <- two_runs(list(FALSE, TRUE), list(TRUE, TRUE))
check("R2: an old failed copy followed by a newer success gives the success (no INVALID)", !any(grepl("INVALID", g$verdict)) && !any(grepl("INCOMPLETE", g$verdict)))
g <- two_runs(list(TRUE, TRUE), list(FALSE, TRUE))
check("R2: an old success and a newer failure still gives the success", !any(grepl("INVALID", g$verdict)))
g <- two_runs(list(TRUE, TRUE), list(TRUE, FALSE))
check("R2: two successes: the newest copy counts (its target is not recovered, the old copy's was)", g$n_recovered[g$engine == "integration_string" & g$view == "protein"] == 0L)
g <- two_runs(list(TRUE, FALSE), list(TRUE, TRUE))
check("R2: two successes: the newest copy counts (the other way round)", g$n_recovered[g$engine == "integration_string" & g$view == "protein"] >= 1L)

# ---- S1: only a folder whose own status says full-int completed is a copy; a newer copy that died early displaces nothing ----------------------
g <- two_runs(list(FALSE, TRUE), list(FALSE, TRUE, TRUE))   # an older copy with a failed enrichment call, a newer one that died at training
check("S1: an older failed call plus a newer copy that failed early reads INVALID on the integration gates, not FAIL",
    all(grepl("^INVALID", g$verdict[g$engine == "integration_string" & g$n_targets > 0L])) && grepl("^INVALID", verdict("gate-integration.tsv")))
g <- two_runs(list(TRUE, TRUE), list(FALSE, TRUE, TRUE))    # an older valid copy, a newer one that died at training
check("S1: an older valid copy plus a newer failed copy reads the valid result (the target recovered, no INVALID)",
    !any(grepl("INVALID", g$verdict)) && g$n_recovered[g$engine == "integration_string" & g$view == "protein"] >= 1L)
d <- freeze_inputs(ps); unlink(file.path(root, "p"), recursive = TRUE)
k347_write_tsv(data.frame(unit = c("full-proteomics", "full-transcriptomics"), kind = "full", n = 0L, index = 1L, arm = "primary", status = "completed"), file.path(d, "units-status.tsv"))   # the current run holds no full-int
copy_dir("101", FALSE, TRUE); copy_dir("202", FALSE, TRUE, early = TRUE)
o <- agg(c("freeze", "--in", paste(file.path(root, c("in", "p/101", "p/202")), collapse = ":"), "--out", file.path(root, "out-s1")))
check("S1: the freeze over an older failed call and a newer early failure prints ENRICHMENT INCOMPLETE", any(grepl("ENRICHMENT INCOMPLETE", o)) && any(grepl("step_error", o)))

# ---- S3: the full-n proteomics terms and the membership tables are read from one copy, never pooled ----------------------------------------------
d <- freeze_inputs(ps); agg(c("freeze", "--in", file.path(root, "in"), "--out", file.path(root, "frozen"))); unlink(file.path(root, "p"), recursive = TRUE)
for (run in c("101", "202")) {   # two completed copies of full-proteomics: the older recovers complement and coagulation, the newer does not
    cd <- file.path(root, "p", run, "k347-freeze"); dir.create(cd, recursive = TRUE)
    k347_write_tsv(data.frame(unit = "full-proteomics", kind = "full", n = 0L, index = 1L, arm = "primary", status = "completed"), file.path(cd, "units-status.tsv"))
    k347_write_tsv(data.frame(unit = "full-proteomics", status = "ran", lists_with_terms = 1L, lists_not_tested = 0L), file.path(cd, "prot-enrichment-status.tsv"))
    k347_write_tsv(data.frame(tag = "full-proteomics", contrast = "c", direction = "up", key = if (run == "101") "KEGG:04610" else "KEGG:99999", p_adjusted = 0.01, direction_raw = NA, size = 10, rank = 1L, n_terms = 1L), file.path(cd, "prot-enrichment-terms.tsv"))
}
unlink(file.path(root, "in"), recursive = TRUE); dir.create(file.path(root, "in", "empty"), recursive = TRUE)
invisible(agg(c("report", "--in", paste(file.path(root, c("in", "p/101", "p/202")), collapse = ":"), "--out", file.path(root, "out"), "--pairs", file.path(root, "frozen", "pairs.tsv"))))
rf <- k347_read_tsv(file.path(root, "out", "target-recovery-full.tsv"))
check("S3: two completed copies of full-proteomics: the newest copy's terms alone are read (complement not recovered)", !any(rf$recovered[rf$engine == "proteomics_gprofiler" & rf$set == "KEGG:04610"]))

# ---- F03: the freeze takes the sizes from the primary arm's unit; a table of another unit stops it ----------------------------------------------
d <- freeze_inputs(ps)
m <- k347_read_tsv(file.path(d, "membership-proteomics.tsv")); m$tag <- "fullbatch-proteomics"; k347_write_tsv(m, file.path(d, "membership-proteomics.tsv"))
o <- agg(c("freeze", "--in", file.path(root, "in"), "--out", file.path(root, "out-tag")))
check("F03: a proteomics membership table written by the batch arm stops the freeze, no pairs", any(grepl("not by full-proteomics", o)) && !file.exists(file.path(root, "out-tag", "pairs.tsv")))

# ---- cross-run aggregation keeps one row per unit, the completed one ---------------------------------------------------------------
d1 <- reset(); d2 <- fresh_job("j2")
k347_write_tsv(data.frame(unit = "null-proteomics-001", kind = "perm", n = 0L, index = 1L, arm = "primary", status = "driver_error:x"), file.path(d1, "units-status.tsv"))
k347_write_tsv(data.frame(unit = "null-proteomics-001", kind = "perm", n = 0L, index = 1L, arm = "primary", status = "completed"), file.path(d2, "units-status.tsv"))
report()
check("cross-run: a unit repeated in two folders is counted once, as completed", { s <- k347_read_tsv(file.path(root, "out", "units-by-status.tsv")); sum(s$Freq) == 1L && s$status[s$Freq == 1L] == "completed" })
cat(if (fails) "SOME FAILED\n" else "all ok\n"); quit(status = if (fails) 1L else 0L)
