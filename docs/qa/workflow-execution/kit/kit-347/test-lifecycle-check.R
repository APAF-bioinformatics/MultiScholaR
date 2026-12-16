# KIT-347: lifecycle-check.R can fail. A synthetic job folder with correct instrument rows passes every instrument check; each
# deliberately broken input (no VmHWM reset, a wrong gc figure, no call spacing, a child the sampler missed, a missing failing-step
# row, a driver that died before writing its pid) fails the check meant for it (run: Rscript test-lifecycle-check.R).
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "lib.R"))
fails <- 0L
check <- function(name, ok) { cat(if (isTRUE(ok)) "ok    " else "FAIL  ", name, "\n", sep = ""); if (!isTRUE(ok)) fails <<- fails + 1L }
root <- file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "k347-lc-test"); unlink(root, recursive = TRUE)
step <- function(step, status = "ok", hwm = 300, rss = 300, gc = 50, spacing = 0, wall = 2, context = "control")
    data.frame(job = "lc-x", context = context, step = step, status = status, started_utc = "t", wall_s_total = wall + spacing, spacing_s = spacing,
        wall_s_excl_spacing = wall, vmhwm_mib = hwm, vmrss_mib = rss, gc_max_used_mib = gc, stringsAsFactors = FALSE)
good_steps <- function() rbind(step("control_idle_before", hwm = 300, rss = 300), step("control_alloc_1gib_and_child", hwm = 1500, rss = 400, gc = 1100),
    step("control_zero_term_enrich_rows"), step("control_failing_step", status = "error:simpleError"), step("control_idle", hwm = 350, rss = 340), step("control_online_spaced", spacing = 2, wall = 0.1))
good_tree <- function(child = TRUE) rbind(data.frame(t_utc = "t", label = "idle", tree_rss_mib = 300, n_procs = 1, root_rss_mib = 300)[rep(1, 4), ],
    data.frame(t_utc = "t", label = "control|control_alloc_1gib_and_child", tree_rss_mib = if (child) c(1500, 1800) else c(1500, 1500), n_procs = if (child) c(1, 2) else c(1, 1), root_rss_mib = 1500),
    data.frame(t_utc = "t", label = "proc_gone", tree_rss_mib = 0, n_procs = 0, root_rss_mib = 0))
run <- function(name, steps, tree) {
    d <- file.path(root, "in", name, "measure"); dir.create(d, recursive = TRUE)
    k347_write_tsv(steps, file.path(d, "steps.tsv")); if (!is.null(tree)) k347_write_tsv(tree, file.path(d, "tree.tsv"))
    unlink(file.path(root, "out"), recursive = TRUE)
    suppressWarnings(system2("Rscript", c(file.path(here, "lifecycle-check.R"), "--in", file.path(root, "in"), "--out", file.path(root, "out")), stdout = FALSE, stderr = FALSE))
    k347_read_tsv(file.path(root, "out", "lifecycle-check.tsv"))
}
verdicts <- function(r, pattern) r$verdict[grepl(pattern, r$check, fixed = TRUE)]
r <- run("good", good_steps(), good_tree())
instr <- r[!grepl("every app step|unit|design|batch|membership|enrichment|job folder", r$check), ]
check("a correct instrument record passes every instrument check", all(instr$verdict == "PASS") && nrow(instr) >= 7L)
unlink(file.path(root, "in"), recursive = TRUE)
b <- good_steps(); b$vmhwm_mib[b$step == "control_idle"] <- 1450   # clear_refs did not reset the high-water mark
check("no VmHWM reset fails the reset check", verdicts(run("b1", b, good_tree()), "VmHWM reset works") == "FAIL")
unlink(file.path(root, "in"), recursive = TRUE)
b <- good_steps(); b$vmhwm_mib[b$step == "control_alloc_1gib_and_child"] <- 1450; b$vmrss_mib[b$step == "control_idle_before"] <- 900   # the idle process already held the memory
check("an allocation that does not rise 1000 MiB above the idle process fails", verdicts(run("b2", b, good_tree()), "at least 1000 MiB above") == "FAIL")
unlink(file.path(root, "in"), recursive = TRUE)
b <- good_steps(); b$gc_max_used_mib[b$step == "control_alloc_1gib_and_child"] <- 12
check("a wrong gc figure fails", verdicts(run("b3", b, good_tree()), "gc max used") == "FAIL")
unlink(file.path(root, "in"), recursive = TRUE)
b <- good_steps(); b$spacing_s[b$step == "control_online_spaced"] <- 0
check("no call spacing fails", verdicts(run("b4", b, good_tree()), "spacing") == "FAIL")
unlink(file.path(root, "in"), recursive = TRUE)
check("a sampler that missed the child process fails", verdicts(run("b5", good_steps(), good_tree(child = FALSE)), "child process") == "FAIL")
unlink(file.path(root, "in"), recursive = TRUE)
b <- good_steps(); b$status[b$step == "control_failing_step"] <- "ok"
check("a failing step recorded as ok fails", verdicts(run("b6", b, good_tree()), "failing step") == "FAIL")
unlink(file.path(root, "in"), recursive = TRUE)
check("a missing control step fails the control check without an error", verdicts(run("b7", good_steps()[-2, ], good_tree()), "1 GiB control ran") == "FAIL")
unlink(file.path(root, "in"), recursive = TRUE)
check("no tree file: the sampler check fails", verdicts(run("b8", good_steps(), NULL), "sampler wrote rows") == "FAIL")

# ---- the app-path rows, on folders named as the workflow's artifacts (k347-<job>) with app-output fixtures (F31, F33-F35, F41) ----
app_job <- function(tag, units_planned = c("lc-proteomics-draw6", "lc-fullbatch-proteomics", "lc-full-proteomics", "lc-null-proteomics"), status = "completed",
        drop_status = character(), terms = paste0("GO:", sprintf("%07d", 1:20)), test_mode = FALSE, membership = TRUE, batch_col = "batch",
        hook_error = FALSE, full_service = "gprofiler:e111", full_status = "ran", membership_tag = "lc-full-proteomics", drop_design = character(), zero_term_step = TRUE) {
    unlink(file.path(root, "in"), recursive = TRUE)
    d <- file.path(root, "in", "k347-lc-proteomics"); dir.create(file.path(d, "measure"), recursive = TRUE)
    gs <- good_steps(); if (!zero_term_step) gs <- gs[gs$step != "control_zero_term_enrich_rows", ]
    k347_write_tsv(rbind(gs, step("proteomics:import", context = "lc-full-proteomics")), file.path(d, "measure", "steps.tsv")); k347_write_tsv(good_tree(), file.path(d, "measure", "tree.tsv"))
    if (hook_error) k347_write_tsv(data.frame(unit = "lc-full-proteomics", ome = "proteomics", hook = "error", class = "simpleError"), file.path(d, "hook-errors.tsv"))
    k347_write_tsv(data.frame(unit = units_planned, kind = "draw"), file.path(d, "units.tsv"))
    done <- setdiff(units_planned, drop_status)
    k347_write_tsv(data.frame(unit = done, kind = "draw", n = 6L, index = 1L, arm = "primary", status = status), file.path(d, "units-status.tsv"))
    k347_write_tsv(data.frame(unit = done, ome = "proteomics", exit = "completed", n_tested = 900L, n_bh_sig = 3L, n_s_own_sig = 3L, share_p05 = .1, top20 = "a"), file.path(d, "unit-results.tsv"))
    dr <- rbind(data.frame(unit = c("lc-proteomics-draw6", "lc-full-proteomics", "lc-null-proteomics"), ome = "proteomics", arm = "primary", field = "formula", value = "~ 0 + group"),
        data.frame(unit = c("lc-proteomics-draw6", "lc-full-proteomics", "lc-null-proteomics"), ome = "proteomics", arm = "primary", field = "design_columns", value = "sample;group"),
        data.frame(unit = "lc-fullbatch-proteomics", ome = "proteomics", arm = "batch", field = c("design_columns", "formula", "ruv_inputs"), value = c(paste0("sample;group;", batch_col), "~ 0 + group", "normalization-ruv_design=batch_in_model")))
    k347_write_tsv(dr[!dr$unit %in% drop_design, ], file.path(d, "design-record.tsv"))
    if (membership) k347_write_tsv(data.frame(tag = membership_tag, set = sprintf("GO:%07d", 1:500), term_size_in_background = 10L), file.path(d, "membership-proteomics.tsv"))
    k347_write_tsv(data.frame(unit = c("lc-proteomics-draw6", "lc-full-proteomics", "lc-null-proteomics"), status = c("ran", full_status, "ran"), lists_with_terms = 2L, lists_not_tested = 0L, lists_not_tested_empty = 0L, lists_no_list = 0L, test_mode = test_mode,
        service = c("gprofiler:e111", full_service, "gprofiler:e111")), file.path(d, "prot-enrichment-status.tsv"))
    k347_write_tsv(data.frame(tag = "lc-proteomics-draw6", key = k347_term_key(terms), p_adjusted = .01), file.path(d, "prot-enrichment-terms.tsv"))
    unlink(file.path(root, "out"), recursive = TRUE)
    suppressWarnings(system2("Rscript", c(file.path(here, "lifecycle-check.R"), "--in", file.path(root, "in"), "--out", file.path(root, "out")), stdout = FALSE, stderr = FALSE))
    k347_read_tsv(file.path(root, "out", "lifecycle-check.tsv"))
}
app <- function(r) r[!grepl("^(sampler|failing|1 GiB|VmHWM|R gc|tree|online|every app step)", r$check) & r$job == "lc-proteomics", ]
r <- app_job()
check("k347- folder names: the app-path rows are produced and a correct app record passes them all", nrow(app(r)) >= 8L && all(app(r)$verdict == "PASS"))
check("a unit with no status row (a crashed child) FAILS", verdicts(app_job(drop_status = "lc-null-proteomics"), "every planned unit has a status row") == "FAIL")
check("the test double's five E2E terms FAIL the real-terms check", verdicts(app_job(terms = c("GO:0006915", "GO:0007049", "GO:0005739", "KEGG:04110", "REAC:R-HSA-109582")), "terms are real") == "FAIL")
check("an enrichment that ran in test mode FAILS", verdicts(app_job(test_mode = TRUE), "outside test mode") == "FAIL")
check("a missing membership table FAILS", verdicts(app_job(membership = FALSE), "membership table") == "FAIL")
check("the batch column named 'batch' passes the batch-arm check; 'batch_prot' is not what the builder writes", verdicts(app_job(), "batch arm") == "PASS" && verdicts(app_job(batch_col = "batch_prot"), "batch arm") == "FAIL")
check("a missing job artifact is reported", any(grepl("job folder present", app_job()$check)))
# ---- new falsifying rows (VAL-870): hook-errors, status/service of the full-n enrichment, a missing design record, the zero-term control ----
check("a hook-errors.tsv row FAILS", verdicts(app_job(hook_error = TRUE), "no hook error") == "FAIL" && verdicts(app_job(), "no hook error") == "PASS")
check("an 'unavailable' service at full n FAILS", verdicts(app_job(full_service = "unavailable"), "named g:Profiler service") == "FAIL")
check("a full-n enrichment with status not ran FAILS", verdicts(app_job(full_status = "failed"), "named g:Profiler service") == "FAIL")
check("a membership table tagged for another unit FAILS", verdicts(app_job(membership_tag = "lc-full-rna"), "membership table") == "FAIL")
check("a unit with no design record FAILS", verdicts(app_job(drop_design = "lc-null-proteomics"), "design read back") == "FAIL")
check("a missing zero-term control step FAILS", verdicts(app_job(zero_term_step = FALSE), "zero-term enrichment") == "FAIL" && verdicts(app_job(), "zero-term enrichment") == "PASS")
# ---- the integration job: a correct fixture passes every integration row; each broken file fails the row meant for it ----
int_job <- function(mut = function(d) NULL) {
    unlink(file.path(root, "in"), recursive = TRUE)
    d <- file.path(root, "in", "k347-lc-integration"); I <- file.path(d, "integration"); dir.create(file.path(d, "measure"), recursive = TRUE); dir.create(I)
    units <- c("lc-full-int", "lc-intnull-1")
    k347_write_tsv(rbind(good_steps(), step("int:enrich:string", context = "lc-full-int"), step("int:enrich:kegg", context = "lc-full-int")), file.path(d, "measure", "steps.tsv"))
    k347_write_tsv(good_tree(), file.path(d, "measure", "tree.tsv"))
    k347_write_tsv(data.frame(unit = units, kind = "int"), file.path(d, "units.tsv"))
    k347_write_tsv(data.frame(unit = units, kind = "int", n = 6L, index = 1L, arm = "primary", status = "completed"), file.path(d, "units-status.tsv"))
    for (u in units) {
        k347_write_tsv(data.frame(factor = c("F1", "F2"), p_value = c(.01, .5), p_adjusted = c(.02, .5)), file.path(I, paste0(u, "-association.tsv")))
        k347_write_tsv(data.frame(Omic = c("Lipidomics", "Metabolomics", "Proteomics", "Transcriptomics"), Status = "ready"), file.path(I, paste0(u, "-omics.tsv")))
        writeLines("none", file.path(I, paste0(u, "-F1-skipped.txt")))
        k347_write_tsv(data.frame(factor = "F1", sign_icu_raw = 1, direction_sign = 1, orientation = "ICU"), file.path(I, paste0(u, "-orientation.tsv")))
        k347_write_tsv(data.frame(factor = c("F1", "F2"), status = "ok", reason = "", refits = 0L, lowest_correlation = c(0.9, 0.8), median_correlation = c(0.95, 0.9),
            largest_sample_share = c(0.04, 0.05), largest_sample_limit = 0.1), file.path(I, paste0(u, "-support.tsv")))
        writeLines("Factor F1 against STRING.", file.path(I, paste0(u, "-F1-rna_string-summary.txt")))   # KIT-428 exports (H1 to H5, H15)
        k347_write_tsv(data.frame(factor = "F1", view = c("rna", "protein"), r2_percent = c(40, 10)), file.path(I, paste0(u, "-variance.tsv")))
        k347_write_tsv(data.frame(view = c("rna", "protein"), features = c(12000L, 2000L)), file.path(I, paste0(u, "-modelfeatures.tsv")))
    }
    k347_write_tsv(data.frame(unit = "lc-full-int", factor = "F1", set = "transcriptomics string", state = "recorded", sent = 12934L, recognised = 12000L, unrecognised = 934L), file.path(d, "string-counts.tsv"))
    k347_write_tsv(data.frame(unit = "lc-full-int", factor = "F1", view = "rna", database = "string", ranked = 12900L, ranked_in_model = 12900L, observed_below_half = 10L, low_in_top = 1L, low_in_bottom = 0L, samples = 100L), file.path(d, "rank-counts.tsv"))
    k347_write_tsv(data.frame(unit = "lc-full-int", factor = "F1", set = "transcriptomics string", category = "Process", n_terms = 100L, max_genes_in_set = 500), file.path(d, "string-term-sizes.tsv"))
    k347_write_tsv(data.frame(unit = "lc-full-int", state = "recorded", sent = 12934L, chunks = 13L, seconds = 30), file.path(d, "string-lookup-times.tsv"))
    k347_write_tsv(data.frame(unit = "lc-full-int", status = "ok", seconds = 170, identifiers = 12934L, polls = 20L), file.path(d, "string-call-times.tsv"))
    k347_write_tsv(data.frame(term = "a", p = .01), file.path(I, "lc-full-int-F1-string-targets.tsv"))
    k347_write_tsv(data.frame(term = "a", size = 10L), file.path(I, "lc-full-int-F1-kegg-sizes.tsv"))
    k347_write_tsv(data.frame(engine = c("string", "camera"), values = c("up;down", "Up;Down")), file.path(d, "direction-vocabulary.tsv"))
    k347_write_tsv(data.frame(url = c("https://kegg/list", "https://kegg/info/kegg"), n = 1L), file.path(d, "service-downloads.tsv"))
    k347_write_tsv(data.frame(unit = "lc-full-int", factor = "F1", set = c("string", "kegg"), field = c("version", "/info/kegg"), value = c("12.0", "release 1")), file.path(d, "service-versions.tsv"))
    mut(d)
    unlink(file.path(root, "out"), recursive = TRUE)
    suppressWarnings(system2("Rscript", c(file.path(here, "lifecycle-check.R"), "--in", file.path(root, "in"), "--out", file.path(root, "out")), stdout = FALSE, stderr = FALSE))
    k347_read_tsv(file.path(root, "out", "lifecycle-check.tsv"))
}
ri <- int_job(); ri <- ri[ri$job == "lc-integration" & !grepl("^(sampler|failing|1 GiB|VmHWM|R gc|tree|online|every app step)", ri$check), ]
check("a correct integration fixture passes every integration row", nrow(ri) >= 12L && all(ri$verdict == "PASS"))
bad <- function(name, mut, row) check(name, verdicts(int_job(mut), row) == "FAIL")
bad("a header-only STRING table and no answer bytes FAIL", function(d) k347_write_tsv(data.frame(term = character(), p = numeric()), file.path(d, "integration", "lc-full-int-F1-string-targets.tsv")), "STRING extraction")
bad("an omics file with three omes FAILS", function(d) k347_write_tsv(data.frame(Omic = c("Lipidomics", "Metabolomics", "Proteomics"), Status = "ready"), file.path(d, "integration", "lc-intnull-1-omics.tsv")), "four omes")
bad("an int:enrich step that errored FAILS", function(d) { s <- k347_read_tsv(file.path(d, "measure", "steps.tsv")); s$status[s$step == "int:enrich:kegg"] <- "error:simpleError"; k347_write_tsv(s, file.path(d, "measure", "steps.tsv")) }, "enrichment step")
bad("a skip line FAILS", function(d) writeLines("metabolomics_GCMS, kegg: service unavailable", file.path(d, "integration", "lc-intnull-1-F1-skipped.txt")), "scored target was skipped")
check("skip lines of unscored views (lipid KEGG, metabolite Reactome too few mapped) do not fail the row", verdicts(int_job(function(d) writeLines(c("lipidomics_LCMS: KEGG skipped (no identifier column named).", "metabolomics_GCMS, reactome: Too few features could be matched (integration_enrichment_too_few_mapped)"), file.path(d, "integration", "lc-intnull-1-F1-skipped.txt"))), "scored target was skipped") == "PASS")
bad("a metabolite KEGG view skipped for want of an identifier column FAILS (a scored view)", function(d) writeLines("metabolomics_GCMS: KEGG skipped (no identifier column named).", file.path(d, "integration", "lc-intnull-1-F1-skipped.txt")), "scored target was skipped")
bad("a missing support table FAILS", function(d) unlink(file.path(d, "integration", "lc-intnull-1-support.tsv")), "support status")
bad("no service-versions.tsv FAILS", function(d) unlink(file.path(d, "service-versions.tsv")), "service versions")
bad("a 0-byte second association file FAILS", function(d) file.create(file.path(d, "integration", "lc-intnull-1-association.tsv")), "association tested")
bad("a hook error in the integration job FAILS", function(d) k347_write_tsv(data.frame(unit = "lc-full-int", hook = "error"), file.path(d, "hook-errors.tsv")), "no hook error")
bad("a unit missing from the status table FAILS", function(d) k347_write_tsv(data.frame(unit = "lc-full-int", kind = "int", n = 6L, index = 1L, arm = "primary", status = "completed"), file.path(d, "units-status.tsv")), "every planned unit")

# ==== KIT-428: H6 (the test that ran and the test the app selected), the exports of the integration jobs ====
chk <- function(name, expr) check(name, tryCatch(isTRUE(expr), error = function(e) FALSE))
trx_job <- function(sel, ran, drop_cols = FALSE) {
    unlink(file.path(root, "in"), recursive = TRUE)
    d <- file.path(root, "in", "k347-lc-transcriptomics"); dir.create(file.path(d, "measure"), recursive = TRUE)
    units <- c("lc-transcriptomics-draw6", "lc-full-transcriptomics", "lc-null-transcriptomics")
    k347_write_tsv(good_steps(), file.path(d, "measure", "steps.tsv")); k347_write_tsv(good_tree(), file.path(d, "measure", "tree.tsv"))
    k347_write_tsv(data.frame(unit = units, kind = c("draw", "full", "perm"), n = c(6L, 0L, 0L), index = 1L, arm = "primary", enrich = "false", omes = "transcriptomics"), file.path(d, "units.tsv"))
    k347_write_tsv(data.frame(unit = units, kind = c("draw", "full", "perm"), n = c(6L, 0L, 0L), index = 1L, arm = "primary", status = "completed"), file.path(d, "units-status.tsv"))
    ur <- data.frame(unit = units, ome = "transcriptomics", exit = "completed", n_tested = 2000L, n_bh_sig = 0L, n_s_own_sig = 0L, share_p05 = 0.05, top20 = "a;b", stringsAsFactors = FALSE)
    if (!drop_cols) { ur$da_test_selected <- sel; ur$da_test_ran <- ran }
    k347_write_tsv(ur, file.path(d, "unit-results.tsv"))
    unlink(file.path(root, "out"), recursive = TRUE)
    suppressWarnings(system2("Rscript", c(file.path(here, "lifecycle-check.R"), "--in", file.path(root, "in"), "--out", file.path(root, "out")), stdout = FALSE, stderr = FALSE))
    k347_read_tsv(file.path(root, "out", "lifecycle-check.tsv"))
}
sel_row <- "selected = ran, and the test is the rank test"
chk("H6: the app's selection is the test that ran: edgeR at 6 per group, the rank test at 50 against 50 (full n and permuted)", verdicts(trx_job(c("edgeR_QL", "wilcoxon", "wilcoxon"), c("edgeR_QL", "wilcoxon", "wilcoxon")), sel_row) == "PASS")
chk("H6: edgeR at 50 against 50 FAILS", verdicts(trx_job(c("edgeR_QL", "edgeR_QL", "wilcoxon"), c("edgeR_QL", "edgeR_QL", "wilcoxon")), sel_row) == "FAIL")
chk("H6: a selection that differs from the test that ran FAILS", verdicts(trx_job(c("edgeR_QL", "wilcoxon", "wilcoxon"), c("edgeR_QL", "limma_voom", "wilcoxon")), sel_row) == "FAIL")
chk("H6: a missing da_test field FAILS the recorded-field row", verdicts(trx_job(NULL, NULL, drop_cols = TRUE), "da_test_selected and da_test_ran are recorded") == "FAIL")
bad("H1: a job with no summary sentence file FAILS", function(d) unlink(list.files(file.path(d, "integration"), "-summary\\.txt$", full.names = TRUE)), "H1: enrichment summary")
bad("H4: STRING counts in the state not recorded FAIL", function(d) { x <- k347_read_tsv(file.path(d, "string-counts.tsv")); x$state <- "not_recorded"; k347_write_tsv(x, file.path(d, "string-counts.tsv")) }, "H4: STRING identifiers sent")
bad("H3: a support table without the leave-out correlations FAILS the support row", function(d) for (f in list.files(file.path(d, "integration"), "-support\\.tsv$", full.names = TRUE)) k347_write_tsv(k347_read_tsv(f)[c("factor", "status", "reason", "refits")], f), "support status")
# I428-14: a STRING target row without the target-detail table FAILS; with the table and its columns it passes
tgt <- function(d) k347_write_tsv(data.frame(engine = "string", term = "a", p = .01), file.path(d, "integration", "lc-full-int-F1-string-targets.tsv"))
det <- function(d, cols = c("genesMapped", "genesInSet", "method", "enrichmentScore", "direction")) k347_write_tsv(as.data.frame(setNames(rep(list(1L), length(cols)), cols)), file.path(d, "string-target-detail.tsv"))
chk("I428-14: a STRING target row and no target-detail table FAILS the H5 row", verdicts(int_job(tgt), "H5: the rows of the scored sets") == "FAIL")
chk("I428-14: a STRING target row with the target-detail table passes the H5 row", verdicts(int_job(function(d) { tgt(d); det(d) }), "H5: the rows of the scored sets") == "PASS")
chk("I428-14: a target-detail table lacking a declared column FAILS the H5 row", verdicts(int_job(function(d) { tgt(d); det(d, c("genesMapped", "genesInSet")) }), "H5: the rows of the scored sets") == "FAIL")
# I428-04: the enrichnull job's identifiers sent and recognised equal the real call's for the identity factor, per view
en_job <- function(sent2 = 12934L) {
    unlink(file.path(root, "in"), recursive = TRUE)
    fi <- file.path(root, "in", "k347-lc-int-full"); fe <- file.path(root, "in", "k347-lc-enrichnull")
    dir.create(file.path(fi, "integration"), recursive = TRUE); dir.create(file.path(fe, "integration"), recursive = TRUE)
    idt <- data.frame(field = c("factor", "position", "factor_values_sha256"), value = c("F1", "1", "abc"))
    k347_write_tsv(idt, file.path(fi, "integration", "lc-full-int-identity.tsv")); k347_write_tsv(idt, file.path(fe, "integration", "model-lc-enrichnull-identity.tsv"))
    k347_write_tsv(data.frame(unit = "lc-full-int", factor = "F1", set = c("proteomics string", "transcriptomics string"), state = "recorded", sent = c(4000L, 12934L), recognised = c(3900L, 12000L), unrecognised = c(100L, 934L)), file.path(fi, "string-counts.tsv"))
    k347_write_tsv(data.frame(unit = "lc-enrichnull-001", status = "completed"), file.path(fe, "units-status.tsv"))
    k347_write_tsv(data.frame(unit = "lc-enrichnull-001", set = c("proteomics string", "transcriptomics string"), terms_total = 5L, state = "recorded", sent = c(4000L, sent2), recognised = c(3900L, 12000L), unrecognised = c(100L, 934L)), file.path(fe, "enrichnull-answers.tsv"))
    k347_write_tsv(data.frame(unit = "lc-enrichnull-001", set = "x", category = "Process", n_terms = 3L, max_genes_in_set = 10), file.path(fe, "enrichnull-sizes.tsv"))
    unlink(file.path(root, "out"), recursive = TRUE)
    suppressWarnings(system2("Rscript", c(file.path(here, "lifecycle-check.R"), "--in", file.path(root, "in"), "--out", file.path(root, "out")), stdout = FALSE, stderr = FALSE))
    k347_read_tsv(file.path(root, "out", "lifecycle-check.tsv"))
}
chk("I428-04: equal identifier counts between the permuted route and the real call pass the row", verdicts(en_job(), "the permuted route's identifiers") == "PASS")
chk("I428-04: a different count in one view FAILS the row", verdicts(en_job(sent2 = 12000L), "the permuted route's identifiers") == "FAIL")
# the split of the g:Profiler call by source: the equality table decides the row
cal_job <- function(eq, outcome = c("answered", "answered")) {
    unlink(file.path(root, "in"), recursive = TRUE)
    d <- file.path(root, "in", "k347-lc-calibration-protein"); dir.create(d, recursive = TRUE)
    k347_write_tsv(data.frame(unit = "lc-calib-protein", status = "completed"), file.path(d, "units-status.tsv"))
    cl <- data.frame(view = "protein", set_id = c("a", "b"), key = c("k1", "k2"), members_measured = 10L, returned = TRUE, fdr = 0.01, can_return = c(TRUE, if (identical(outcome[2L], "not_answered_within_limit")) NA else TRUE))
    if (!is.null(outcome)) cl$outcome <- outcome
    k347_write_tsv(cl, file.path(d, "calibration-protein.tsv"))
    if (!is.null(eq)) k347_write_tsv(eq, file.path(d, "calibration-gost-equality.tsv"))
    unlink(file.path(root, "out"), recursive = TRUE)
    suppressWarnings(system2("Rscript", c(file.path(here, "lifecycle-check.R"), "--in", file.path(root, "in"), "--out", file.path(root, "out")), stdout = FALSE, stderr = FALSE))
    k347_read_tsv(file.path(root, "out", "lifecycle-check.tsv"))
}
eqrow <- function(...) data.frame(rows_single = 4L, rows_split = 4L, term_ids_identical = TRUE, p_value_identical = TRUE, intersection_identical = TRUE, ...)
chk("calibration split: identical rows pass the equality row", verdicts(cal_job(eqrow()), "per-source g:Profiler calls") == "PASS")
chk("calibration split: an intersection that differs FAILS the equality row", verdicts(cal_job(transform(eqrow(), intersection_identical = FALSE)), "per-source g:Profiler calls") == "FAIL")
chk("calibration split: a p value that differs FAILS the equality row", verdicts(cal_job(transform(eqrow(), p_value_identical = FALSE)), "per-source g:Profiler calls") == "FAIL")
chk("VAL-994: a calibration job with a set not answered within the app's limit and an outcome column passes the calibration row", { r <- cal_job(eqrow(), outcome = c("answered", "not_answered_within_limit")); verdicts(r, "H10: calibration rows") == "PASS" })
chk("VAL-994: a calibration table without the outcome column FAILS the calibration row", verdicts(cal_job(eqrow(), outcome = NULL), "H10: calibration rows") == "FAIL")
chk("calibration split: no equality table FAILS the equality row", verdicts(cal_job(NULL), "per-source g:Profiler calls") == "FAIL")
# the sampler: a driver that never writes its pid leaves a no_pid_file row and a non-zero exit within the deadline (F07)
sd <- file.path(root, "sampler"); dir.create(sd, recursive = TRUE)
st <- system2("python3", c("-I", file.path(here, "sampler.py"), file.path(sd, "driver.pid"), file.path(sd, "label"), file.path(sd, "tree.tsv"), "1"), env = "K347_PID_DEADLINE=1", stdout = FALSE, stderr = FALSE)
check("sampler: no pid file within the deadline ends with a no_pid_file row and exit 2", identical(st, 2L) && any(grepl("no_pid_file", readLines(file.path(sd, "tree.tsv")))))
cat(if (fails) "SOME FAILED\n" else "all ok\n"); quit(status = if (fails) 1L else 0L)
