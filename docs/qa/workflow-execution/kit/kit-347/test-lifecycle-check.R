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
    step("control_failing_step", status = "error:simpleError"), step("control_idle", hwm = 350, rss = 340), step("control_online_spaced", spacing = 2, wall = 0.1))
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
        drop_status = character(), terms = paste0("GO:", sprintf("%07d", 1:20)), test_mode = FALSE, membership = TRUE, batch_col = "batch") {
    unlink(file.path(root, "in"), recursive = TRUE)
    d <- file.path(root, "in", "k347-lc-proteomics"); dir.create(file.path(d, "measure"), recursive = TRUE)
    k347_write_tsv(rbind(good_steps(), step("proteomics:import", context = "lc-full-proteomics")), file.path(d, "measure", "steps.tsv")); k347_write_tsv(good_tree(), file.path(d, "measure", "tree.tsv"))
    k347_write_tsv(data.frame(unit = units_planned, kind = "draw"), file.path(d, "units.tsv"))
    done <- setdiff(units_planned, drop_status)
    k347_write_tsv(data.frame(unit = done, kind = "draw", n = 6L, index = 1L, arm = "primary", status = status), file.path(d, "units-status.tsv"))
    k347_write_tsv(data.frame(unit = done, ome = "proteomics", exit = "completed", n_tested = 900L, n_bh_sig = 3L, n_s_own_sig = 3L, share_p05 = .1, top20 = "a"), file.path(d, "unit-results.tsv"))
    k347_write_tsv(rbind(data.frame(unit = "lc-proteomics-draw6", ome = "proteomics", arm = "primary", field = c("design_columns", "formula"), value = c("sample;group", "~ 0 + group")),
        data.frame(unit = "lc-fullbatch-proteomics", ome = "proteomics", arm = "batch", field = c("design_columns", "formula", "ruv_inputs"), value = c(paste0("sample;group;", batch_col), "~ 0 + group", "normalization-ruv_design=batch_in_model"))), file.path(d, "design-record.tsv"))
    if (membership) k347_write_tsv(data.frame(set = sprintf("GO:%07d", 1:500), term_size_in_background = 10L), file.path(d, "membership-proteomics.tsv"))
    k347_write_tsv(data.frame(unit = c("lc-proteomics-draw6", "lc-null-proteomics"), status = "ran", lists_with_terms = 2L, lists_not_tested = 0L, test_mode = test_mode, service = "gprofiler:e111"), file.path(d, "prot-enrichment-status.tsv"))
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
# the sampler: a driver that never writes its pid leaves a no_pid_file row and a non-zero exit within the deadline (F07)
sd <- file.path(root, "sampler"); dir.create(sd, recursive = TRUE)
st <- system2("python3", c("-I", file.path(here, "sampler.py"), file.path(sd, "driver.pid"), file.path(sd, "label"), file.path(sd, "tree.tsv"), "1"), env = "K347_PID_DEADLINE=1", stdout = FALSE, stderr = FALSE)
check("sampler: no pid file within the deadline ends with a no_pid_file row and exit 2", identical(st, 2L) && any(grepl("no_pid_file", readLines(file.path(sd, "tree.tsv")))))
cat(if (fails) "SOME FAILED\n" else "all ok\n"); quit(status = if (fails) 1L else 0L)
