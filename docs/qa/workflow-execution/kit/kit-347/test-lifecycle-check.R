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
instr <- r[!grepl("every app step|unit|design|batch|membership|enrichment", r$check), ]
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
# the sampler: a driver that never writes its pid leaves a no_pid_file row and a non-zero exit within the deadline (F07)
sd <- file.path(root, "sampler"); dir.create(sd, recursive = TRUE)
st <- system2("python3", c("-I", file.path(here, "sampler.py"), file.path(sd, "driver.pid"), file.path(sd, "label"), file.path(sd, "tree.tsv"), "1"), env = "K347_PID_DEADLINE=1", stdout = FALSE, stderr = FALSE)
check("sampler: no pid file within the deadline ends with a no_pid_file row and exit 2", identical(st, 2L) && any(grepl("no_pid_file", readLines(file.path(sd, "tree.tsv")))))
cat(if (fails) "SOME FAILED\n" else "all ok\n"); quit(status = if (fails) 1L else 0L)
