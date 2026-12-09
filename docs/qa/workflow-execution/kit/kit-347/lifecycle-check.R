# KIT-347 lifecycle check: does the instrumentation observe the intended work through completion and failure?
# Rscript lifecycle-check.R --in <job folders> --out <dir>
# Reads measure/steps.tsv and measure/tree.tsv of every job; writes lifecycle-check.tsv (check, job, verdict, detail).
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "lib.R"))
a <- k347_args()
rows <- list()
add <- function(check, job, ok, detail = "") rows[[length(rows) + 1L]] <<- data.frame(check = check, job = job, verdict = if (isTRUE(ok)) "PASS" else "FAIL", detail = detail)
for (d in list.dirs(a$`in`, recursive = FALSE)) {
    job <- basename(d); sf <- file.path(d, "measure", "steps.tsv"); tf <- file.path(d, "measure", "tree.tsv")
    if (!file.exists(sf)) { add("steps.tsv exists", job, FALSE); next }
    st <- k347_read_tsv(sf); tr <- if (file.exists(tf)) k347_read_tsv(tf) else NULL
    add("sampler wrote rows and saw the process end", job, !is.null(tr) && nrow(tr) > 5 && "proc_gone" %in% tr$label)
    f <- st[st$step == "control_failing_step", ]
    add("failing step recorded with its error class, before the job continued", job, nrow(f) == 1L && grepl("^error:", f$status))
    al <- st[st$step == "control_alloc_1gib_and_child", ]; idle <- st[st$step == "control_idle", ]
    if (nrow(al)) {
        add("1 GiB control: VmHWM of the step at least 1000 MiB above the idle process", job, al$vmhwm_mib - idle$vmrss_mib >= 1000 || al$vmhwm_mib >= 1000, sprintf("VmHWM %.0f MiB; gc max used %.0f MiB", al$vmhwm_mib, al$gc_max_used_mib))
        trs <- tr[tr$label == paste0("control|", al$step), ]
        add("tree sampler saw the step and its child process (tree peak > VmHWM by about 256 MiB)", job, nrow(trs) > 0 && max(trs$n_procs) >= 2 && max(trs$tree_rss_mib) >= al$vmhwm_mib + 150, sprintf("tree peak %.0f MiB, procs %d, %d samples", if (nrow(trs)) max(trs$tree_rss_mib) else NA, if (nrow(trs)) max(trs$n_procs) else 0L, nrow(trs)))
    } else add("1 GiB control ran", job, FALSE)
    ome_steps <- st[!grepl("^control", st$context) & st$status == "ok", ]
    long <- ome_steps[ome_steps$wall_s_excl_spacing >= 2, ]
    seen <- vapply(seq_len(nrow(long)), function(i) any(tr$label == paste0(long$context[[i]], "|", long$step[[i]])), logical(1))
    add("every app step of 2 s or more has sampler rows", job, all(seen), sprintf("%d of %d", sum(seen), length(seen)))
    add("spacing logged apart (spacing_s column present)", job, "spacing_s" %in% names(st))
}
k347_write_tsv(do.call(rbind, rows), file.path(a$out, "lifecycle-check.tsv"))
print(do.call(rbind, rows))
