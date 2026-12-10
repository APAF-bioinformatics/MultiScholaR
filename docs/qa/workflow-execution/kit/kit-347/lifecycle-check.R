# KIT-347 lifecycle check: does the instrumentation observe the intended work through completion and failure, and did the app
# path run? Rscript lifecycle-check.R --in <job folders> --out <dir>
# Reads measure/steps.tsv and measure/tree.tsv of every job (and the job's tables); writes lifecycle-check.tsv (check, job,
# verdict, detail). Every instrument check can fail: a failed clear_refs reset, a wrong gc figure, missing call spacing, a
# sampler that missed the child process (tested in test-lifecycle-check.R against deliberately broken inputs).
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "lib.R"))
a <- k347_args()
rows <- list()
add <- function(check, job, ok, detail = "") rows[[length(rows) + 1L]] <<- data.frame(check = check, job = job, verdict = if (isTRUE(ok)) "PASS" else "FAIL", detail = detail)
rd <- function(d, f) { p <- file.path(d, f); if (file.exists(p)) k347_read_tsv(p) else NULL }
for (d in list.dirs(a$`in`, recursive = FALSE)) {
    job <- sub("^k347-", "", basename(d))   # download-artifact extracts each artifact into k347-<job> (F33)
    st <- rd(d, "measure/steps.tsv"); tr <- rd(d, "measure/tree.tsv")
    if (is.null(st)) { add("steps.tsv exists", job, FALSE); next }
    add("sampler wrote rows and saw the process end", job, !is.null(tr) && nrow(tr) > 5 && "proc_gone" %in% tr$label)
    f <- st[st$step == "control_failing_step", ]
    add("failing step recorded with its error class, before the job continued", job, nrow(f) == 1L && grepl("^error:", f$status))
    pre <- st[st$step == "control_idle_before", ]; al <- st[st$step == "control_alloc_1gib_and_child", ]
    idle <- st[st$step == "control_idle", ]; sp <- st[st$step == "control_online_spaced", ]
    if (nrow(pre) == 1L && nrow(al) == 1L && nrow(idle) == 1L) {
        rise <- al$vmhwm_mib - pre$vmrss_mib
        add("1 GiB control: VmHWM of the step at least 1000 MiB above the idle process before it", job, isTRUE(rise >= 1000), sprintf("rise %.0f MiB (VmHWM %.0f, idle RSS %.0f)", rise, al$vmhwm_mib, pre$vmrss_mib))
        add("VmHWM reset works: the idle step after it reads at least 900 MiB below the allocation step", job, isTRUE(idle$vmhwm_mib < al$vmhwm_mib - 900), sprintf("idle VmHWM %.0f, allocation VmHWM %.0f", idle$vmhwm_mib, al$vmhwm_mib))
        add("R gc max used of the allocation step is at least 1000 MiB", job, isTRUE(al$gc_max_used_mib >= 1000), sprintf("%.0f MiB", al$gc_max_used_mib))
        trs <- if (is.null(tr)) NULL else tr[tr$label == paste0("control|", al$step), ]
        add("tree sampler saw the step and its child process (tree peak at least 150 MiB above VmHWM)", job, !is.null(trs) && nrow(trs) > 0 && max(trs$n_procs) >= 2 && max(trs$tree_rss_mib) >= al$vmhwm_mib + 150,
            sprintf("tree peak %.0f MiB, procs %d, %d samples", if (!is.null(trs) && nrow(trs)) max(trs$tree_rss_mib) else NA, if (!is.null(trs) && nrow(trs)) max(trs$n_procs) else 0L, if (is.null(trs)) 0L else nrow(trs)))
    } else add("1 GiB control ran (before, allocation and idle steps)", job, FALSE)
    add("online-call spacing: two spaced calls log at least 1.9 s apart from the wall time", job, nrow(sp) == 1L && isTRUE(sp$spacing_s >= 1.9) && isTRUE(sp$wall_s_excl_spacing < sp$wall_s_total), if (nrow(sp) == 1L) sprintf("spacing %.2f s", sp$spacing_s) else "no step")
    ome_steps <- st[!grepl("^control", st$context) & st$status == "ok", ]
    long <- ome_steps[ome_steps$wall_s_excl_spacing >= 2, ]
    seen <- if (nrow(long) && !is.null(tr)) vapply(seq_len(nrow(long)), function(i) any(tr$label == paste0(long$context[[i]], "|", long$step[[i]])), logical(1)) else logical()
    add("every app step of 2 s or more has sampler rows", job, length(seen) > 0L && all(seen), sprintf("%d of %d", sum(seen), length(seen)))
    # the app path: what the lifecycle exists to show before a counted run
    us <- rd(d, "units-status.tsv"); ur <- rd(d, "unit-results.tsv"); pl <- rd(d, "units.tsv")
    if (grepl("^lc-", job)) {   # a unit that left no status row (a crashed child) is a FAIL, not an absence (F35)
        miss <- if (is.null(pl)) "no units.tsv" else setdiff(pl$unit, if (is.null(us)) character() else us$unit)
        add("every planned unit has a status row", job, !is.null(pl) && !length(miss), paste(miss, collapse = ","))
    }
    if (grepl("^lc-", job) && job != "lc-integration") {
        ome <- sub("^lc-", "", job)
        add("every unit completed", job, !is.null(us) && all(us$status == "completed"), if (is.null(us)) "no status" else paste(us$unit, us$status, sep = "=", collapse = "; "))
        add("every unit has a DA table with tested features", job, !is.null(ur) && all(ur$exit == "completed") && all(ur$n_tested > 0), if (is.null(ur)) "no results" else paste(ur$unit, ur$n_tested, sep = "=", collapse = "; "))
        dr <- rd(d, "design-record.tsv")
        add("design read back from the app for every unit", job, !is.null(dr) && all(dr$value[dr$field %in% c("design_columns", "formula")] != "unreadable"), if (is.null(dr)) "no design-record.tsv" else paste(unique(dr$value[dr$field == "formula"]), collapse = " | "))
        if (ome != "transcriptomics") {
            b <- if (is.null(dr)) NULL else dr[dr$arm == "batch" & dr$field == "ruv_inputs", ]
            add("batch arm: the app ran with batch_in_model, and its design carries the batch column", job,
                !is.null(b) && nrow(b) > 0 && all(grepl("batch_in_model", b$value)) && any(grepl("(^|;)batch(;|$)", dr$value[dr$arm == "batch" & dr$field == "design_columns"])),
                if (!is.null(b) && nrow(b)) paste(b$value, collapse = " | ") else "no batch unit recorded")
        }
        full <- if (is.null(us)) character() else grep("^lc-full-", us$unit, value = TRUE)
        add("full-n unit completed and its step rows exist (null jobs can be timed)", job, length(full) == 1L && any(st$context == full), paste(full, collapse = ","))
        if (ome %in% c("proteomics", "transcriptomics")) {
            m <- rd(d, paste0("membership-", ome, ".tsv"))
            add("g:Profiler membership table written at full n (term ids and sizes)", job, !is.null(m) && nrow(m) > 100 && all(c("set", "term_size_in_background") %in% names(m)), if (is.null(m)) "none" else sprintf("%d sets", nrow(m)))
        }
        if (ome == "proteomics") {
            pe <- rd(d, "prot-enrichment-terms.tsv"); ps <- rd(d, "prot-enrichment-status.tsv")
            add("proteomics enrichment ran through the app entry point and returned term rows", job, !is.null(ps) && any(ps$status == "ran") && !is.null(pe) && nrow(pe) > 0, if (is.null(ps)) "no status" else paste(ps$unit, ps$status, sep = "=", collapse = "; "))
            # F31: the call ran outside the app's test mode, and the terms are not the test double's five fixed rows
            double <- k347_term_key(c("GO:0006915", "GO:0007049", "GO:0005739", "KEGG:04110", "REAC:R-HSA-109582"))
            add("enrichment ran outside test mode, with a named service", job, !is.null(ps) && all(as.logical(ps$test_mode) %in% FALSE) && all(nzchar(ps$service) & ps$service != "none" & !is.na(ps$service)), if (is.null(ps)) "no status" else paste(unique(ps$service), collapse = "|"))
            add("enrichment terms are real (not the test double's five E2E terms)", job, !is.null(pe) && nrow(pe) > 0 && !setequal(unique(pe$key), double) && length(unique(pe$key)) > 5, if (is.null(pe)) "none" else sprintf("%d distinct terms", length(unique(pe$key))))
            nl <- if (!is.null(ps)) ps[grepl("^lc-null-", ps$unit), ] else NULL
            add("the permuted unit's enrichment ran (the counted enrichment null depends on it)", job, !is.null(nl) && nrow(nl) == 1L && nl$status == "ran", if (is.null(nl)) "no row" else nl$status)
        }
    }
    if (job == "lc-integration") {
        add("both integration units completed", job, !is.null(us) && all(us$status == "completed") && nrow(us) == 2L, if (is.null(us)) "no status" else paste(us$unit, us$status, sep = "=", collapse = "; "))
        as <- list.files(file.path(d, "integration"), "-association\\.tsv$", full.names = TRUE)
        a1 <- if (length(as)) k347_read_tsv(as[[1L]]) else NULL
        add("association tested: raw table with factor, p_value, p_adjusted", job, !is.null(a1) && all(c("factor", "p_value", "p_adjusted") %in% names(a1)) && any(is.finite(a1$p_adjusted)), if (is.null(a1)) "none" else paste(names(a1), collapse = ","))
        string_rows <- list.files(file.path(d, "integration"), "string-targets\\.tsv$")
        add("STRING extraction exercised on a real answer (needs STRING_API_KEY in the lifecycle run)", job, length(string_rows) > 0, sprintf("%d STRING target tables", length(string_rows)))
        cam <- list.files(file.path(d, "integration"), "-sizes\\.tsv$")
        add("KEGG/Reactome camera tables extracted (sizes written)", job, length(cam) > 0, sprintf("%d size tables", length(cam)))
        vc <- rd(d, "direction-vocabulary.tsv")
        add("direction words of STRING and camera were readable (no unreadable value)", job, !is.null(vc) && all(c("string", "camera") %in% vc$engine), if (is.null(vc)) "none" else paste(vc$engine, vc$values, sep = ": ", collapse = " | "))
        ori <- list.files(file.path(d, "integration"), "-orientation\\.tsv$", full.names = TRUE)
        o1 <- if (length(ori)) k347_read_tsv(ori[[1L]]) else NULL
        add("factor orientation recorded with the app's direction sign", job, !is.null(o1) && all(c("sign_icu_raw", "direction_sign", "orientation") %in% names(o1)) && !all(is.na(o1$direction_sign)) && all(!is.na(o1$sign_icu_raw) & abs(o1$sign_icu_raw) == 1), if (is.null(o1)) "none" else sprintf("%d factors", nrow(o1)))
        dl <- rd(d, "service-downloads.tsv")
        add("KEGG and Reactome tables downloaded once per URL", job, !is.null(dl) && !anyDuplicated(dl$url), if (is.null(dl)) "none" else sprintf("%d downloads", nrow(dl)))
    }
}
for (j in c("lc-proteomics", "lc-transcriptomics", "lc-lipidomics", "lc-metabolomics", "lc-integration"))
    if (!j %in% sub("^k347-", "", basename(list.dirs(a$`in`, recursive = FALSE)))) add("job folder present", j, FALSE, "no artifact of this job")
if (!length(rows)) k347_stop("no job folder under ", a$`in`)
res <- do.call(rbind, rows)
k347_write_tsv(res, file.path(a$out, "lifecycle-check.tsv"))
print(res)
cat(sum(res$verdict == "FAIL"), "check(s) FAIL of", nrow(res), "\n")
