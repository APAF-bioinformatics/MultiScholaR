# KIT-347 lifecycle check: does the instrumentation observe the intended work through completion and failure, and did the app
# path run? Rscript lifecycle-check.R --in <job folders> --out <dir>
# Reads measure/steps.tsv and measure/tree.tsv of every job (and the job's tables); writes lifecycle-check.tsv (check, job,
# verdict, detail). Every instrument check can fail: a failed clear_refs reset, a wrong gc figure, missing call spacing, a
# sampler that missed the child process (tested in test-lifecycle-check.R against deliberately broken inputs).
# VAL-870: every app-path check reads EVERY file of its kind (not the first), and the files that hide a failure are read too:
# hook-errors.tsv, the omics file of each integration unit, the step statuses and skip lines of the enrichment, the service versions,
# the support refits; a header-only STRING table and an "unavailable" service are not a pass.
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "lib.R"))
a <- k347_args()
rows <- list()
add <- function(check, job, ok, detail = "") rows[[length(rows) + 1L]] <<- data.frame(check = check, job = job, verdict = if (isTRUE(ok)) "PASS" else "FAIL", detail = detail)
rd1 <- function(p) if (file.exists(p) && isTRUE(file.size(p) > 0)) tryCatch(suppressWarnings(k347_read_tsv(p)), error = function(e) NULL)   # a 0-byte or unparseable file is NULL
rd <- function(d, f) rd1(file.path(d, f))
INT_OMICS <- c("Lipidomics", "Metabolomics", "Proteomics", "Transcriptomics")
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
    zt <- st[st$step == "control_zero_term_enrich_rows", ]
    add("zero-term enrichment answers read as results (control step: every engine's 0-row and 0 x 0 table gives 0 rows)", job, nrow(zt) == 1L && identical(zt$status, "ok"), if (nrow(zt) == 1L) zt$status else "no step")
    ome_steps <- st[!grepl("^control", st$context) & st$status == "ok", ]
    long <- ome_steps[ome_steps$wall_s_excl_spacing >= 2, ]
    seen <- if (nrow(long) && !is.null(tr)) vapply(seq_len(nrow(long)), function(i) any(tr$label == paste0(long$context[[i]], "|", long$step[[i]])), logical(1)) else logical()
    add("every app step of 2 s or more has sampler rows", job, length(seen) > 0L && all(seen), sprintf("%d of %d", sum(seen), length(seen)))
    # the app path: what the lifecycle exists to show before a counted run
    us <- rd(d, "units-status.tsv"); ur <- rd(d, "unit-results.tsv"); pl <- rd(d, "units.tsv")
    if (grepl("^lc-", job)) {   # a unit that left no status row (a crashed child) is a FAIL, not an absence (F35)
        miss <- if (is.null(pl)) "no units.tsv" else setdiff(pl$unit, if (is.null(us)) character() else us$unit)
        add("every planned unit has a status row", job, !is.null(pl) && !length(miss), paste(miss, collapse = ","))
        he <- file.path(d, "hook-errors.tsv"); h <- rd(d, "hook-errors.tsv")
        add("no hook error in any unit (hook-errors.tsv is absent or has no row)", job, !file.exists(he) || (!is.null(h) && nrow(h) == 0L), if (is.null(h)) "" else paste(h$unit, collapse = ","))
    }
    if (grepl("^lc-", job) && job != "lc-integration") {
        ome <- sub("^lc-", "", job)
        add("every unit completed", job, !is.null(us) && all(us$status == "completed"), if (is.null(us)) "no status" else paste(us$unit, us$status, sep = "=", collapse = "; "))
        add("every unit has a DA table with tested features", job, !is.null(ur) && all(ur$exit == "completed") && all(ur$n_tested > 0), if (is.null(ur)) "no results" else paste(ur$unit, ur$n_tested, sep = "=", collapse = "; "))
        dr <- rd(d, "design-record.tsv")
        add("design read back from the app for every unit", job, !is.null(dr) && !is.null(us) && all(us$unit %in% dr$unit[dr$field == "formula"]) && all(dr$value[dr$field %in% c("design_columns", "formula")] != "unreadable"),
            if (is.null(dr)) "no design-record.tsv" else paste(unique(dr$value[dr$field == "formula"]), collapse = " | "))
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
            add("g:Profiler membership table written at full n by the primary arm's unit (term ids, sizes, and its own tag)", job,
                !is.null(m) && nrow(m) > 100 && all(c("tag", "set", "term_size_in_background") %in% names(m)) && all(m$tag == paste0("lc-full-", ome)), if (is.null(m)) "none" else sprintf("%d sets, tag %s", nrow(m), paste(unique(m$tag), collapse = ",")))
        }
        if (ome == "proteomics") {
            pe <- rd(d, "prot-enrichment-terms.tsv"); ps <- rd(d, "prot-enrichment-status.tsv")
            add("proteomics enrichment ran through the app entry point and returned term rows", job, !is.null(ps) && any(ps$status == "ran") && !is.null(pe) && nrow(pe) > 0, if (is.null(ps)) "no status" else paste(ps$unit, ps$status, sep = "=", collapse = "; "))
            fp <- if (is.null(ps)) NULL else ps[ps$unit == "lc-full-proteomics", , drop = FALSE]
            add("the full-n unit's enrichment ran with a named g:Profiler service (\"unavailable\" is not a pass) and no list left untested", job,
                !is.null(fp) && nrow(fp) == 1L && identical(fp$status, "ran") && grepl("^gprofiler", fp$service) && isTRUE(fp$lists_not_tested - fp$lists_not_tested_empty == 0L), if (is.null(fp) || !nrow(fp)) "no status row" else paste(fp$status, fp$service, fp$lists_not_tested))
            # F31: the call ran outside the app's test mode, and the terms are not the test double's five fixed rows
            double <- k347_term_key(c("GO:0006915", "GO:0007049", "GO:0005739", "KEGG:04110", "REAC:R-HSA-109582"))
            add("enrichment ran outside test mode, with a named service", job, !is.null(ps) && all(as.logical(ps$test_mode) %in% FALSE) && all(nzchar(ps$service) & ps$service != "none" & !is.na(ps$service)), if (is.null(ps)) "no status" else paste(unique(ps$service), collapse = "|"))
            add("enrichment terms are real (not the test double's five E2E terms)", job, !is.null(pe) && nrow(pe) > 0 && !setequal(unique(pe$key), double) && length(unique(pe$key)) > 5, if (is.null(pe)) "none" else sprintf("%d distinct terms", length(unique(pe$key))))
            nl <- if (!is.null(ps)) ps[grepl("^lc-null-", ps$unit), ] else NULL
            add("the permuted unit's enrichment ran (the counted enrichment null depends on it)", job, !is.null(nl) && nrow(nl) == 1L && nl$status == "ran", if (is.null(nl)) "no row" else nl$status)
        }
    }
    if (job == "lc-integration") {
        I <- file.path(d, "integration")
        add("both integration units completed", job, !is.null(us) && all(us$status == "completed") && nrow(us) == 2L, if (is.null(us)) "no status" else paste(us$unit, us$status, sep = "=", collapse = "; "))
        pu <- if (is.null(pl)) character() else pl$unit
        as <- list.files(I, "-association\\.tsv$", full.names = TRUE)
        a_all <- lapply(as, rd1)
        add("association tested for every unit: raw table with factor, p_value, p_adjusted and a finite p_adjusted", job, length(as) == length(pu) && length(as) > 0L &&
            all(vapply(a_all, function(x) !is.null(x) && all(c("factor", "p_value", "p_adjusted") %in% names(x)) && any(is.finite(x$p_adjusted)), logical(1))), sprintf("%d association tables for %d units", length(as), length(pu)))
        om <- list.files(I, "-omics\\.tsv$", full.names = TRUE)
        om_ok <- vapply(om, function(p) { x <- rd1(p); !is.null(x) && all(c("Omic", "Status") %in% names(x)) && setequal(x$Omic[x$Status == "ready"], INT_OMICS) }, logical(1))
        add("every integration unit was fitted on four omes, all ready (a missing ome export is not a pass)", job, length(om) == length(pu) && length(om) > 0L && all(om_ok), sprintf("%d of %d omics tables list all four", sum(om_ok), length(pu)))
        en <- st[grepl("^int:enrich:", st$step), ]
        add("every enrichment step of the integration unit ended ok", job, nrow(en) > 0L && all(en$status == "ok"), if (nrow(en)) paste(en$step, en$status, sep = "=", collapse = "; ") else "no int:enrich step")
        sk <- list.files(I, "-skipped\\.txt$", full.names = TRUE)
        # a skip line counts only for a view that carries a scored target (metabolite KEGG, protein STRING, RNA STRING; targets.tsv) and was not skipped
        # for lack of an identifier column: the same rule as aggregate.R's skipped_by_service (VAL-870). Lipid views and the metabolite Reactome view have no scored target.
        skip_lines <- unlist(lapply(sk, function(p) trimws(readLines(p, warn = FALSE)))); skip_lines <- skip_lines[nzchar(skip_lines) & skip_lines != "none"]
        scored <- (grepl("^metabolomics", skip_lines, ignore.case = TRUE) & grepl("kegg", skip_lines, ignore.case = TRUE)) | (grepl("^(proteomics|transcriptomics)", skip_lines, ignore.case = TRUE) & grepl("string", skip_lines, ignore.case = TRUE))
        scored <- scored & !grepl("no identifier column", skip_lines)
        add("no view with a scored target was skipped by a service (skip lines of unscored views and of views with no identifier column do not count)", job, length(sk) > 0L && !any(scored), sprintf("%d skip files, %d lines, %d on scored views", length(sk), length(skip_lines), sum(scored)))
        string_files <- list.files(I, "string-targets\\.tsv$", full.names = TRUE)
        string_n <- vapply(string_files, function(p) { x <- rd1(p); if (is.null(x)) NA_integer_ else nrow(x) }, integer(1))
        sz <- rd(d, "string-answer-sizes.tsv")
        add("STRING extraction exercised on a real answer with terms (needs STRING_API_KEY; a header-only table alone is not a pass)", job, length(string_files) > 0L && !anyNA(string_n) && (any(string_n > 0L) || (!is.null(sz) && all(sz$results_tsv_bytes > 0))),
            sprintf("%d STRING target tables, %d rows in all; answers %s bytes", length(string_files), sum(string_n, na.rm = TRUE), if (is.null(sz)) "none" else paste(sz$results_tsv_bytes, collapse = "/")))
        cam <- list.files(I, "-sizes\\.tsv$", full.names = TRUE)
        add("KEGG/Reactome camera tables extracted (sizes written, non-empty)", job, length(cam) > 0L && all(vapply(cam, function(p) { x <- rd1(p); !is.null(x) && nrow(x) > 0L }, logical(1))), sprintf("%d size tables", length(cam)))
        vc <- rd(d, "direction-vocabulary.tsv")
        add("direction words of STRING and camera were readable (no unreadable value)", job, !is.null(vc) && all(c("string", "camera") %in% vc$engine), if (is.null(vc)) "none" else paste(vc$engine, vc$values, sep = ": ", collapse = " | "))
        ori <- list.files(I, "-orientation\\.tsv$", full.names = TRUE)
        o_ok <- vapply(ori, function(p) { o1 <- rd1(p); !is.null(o1) && all(c("sign_icu_raw", "direction_sign", "orientation") %in% names(o1)) && !all(is.na(o1$direction_sign)) && all(!is.na(o1$sign_icu_raw) & abs(o1$sign_icu_raw) == 1) }, logical(1))
        add("factor orientation recorded with the app's direction sign, for every unit that has one", job, length(ori) > 0L && all(o_ok), sprintf("%d orientation tables", length(ori)))
        dl <- rd(d, "service-downloads.tsv")
        mapping <- if (is.null(dl)) NULL else dl[!grepl("/info/kegg$|/database/version$", dl$url), ]
        add("KEGG and Reactome mapping tables downloaded once per URL", job, !is.null(mapping) && nrow(mapping) > 0L && !anyDuplicated(mapping$url), if (is.null(mapping)) "none" else sprintf("%d downloads", nrow(mapping)))
        sv <- rd(d, "service-versions.tsv")
        add("service versions recorded: STRING's answer version and the KEGG and Reactome release replies", job,
            !is.null(sv) && any(grepl("string", tolower(sv$set)) & sv$field == "version" & nzchar(sv$value)) && any(grepl("/info/kegg$", sv$field)) && (!any(grepl("reactome", dl$url, ignore.case = TRUE)) || any(grepl("/database/version$", sv$field))),
            if (is.null(sv)) "no service-versions.tsv" else sprintf("%d rows", nrow(sv)))
        sup <- list.files(I, "-support\\.tsv$", full.names = TRUE)
        sup_ok <- vapply(sup, function(p) { x <- rd1(p); !is.null(x) && all(c("factor", "status", "refits") %in% names(x)) && all(is.finite(x$refits)) }, logical(1))
        add("KIT-349 support status and refit count recorded for every unit", job, length(sup) == length(pu) && length(sup) > 0L && all(sup_ok), sprintf("%d support tables", length(sup)))
    }
}
for (j in c("lc-proteomics", "lc-transcriptomics", "lc-lipidomics", "lc-metabolomics", "lc-integration"))
    if (!j %in% sub("^k347-", "", basename(list.dirs(a$`in`, recursive = FALSE)))) add("job folder present", j, FALSE, "no artifact of this job")
if (!length(rows)) k347_stop("no job folder under ", a$`in`)
res <- do.call(rbind, rows)
k347_write_tsv(res, file.path(a$out, "lifecycle-check.tsv"))
print(res)
cat(sum(res$verdict == "FAIL"), "check(s) FAIL of", nrow(res), "\n")
