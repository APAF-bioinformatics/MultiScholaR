# KIT-347 aggregation to the decision tables (aggregate tables only; no patient-level data is read or written).
#   Rscript aggregate.R freeze --in <job folders> --out <dir>
#       writes pairs.tsv (the scored (set, view, engine) pairs) from FULL membership tables only: term ids and the number of
#       measured members of every annotated set, never a p-value or a significance-filtered term table (N7, F12); prints its
#       sha256. No outcome table is written or printed by this mode (F17).
#   Rscript aggregate.R report --in <job folders> --out <dir> --pairs <frozen pairs.tsv>
# `--in` is one or more folders separated by ":"; each holds one folder per job (the artifacts of a run, or of several runs:
# a unit that appears twice is kept once, the completed one; F18). A job folder holds unit-results.tsv, units-status.tsv,
# prot-enrichment-terms.tsv, integration/, measure/ and the membership tables. A gating FAIL is reported as the result
# (ticket section 6); nothing is re-run.
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "lib.R"))
cmd <- commandArgs(trailingOnly = TRUE)[[1L]]
a <- k347_args(commandArgs(trailingOnly = TRUE)[-1L])
targets <- k347_read_tsv(file.path(here, "targets.tsv"))
roots <- strsplit(a$`in`, ":", fixed = TRUE)[[1L]]
# the current run's jobs first, then earlier runs newest first (run ids sort numerically): where a unit appears twice (a `units=`
# re-dispatch), the newest copy is read first (R2)
if (length(roots) > 1L) roots <- c(roots[[1L]], roots[-1L][order(-suppressWarnings(as.numeric(basename(roots[-1L]))))])
dirs <- unlist(lapply(roots, function(r) list.dirs(r, recursive = FALSE)))
dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
out <- function(x, name) { k347_write_tsv(x, file.path(a$out, name)); invisible(x) }

# which views an engine can score (VAL-831: per-omic enrichment is proteomics only; integration enrichment every view)
ENGINE_VIEWS <- list(proteomics_gprofiler = "protein", integration_string = c("protein", "rna"), integration_kegg = "metabolite")
VIEW_OME <- c(protein = "proteomics", rna = "transcriptomics", metabolite = "metabolomics")

collect <- function(rel) {
    parts <- lapply(dirs, function(d) {
        f <- file.path(d, rel)
        if (!file.exists(f)) return(NULL)
        x <- k347_read_tsv(f)
        if (nrow(x)) x$job <- basename(d)
        x
    })
    parts <- Filter(function(x) !is.null(x) && nrow(x), parts)
    if (length(parts)) do.call(rbind, parts)
}
# one row per unit: the completed one wins, then the first seen
dedupe_units <- function(x, col = "unit", ok = "completed", status = "status") {
    if (is.null(x) || !nrow(x)) return(x)
    done <- if (status %in% names(x)) as.integer(x[[status]] == ok) else 0L
    x <- x[order(-done), , drop = FALSE]
    x[!duplicated(x[[col]]), , drop = FALSE]
}

# The state of the full-n enrichment inputs of the scored views (F01): "ran" when the call completed and wrote its table (an empty
# table is a result), else the reason it is missing. A result that ran beats a failed copy of the same unit (a `units=` re-dispatch),
# and among equals the newest copy (`dirs` is newest first) counts (R2); the full-n integration unit is read from ONE copy, so its
# association, orientation and tables never mix two runs. `report` = the factors that count are the associated ones of that copy
# (a copy with none has no integration input to miss: the integration gate reads FAIL, R1); freeze mode takes every factor enriched.
int_copy_rows <- function(d, report) {
    sf <- file.path(d, "measure", "steps.tsv")
    st <- if (file.exists(sf)) { x <- k347_read_tsv(sf); x[grepl("^int:enrich:", x$step) & x$context == "full-int", , drop = FALSE] } else NULL
    af <- file.path(d, "integration", "full-int-association.tsv")
    fs <- if (report) { if (file.exists(af)) { x <- k347_read_tsv(af); x$factor[which(x$p_adjusted < K347$alpha)] } else character() }
        else if (is.null(st)) character() else sub("^int:enrich:", "", st$step)
    files <- list.files(file.path(d, "integration"), "^full-int-.*-targets\\.tsv$")
    skipped <- unlist(lapply(list.files(file.path(d, "integration"), "^full-int-.*-skipped\\.txt$", full.names = TRUE), readLines, warn = FALSE))
    combos <- list(list(view = "protein", ome = "proteomics", engine = "integration_string", pat = "_string-targets"),
        list(view = "rna", ome = "transcriptomics", engine = "integration_string", pat = "_string-targets"),
        list(view = "metabolite", ome = "metabolomics", engine = "integration_kegg", pat = "_kegg-targets"))
    rows <- list()
    # freeze mode: a completed copy that enriched no factor at all has no enrichment input (report mode: no associated factor is a result, R1)
    if (!report && !length(fs)) for (cb in combos) rows[[length(rows) + 1L]] <- data.frame(view = cb$view, engine = cb$engine, factor = NA_character_, status = "step_not_run", stringsAsFactors = FALSE)
    for (f in fs) for (cb in combos) {
        step <- if (is.null(st)) NA_character_ else st$status[st$step == paste0("int:enrich:", f)]
        status <- if (!length(step) || is.na(step[[1L]])) "step_not_run" else if (step[[1L]] != "ok") paste0("step_", step[[1L]])
            else if (any(grepl(paste0("^", cb$ome), skipped) & grepl(if (cb$engine == "integration_kegg") "kegg" else "string", skipped, ignore.case = TRUE) & !grepl("no identifier column", skipped))) "skipped_by_service"
            else if (!any(grepl(paste0("^full-int-", f, "-", cb$ome, ".*", cb$pat, "\\.tsv$"), files))) "no_table" else "ran"
        rows[[length(rows) + 1L]] <- data.frame(view = cb$view, engine = cb$engine, factor = f, status = status, stringsAsFactors = FALSE)
    }
    if (length(rows)) do.call(rbind, rows) else data.frame(view = character(), engine = character(), factor = character(), status = character())
}
# A folder is a copy of a full-n unit only when its own units-status.tsv says that unit completed (S1): a re-dispatch that died early
# leaves step rows but no tables, and must neither count as "all ran" nor displace an earlier copy that has results.
unit_completed <- function(d, unit) {
    f <- file.path(d, "units-status.tsv")
    file.exists(f) && { x <- k347_read_tsv(f); any(x$unit == unit & x$status == "completed") }
}
int_copy_dir <- function(report) {
    cands <- dirs[vapply(dirs, unit_completed, logical(1), unit = "full-int")]
    for (d in cands) if (all(int_copy_rows(d, report)$status == "ran")) return(d)
    if (length(cands)) cands[[1L]] else NULL
}
full_inputs <- function(report = FALSE) {
    ps <- unlist(lapply(dirs, function(d) { f <- file.path(d, "prot-enrichment-status.tsv"); if (!file.exists(f)) return(NULL)
        x <- k347_read_tsv(f); x$status[x$unit == "full-proteomics"] }))
    rows <- list(data.frame(view = "protein", engine = "proteomics_gprofiler", factor = NA_character_,
        status = if (!length(ps)) "not_found" else if ("ran" %in% ps) "ran" else ps[[1L]], stringsAsFactors = FALSE))
    d <- int_copy_dir(report)
    if (is.null(d)) for (cb in list(c("protein", "integration_string"), c("rna", "integration_string"), c("metabolite", "integration_kegg")))
        rows[[length(rows) + 1L]] <- data.frame(view = cb[[1L]], engine = cb[[2L]], factor = NA_character_, status = "not_found", stringsAsFactors = FALSE)
    else rows[[length(rows) + 1L]] <- int_copy_rows(d, report)
    do.call(rbind, rows)
}

if (cmd == "freeze") {
    read_membership <- function(ome) {
        # the newest folder whose own status says full-<ome> completed; no pooling across copies (S3)
        fs <- unlist(lapply(dirs, function(d) { f <- file.path(d, paste0("membership-", ome, ".tsv")); f[file.exists(f) && unit_completed(d, paste0("full-", ome))] }))
        if (!length(fs)) k347_stop("no membership table for ", ome, "; the full-n ", ome, " unit did not complete and write one")
        x <- k347_read_tsv(fs[[1L]])
        # the sizes follow the primary arm's full-n unit (VAL-844); a table written by another unit (the batch arm) stops the freeze (F03)
        if (!all(x$tag == paste0("full-", ome))) k347_stop("the ", ome, " membership table was written by ", paste(unique(x$tag), collapse = ", "), ", not by full-", ome)
        x <- x[order(-x$term_size_in_background), ]
        x[!duplicated(x$set), c("set", "term_size_in_background")]
    }
    int_dir <- int_copy_dir(FALSE)   # the camera sizes come from the one copy of the full-n integration unit that is read
    camera <- if (is.null(int_dir)) character() else list.files(file.path(int_dir, "integration"), "^full-int-.*-sizes\\.tsv$", full.names = TRUE)
    mem <- list(protein = read_membership("proteomics"), rna = read_membership("transcriptomics"))
    if (length(camera)) {
        cam <- do.call(rbind, lapply(camera, k347_read_tsv))
        cam <- cam[grepl("^metabolomics.* kegg$", cam$set) & !is.na(cam$key), ]
        cam <- cam[order(-cam$size), ]; cam <- cam[!duplicated(cam$key), ]
        mem$metabolite <- data.frame(set = cam$key, term_size_in_background = as.integer(cam$size))
    }
    rows <- list()
    for (i in seq_len(nrow(targets))) {
        engines <- strsplit(targets$engine[[i]], ";")[[1L]]; views <- strsplit(targets$view[[i]], ";")[[1L]]
        for (e in engines) for (v in intersect(views, ENGINE_VIEWS[[e]])) {
            if (is.null(mem[[v]])) k347_stop("no membership table for the ", v, " view (", e, "): the full-n integration unit did not write its KEGG sizes")
            r <- k347_size_rule(targets$term_key[[i]], v, mem[[v]])
            rows[[length(rows) + 1L]] <- cbind(set_id = targets$set[[i]], role = targets$role[[i]], expected = targets$expected[[i]], engine = e, r)
        }
    }
    pairs <- do.call(rbind, rows)
    # the status of every full-n enrichment call, with no outcome: a missing one is re-dispatched (`units=`) before pairs.tsv is committed (F01)
    st <- full_inputs(FALSE)
    k347_write_tsv(st, file.path(a$out, "full-enrichment-status.tsv"))
    cat(paste0("enrichment input ", st$view, " ", st$engine, ifelse(is.na(st$factor), "", paste0(" ", st$factor)), ": ", st$status), sep = "\n")
    if (!all(st$status == "ran")) cat("ENRICHMENT INCOMPLETE: re-dispatch the missing calls with units= before pairs.tsv is committed\n")
    k347_write_tsv(pairs, file.path(a$out, "pairs.tsv"))
    sha <- k347_sha256(file.path(a$out, "pairs.tsv"))
    writeLines(sha, file.path(a$out, "pairs.sha256"))
    cat("pairs.tsv sha256", sha, "\n")
    cat(nrow(pairs), "pairs,", sum(pairs$scored), "scored\n")
    quit(status = 0L)
}

# ---- report -----------------------------------------------------------------------------------------------------------
status <- dedupe_units(collect("units-status.tsv"))
res <- dedupe_units(collect("unit-results.tsv"), "unit", "completed", "exit")
# the full-n proteomics terms come from one copy: the newest whose call ran, else the newest that completed (S3); other units are unique
full_prot_dir <- local({
    ds <- dirs[vapply(dirs, unit_completed, logical(1), unit = "full-proteomics")]
    ran <- Filter(function(d) { f <- file.path(d, "prot-enrichment-status.tsv"); file.exists(f) && { x <- k347_read_tsv(f); any(x$unit == "full-proteomics" & x$status == "ran") } }, ds)
    if (length(ran)) ran[[1L]] else if (length(ds)) ds[[1L]] else ""
})
pe <- local({
    parts <- lapply(dirs, function(d) {
        f <- file.path(d, "prot-enrichment-terms.tsv"); if (!file.exists(f)) return(NULL)
        x <- k347_read_tsv(f); x <- x[x$tag != "full-proteomics" | d == full_prot_dir, , drop = FALSE]
        if (nrow(x)) { x$job <- basename(d); x }
    })
    parts <- Filter(Negate(is.null), parts)
    if (length(parts)) do.call(rbind, parts)
})
pstat <- dedupe_units(collect("prot-enrichment-status.tsv"), "unit", "ran", "status")
if (!is.null(status)) out(as.data.frame(table(kind = status$kind, status = status$status)), "units-by-status.tsv")
planned <- collect("units.tsv")   # planned units with no status row (a killed child or job): reported, never silently absent
if (!is.null(planned)) { miss <- setdiff(unique(planned$unit), if (is.null(status)) character() else status$unit); out(data.frame(unit = miss), "units-without-status.tsv") }
full_int_dir <- int_copy_dir(TRUE) %||% ""
int_all <- function(suffix) {
    fs <- unlist(lapply(dirs, function(d) list.files(file.path(d, "integration"), suffix, full.names = TRUE)))
    fs <- fs[!grepl("^full-int-", basename(fs)) | dirname(dirname(fs)) == full_int_dir]   # the full-n integration unit: one copy (R2)
    if (!length(fs)) return(NULL)
    parts <- lapply(fs, function(f) { x <- k347_read_tsv(f); if (nrow(x)) { if (!"unit" %in% names(x)) x$unit <- if ("tag" %in% names(x)) x$tag else sub(suffix, "", basename(f)); x } })
    parts <- Filter(Negate(is.null), parts)
    if (length(parts)) do.call(rbind, parts)
}

# 1. null calibration (gating), per ome: permutations with any feature at Benjamini-Hochberg < 0.05 (computed from p, F13)
perm <- if (is.null(res)) data.frame(unit = character(), ome = character(), exit = character(), n_bh_sig = integer(), share_p05 = numeric(), n_tested = integer()) else res[grepl("^null-", res$unit), ]
gate <- NULL
for (o in unique(c(perm$ome, "proteomics", "transcriptomics", "lipidomics", "metabolomics"))) {
    p <- perm[perm$ome == o & perm$exit == "completed", ]
    k <- sum(p$n_bh_sig > 0, na.rm = TRUE); mx <- k347_gate_max(100L)
    gate <- rbind(gate, data.frame(ome = o, completed_permutations = nrow(p), planned = 100L, with_any_discovery = k, max_allowed = mx,
        verdict = if (nrow(p) < 100L) "INCOMPLETE" else if (k <= mx) "PASS" else "FAIL"))
    if (nrow(p)) out(cbind(ome = o, k347_share_summary(p$share_p05, round(stats::median(p$n_tested)))), paste0("calibration-share-", o, ".tsv"))
}
if (!is.null(gate)) out(gate, "gate-null-discovery.tsv")
# the proteomics enrichment null: any pathway at adjusted p < 0.05; the denominator is the permutations whose enrichment ran
# (a permutation with no list leaves no terms and counts as no discovery; one whose enrichment did not run is missing)
if (!is.null(pstat)) {
    ran <- pstat$unit[grepl("^null-proteomics", pstat$unit) & pstat$status == "ran"]
    sig <- if (is.null(pe)) character() else unique(pe$tag[grepl("^null-proteomics", pe$tag) & pe$p_adjusted < K347$alpha])
    k <- length(intersect(sig, ran)); mx <- k347_gate_max(100L)
    out(data.frame(permutations_with_enrichment_run = length(ran), planned = 100L, with_any_significant_pathway = k, max_allowed = mx,
        verdict = if (length(ran) < 100L) "INCOMPLETE" else if (k <= mx) "PASS" else "FAIL"), "gate-null-enrichment.tsv")
} else out(data.frame(permutations_with_enrichment_run = 0L, planned = 100L, with_any_significant_pathway = NA_integer_, max_allowed = k347_gate_max(100L), verdict = "INCOMPLETE"), "gate-null-enrichment.tsv")
assoc <- int_all("-association\\.tsv$")
if (!is.null(assoc) && !is.null(status)) {
    done <- status$unit[grepl("^intnull-", status$unit) & status$status == "completed"]
    nm <- assoc[assoc$unit %in% done, ]
    k <- length(unique(nm$unit[which(nm$p_adjusted < K347$alpha)])); n <- length(done); mx <- k347_gate_max(20L)
    out(data.frame(permutations = n, planned = 20L, with_factor_associated_with_ICU = k, max_allowed = mx,
        verdict = if (n < 20L) "INCOMPLETE" else if (k <= mx) "PASS" else "FAIL"), "gate-null-mofa2.tsv")
} else out(data.frame(permutations = 0L, planned = 20L, with_factor_associated_with_ICU = NA_integer_, max_allowed = k347_gate_max(20L), verdict = "INCOMPLETE"), "gate-null-mofa2.tsv")

# 2. correctness at full n and the curve: recovery of the scored pairs (frozen before any outcome was read)
pairs <- if (!is.null(a$pairs)) k347_read_tsv(a$pairs) else NULL
empty_rows <- data.frame(key = character(), p_adjusted = numeric(), direction_icu = character(), rank = integer(), n_terms = integer())
if (is.null(pairs)) {
    writeLines("no --pairs file: the correctness gate and the recovery curves are not computed", file.path(a$out, "NOT-COMPUTED-correctness.txt"))
} else {
    pairs$scored <- as.logical(pairs$scored)
    ori <- int_all("-orientation\\.tsv$")
    tg <- int_all("-targets\\.tsv$")
    if (!is.null(tg)) {   # direction in ICU space: the engine's own word, the factor's relation to ICU and the app's sign (F14)
        o <- if (is.null(ori)) rep(NA_real_, nrow(tg)) else ori$orientation[match(paste(tg$unit, tg$factor), paste(ori$unit, ori$factor))]
        tg$direction_icu <- unlist(lapply(seq_len(nrow(tg)), function(i) k347_direction_icu(tg$direction_raw[[i]], o[[i]])))
        tg$associated <- if (is.null(assoc)) FALSE else paste(tg$unit, tg$factor) %in% paste(assoc$unit, assoc$factor)[which(assoc$p_adjusted < K347$alpha)]
        tg$view_ome <- sub("^(proteomics|transcriptomics|metabolomics|lipidomics).*$", "\\1", tg$set)
    }
    unit_recovery <- function(unit) {   # one row per pair for one unit
        do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
            p <- pairs[i, ]
            rows <- if (p$engine == "proteomics_gprofiler") {
                x <- if (is.null(pe)) NULL else pe[pe$tag == unit, , drop = FALSE]
                if (!is.null(x) && nrow(x)) data.frame(key = x$key, p_adjusted = x$p_adjusted, direction_icu = x$direction, rank = x$rank, n_terms = x$n_terms) else empty_rows
            } else if (is.null(tg)) empty_rows else {
                x <- tg[tg$unit == unit & tg$associated & tg$view_ome == VIEW_OME[[p$view]] & tg$engine == (if (p$engine == "integration_string") "string" else "camera"), , drop = FALSE]
                if (nrow(x)) data.frame(key = x$key, p_adjusted = x$p_adjusted, direction_icu = x$direction_icu, rank = x$rank, n_terms = x$n_terms) else empty_rows
            }
            cbind(unit = unit, pairs[i, c("set_id", "role", "expected", "engine", "view", "set", "scored")], k347_recovery(rows, p$set, p$expected))
        }))
    }
    done_units <- if (is.null(status)) character() else status$unit[status$status == "completed"]
    keep_engine <- function(x) x[(grepl("^(full-proteomics|curve-proteomics-|null-proteomics-)", x$unit) & x$engine == "proteomics_gprofiler") |
        (grepl("^(full-int|intcurve-|intnull-)", x$unit) & x$engine != "proteomics_gprofiler"), , drop = FALSE]
    full_units <- intersect(c("full-proteomics", "full-int"), done_units)
    # F01: a result that was never produced is "not decided" (INVALID: the input is missing; INCOMPLETE: the unit did not complete),
    # never a scientific FAIL. An empty table is a result and is scored as it is.
    want <- unique(pairs[pairs$role == "target" & pairs$scored, c("view", "engine"), drop = FALSE])
    want$unit <- ifelse(want$engine == "proteomics_gprofiler", "full-proteomics", "full-int")
    inp <- if (length(full_units)) full_inputs(TRUE) else NULL
    bad <- function(view, engine) !is.null(inp) && any(inp$view == view & inp$engine == engine & inp$status != "ran")
    why <- function(view, engine) paste(unique(paste0(inp$status[inp$view == view & inp$engine == engine & inp$status != "ran"])), collapse = ", ")
    gc <- NULL
    if (length(full_units)) {
        full <- keep_engine(do.call(rbind, lapply(full_units, unit_recovery)))
        out(full, "target-recovery-full.tsv")
        gc <- k347_gate_correctness(full)
        for (i in seq_len(nrow(gc))) if (gc$verdict[[i]] != "NO GATE (no scored target)" && bad(gc$view[[i]], gc$engine[[i]]))
            gc$verdict[[i]] <- paste0("INVALID (input missing: ", why(gc$view[[i]], gc$engine[[i]]), ")")
        out(full[full$role == "decoy", , drop = FALSE], "decoy-flags-full.tsv")   # reported, not gating
    }
    for (i in seq_len(nrow(want))) if (!(want$unit[[i]] %in% full_units) && !(!is.null(gc) && any(gc$view == want$view[[i]] & gc$engine == want$engine[[i]])))
        gc <- rbind(gc, data.frame(view = want$view[[i]], engine = want$engine[[i]], n_targets = NA_integer_, n_scored = NA_integer_, n_recovered = NA_integer_,
            verdict = paste0("INCOMPLETE (unit ", want$unit[[i]], " did not complete)")))
    if (!is.null(gc)) out(gc, "gate-correctness.tsv")
    if ("full-int" %in% full_units) {
        any_assoc <- !is.null(assoc) && any(assoc$unit == "full-int" & assoc$p_adjusted < K347$alpha, na.rm = TRUE)
        v <- k347_gate_integration(full[full$unit == "full-int", , drop = FALSE], any_assoc)
        int_bad <- any(inp$engine != "proteomics_gprofiler" & inp$status != "ran")
        if (grepl("^FAIL", v) && any_assoc && int_bad) v <- paste0("INVALID (input missing: ", paste(unique(inp$status[inp$engine != "proteomics_gprofiler" & inp$status != "ran"]), collapse = ", "), ")")
        out(data.frame(any_factor_associated = any_assoc, verdict = v), "gate-integration.tsv")
    } else out(data.frame(any_factor_associated = NA, verdict = "INCOMPLETE (unit full-int did not complete)"), "gate-integration.tsv")
    # replication curve (descriptive): per n and scored target, recovery rate, median best rank with its IQR
    curve_units <- grep("^(curve-proteomics-|intcurve-)", done_units, value = TRUE)
    if (length(curve_units)) {
        cu <- keep_engine(do.call(rbind, lapply(curve_units, unit_recovery)))
        cu$n_group <- as.integer(ifelse(grepl("^curve-", cu$unit), sub("^curve-[a-z]+-n([0-9]+)-.*$", "\\1", cu$unit), sub("^intcurve-n([0-9]+)-.*$", "\\1", cu$unit)))
        cu <- cu[cu$scored & cu$role == "target", , drop = FALSE]
        if (nrow(cu)) {
            agg <- do.call(rbind, lapply(split(cu, list(cu$engine, cu$view, cu$set_id, cu$n_group), drop = TRUE), function(g) {
                r <- g$best_rank[!is.na(g$best_rank)]
                data.frame(engine = g$engine[[1L]], view = g$view[[1L]], set_id = g$set_id[[1L]], n_group = g$n_group[[1L]], draws = nrow(g),
                    recovery_rate = mean(g$recovered), median_rank = if (length(r)) stats::median(r) else NA_real_,
                    rank_q25 = if (length(r)) unname(stats::quantile(r, .25)) else NA_real_, rank_q75 = if (length(r)) unname(stats::quantile(r, .75)) else NA_real_)
            }))
            out(agg, "curve-recovery.tsv")
        }
    }
}

# 3. top-20 Jaccard against full n (descriptive), and the mean pairwise overlap between draws (computed by the jobs from the planner's seeds)
draws <- if (is.null(res)) NULL else res[grepl("^curve-", res$unit) & res$exit == "completed", ]
if (!is.null(draws) && nrow(draws)) {
    full <- res[grepl("^full-", res$unit) & res$exit == "completed", ]
    jac <- function(x, y) { x <- strsplit(x, ";")[[1L]]; y <- strsplit(y, ";")[[1L]]; length(intersect(x, y)) / length(union(x, y)) }
    draws$n_group <- as.integer(sub("^curve-[a-z]+-n([0-9]+)-.*$", "\\1", draws$unit))
    draws$jaccard_top20_vs_full <- vapply(seq_len(nrow(draws)), function(i) { f <- full$top20[full$ome == draws$ome[[i]]]; if (length(f)) jac(draws$top20[[i]], f[[1L]]) else NA_real_ }, numeric(1))
    out(do.call(rbind, lapply(split(draws, list(draws$ome, draws$n_group), drop = TRUE), function(g)
        data.frame(ome = g$ome[[1L]], n_group = g$n_group[[1L]], draws = nrow(g), jaccard_median = stats::median(g$jaccard_top20_vs_full, na.rm = TRUE),
            jaccard_q25 = unname(stats::quantile(g$jaccard_top20_vs_full, .25, na.rm = TRUE)), jaccard_q75 = unname(stats::quantile(g$jaccard_top20_vs_full, .75, na.rm = TRUE)),
            n_bh_sig_median = stats::median(g$n_bh_sig, na.rm = TRUE)))), "curve-summary.tsv")
}
ov <- unlist(lapply(dirs, function(d) { f <- file.path(d, "overlap.tsv"); f[file.exists(f)] }))
if (length(ov)) out(k347_read_tsv(ov[[1L]]), "curve-draw-overlap.tsv")

# 4. time and memory per ome x step x size (the tree peak from the 1 s sampler; the figures include earlier steps' memory)
steps <- collect("measure/steps.tsv")
tree <- collect("measure/tree.tsv")
if (!is.null(steps)) {
    steps$tree_peak_mib <- NA_real_; steps$tree_samples <- 0L
    if (!is.null(tree)) for (i in seq_len(nrow(steps))) {
        r <- tree[tree$job == steps$job[[i]] & tree$label == paste0(steps$context[[i]], "|", steps$step[[i]]), ]
        steps$tree_samples[[i]] <- nrow(r); if (nrow(r)) steps$tree_peak_mib[[i]] <- max(r$tree_rss_mib)
    }
    out(steps, "measurement.tsv")
}
cat("report written\n")
