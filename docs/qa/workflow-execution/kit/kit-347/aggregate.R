# KIT-347 aggregation to the decision tables (aggregate tables only; no patient-level data is read or written).
#   Rscript aggregate.R freeze --in <job folders> --out <dir>
#       writes pairs.tsv (the scored (set, view, engine) pairs) from FULL membership tables only: term ids and the number of
#       measured members of every annotated set, never a p-value or a significance-filtered term table (N7, F12); prints its
#       sha256. No outcome table is written or printed by this mode (F17). When an enrichment input is missing it prints
#       ENRICHMENT INCOMPLETE, writes full-enrichment-status.tsv only (no pairs.tsv, no sha256) and exits with status 3 (W4).
#   Rscript aggregate.R report --in <job folders> --out <dir> --pairs <frozen pairs.tsv> [--plan <plan folder>]
# `--in` is one or more folders separated by ":"; each holds one folder per job (the artifacts of a run, or of several runs).
# THE ONE-COPY RULE (VAL-870): a unit can appear in several folders (a `units=` re-dispatch, a repeated run). A copy of a unit
# counts only if, for that copy's own files: units-status.tsv says the unit completed; hook-errors.tsv has no row for it; every
# output the gate needs is present and parseable (a missing, 0-byte, header-only or NA-filled file makes the copy unusable);
# and the copy is internally consistent (lists_with_terms matches the term lists written). Among the copies that count the
# newest is taken, every field is read from that ONE copy, and nothing is pooled across copies. A bad copy never displaces a
# valid one and never counts as a result: with no copy that counts, the gate reads INVALID or INCOMPLETE ("not decided").
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "lib.R"))
cmd <- commandArgs(trailingOnly = TRUE)[[1L]]
a <- k347_args(commandArgs(trailingOnly = TRUE)[-1L])
targets <- k347_read_tsv(file.path(here, "targets.tsv"))
roots <- strsplit(a$`in`, ":", fixed = TRUE)[[1L]]
# the current run's jobs first, then earlier runs newest first (run ids sort numerically): the newest copy is read first (R2)
if (length(roots) > 1L) roots <- c(roots[[1L]], roots[-1L][order(-suppressWarnings(as.numeric(basename(roots[-1L]))))])
dirs <- unlist(lapply(roots, function(r) list.dirs(r, recursive = FALSE)))
dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
out <- function(x, name) { k347_write_tsv(x, file.path(a$out, name)); invisible(x) }

# which views an engine can score (VAL-831: per-omic enrichment is proteomics only; integration enrichment every view)
ENGINE_VIEWS <- list(proteomics_gprofiler = "protein", integration_string = c("protein", "rna"), integration_kegg = "metabolite")
VIEW_OME <- c(protein = "proteomics", rna = "transcriptomics", metabolite = "metabolomics")
INT_OMICS <- c("Lipidomics", "Metabolomics", "Proteomics", "Transcriptomics")
OMES <- c("proteomics", "transcriptomics", "lipidomics", "metabolomics")
COMBOS <- list(list(view = "protein", ome = "proteomics", engine = "integration_string", pat = "_string-targets"),
    list(view = "rna", ome = "transcriptomics", engine = "integration_string", pat = "_string-targets"),
    list(view = "metabolite", ome = "metabolomics", engine = "integration_kegg", pat = "_kegg-targets"))

# ---- reading: a missing, 0-byte or unparseable file is NULL, never an error; a header-only file is a 0-row table ------------
num <- function(v) suppressWarnings(as.numeric(v))
rd_cache <- new.env()
rd <- function(path) {
    if (!exists(path, rd_cache, inherits = FALSE))
        assign(path, list(x = if (file.exists(path) && isTRUE(file.size(path) > 0)) tryCatch(suppressWarnings(k347_read_tsv(path)), error = function(e) NULL)), rd_cache)
    get(path, rd_cache, inherits = FALSE)$x
}
has <- function(x, cols) is.data.frame(x) && all(cols %in% names(x))
collect <- function(rel) {
    parts <- lapply(dirs, function(d) {
        x <- rd(file.path(d, rel))
        if (!is.data.frame(x) || !nrow(x)) return(NULL)
        x$job <- basename(d); x$run <- basename(dirname(d))
        x
    })
    parts <- Filter(Negate(is.null), parts)
    if (length(parts)) { cols <- unique(unlist(lapply(parts, names))); do.call(rbind, lapply(parts, function(p) { for (m in setdiff(cols, names(p))) p[[m]] <- NA; p[cols] })) }   # files of different shapes (an older run) bind with NA, never crash
}
# one row per unit: the completed one wins, then the first seen
dedupe_units <- function(x, col = "unit", ok = "completed", status = "status") {
    if (is.null(x) || !nrow(x)) return(x)
    done <- if (status %in% names(x)) as.integer(x[[status]] == ok) else 0L
    x <- x[order(-done), , drop = FALSE]
    x[!duplicated(x[[col]]), , drop = FALSE]
}

# ---- the state of one copy of one unit ------------------------------------------------------------------------------------
# cands(u): the folders (newest first) whose own units-status.tsv says u completed
cand_idx <- new.env()
for (d in dirs) {
    x <- rd(file.path(d, "units-status.tsv"))
    if (has(x, c("unit", "status"))) for (u in unique(x$unit[which(x$status == "completed" & !is.na(x$unit) & nzchar(x$unit))])) assign(u, c(get0(u, cand_idx, inherits = FALSE), d), cand_idx)
}
cands <- function(u) get0(u, cand_idx, inherits = FALSE) %||% character()
hook_error_in <- function(d, u) {   # fail closed: an unreadable hook-errors.tsv counts against every unit of its folder
    f <- file.path(d, "hook-errors.tsv")
    file.exists(f) && { x <- rd(f); !has(x, "unit") || isTRUE(any(x$unit == u)) }
}
results_rows <- function(d, u) {   # the unit's completed unit-results rows with a usable DA summary
    x <- rd(file.path(d, "unit-results.tsv"))
    if (!has(x, c("unit", "ome", "exit", "n_tested"))) return(NULL)
    x[which(x$unit == u & x$exit == "completed" & is.finite(num(x$n_tested))), , drop = FALSE]
}
results_state <- function(d, u) {
    r <- results_rows(d, u)
    if (is.null(r) || !nrow(r)) return("results_missing")
    if (!has(r, c("n_bh_sig", "share_p05")) || !is.finite(num(r$n_bh_sig[[1L]])) || !is.finite(num(r$share_p05[[1L]]))) return("results_na")
    "ok"
}
# the full-n or permutation proteomics enrichment of one unit in one folder: "ran" only when the status says ran, no list was
# left untested, and the term rows written agree with the status (terms are never NA)
prot_terms_in <- function(d, u) {
    te <- rd(file.path(d, "prot-enrichment-terms.tsv"))
    if (is.null(te)) return(NULL)
    te[which(te$tag == u), , drop = FALSE]
}
enrich_state <- function(d, u) {
    ps <- rd(file.path(d, "prot-enrichment-status.tsv"))
    if (!has(ps, c("unit", "status", "lists_with_terms", "lists_not_tested"))) return("not_found")
    r <- ps[which(ps$unit == u), , drop = FALSE]
    if (!nrow(r)) return("not_found")
    if (!identical(r$status[[1L]], "ran")) return(as.character(r$status[[1L]]))
    lw <- num(r$lists_with_terms[[1L]]); ln <- num(r$lists_not_tested[[1L]])
    if (is.na(lw) || is.na(ln)) return("status_unreadable")
    ne <- if ("lists_not_tested_empty" %in% names(r)) num(r$lists_not_tested_empty[[1L]]) else 0   # lists with 0 features are no discovery, not a missing input (VAL-873)
    if (is.na(ne)) return("status_unreadable")
    if (ln - ne > 0 && !grepl("^null-proteomics-", u)) return("lists_not_tested")   # a null permutation whose list exists but is untestable is no discovery (VAL-876, owner 2026-12-12)
    tf <- file.path(d, "prot-enrichment-terms.tsv")
    if (file.exists(tf) && is.null(rd(tf))) return("terms_unreadable")
    if (lw > 0 && !has(rd(tf), c("tag", "contrast", "direction", "key", "p_adjusted"))) return("terms_missing")
    t <- prot_terms_in(d, u)
    if (is.null(t) || !nrow(t)) return(if (lw == 0) "ran" else "terms_missing")
    if (!has(t, c("contrast", "direction", "key", "p_adjusted")) || anyNA(t$key) || anyNA(num(t$p_adjusted)) || anyNA(t$contrast) || anyNA(t$direction)) return("terms_na")
    if (nrow(unique(t[c("contrast", "direction")])) != lw) return("terms_inconsistent")
    "ran"
}
membership_ok <- function(d, ome, unit) {   # a full-n membership table written by this unit, with sizes
    m <- rd(file.path(d, paste0("membership-", ome, ".tsv")))
    has(m, c("tag", "set", "term_size_in_background")) && nrow(m) > 0L && all(m$tag == unit) && !anyNA(m$set) && !anyNA(num(m$term_size_in_background))
}
int_state <- function(d, u) {   # an integration unit: the model, its four omes, its association and (not the null) orientation
    om <- rd(file.path(d, "integration", paste0(u, "-omics.tsv")))
    if (!has(om, c("Omic", "Status")) || !all(INT_OMICS %in% om$Omic[which(om$Status == "ready")])) return("omics_missing")
    ur <- rd(file.path(d, "unit-results.tsv"))
    if (!has(ur, c("unit", "ome", "exit", "n_tested")) || !all(vapply(OMES, function(o) any(ur$unit == u & ur$ome == o & ur$exit == "completed" & is.finite(num(ur$n_tested)), na.rm = TRUE), logical(1)))) return("results_missing")
    as <- rd(file.path(d, "integration", paste0(u, "-association.tsv")))
    if (!has(as, c("factor", "p_adjusted")) || !nrow(as)) return("association_unreadable")
    if (!any(is.finite(num(as$p_adjusted)))) return("association_not_tested")
    if (!grepl("^intnull-", u)) {
        ori <- rd(file.path(d, "integration", paste0(u, "-orientation.tsv"))); if (!has(ori, c("factor", "orientation")) || !nrow(ori)) return("orientation_unreadable")
        # every table of the copy must parse (an NA-filled or 0-byte table makes the whole copy unusable: one copy, one verdict)
        fl <- list.files(file.path(d, "integration"), paste0("^", u, "-.*-targets\\.tsv$"), full.names = TRUE)
        if (!all(vapply(fl, function(f) targets_table_ok(f, grepl("_kegg-targets\\.tsv$", f)), logical(1)))) return("tables_unreadable")
    }
    "ok"
}
# KIT-428 H7: a permuted-factor unit counts when its one copy holds an answer row for each of the two views (proteomics, transcriptomics)
enrichnull_state <- function(d, u) {
    an <- rd(file.path(d, "enrichnull-answers.tsv"))
    if (!has(an, c("unit", "set", "terms_total", "state"))) return("answers_missing")
    x <- an[which(an$unit == u), , drop = FALSE]
    if (length(unique(x$set)) < 2L || !all(c("proteomics", "transcriptomics") %in% sub("^(proteomics|transcriptomics).*$", "\\1", x$set))) return("views_missing")
    "ok"
}
state_memo <- new.env()
copy_state <- function(d, u, da_only = FALSE) {   # da_only: a null permutation counted on its DA results alone (the DA null gate, VAL-875 NEW-1a)
    k <- paste(d, u, da_only, sep = "\r")
    if (!exists(k, state_memo, inherits = FALSE)) assign(k, {
        if (!d %in% cands(u)) "not_completed"
        else if (hook_error_in(d, u)) "hook_error"
        else if (grepl("^enrichnull-", u)) enrichnull_state(d, u)
        else if (grepl("^(full-int$|intnull-|intcurve-)", u)) int_state(d, u)
        else {
            s <- results_state(d, u)
            if (s == "ok" && grepl("^(null|curve)-proteomics-|^full-proteomics$", u) && !(da_only && grepl("^null-proteomics-", u))) s <- enrich_state(d, u)
            if (s == "ran") s <- "ok"
            if (s == "ok" && u == "full-proteomics" && !membership_ok(d, "proteomics", u)) s <- "membership_unusable"
            if (s == "ok" && u == "full-transcriptomics" && !membership_ok(d, "transcriptomics", u)) s <- "membership_unusable"
            s
        }
    }, state_memo)
    get(k, state_memo, inherits = FALSE)
}
why_unit <- function(u) { r <- vapply(cands(u), copy_state, "", u = u); if (length(r)) r[[1L]] else "not_found" }

# ---- the statuses of the integration enrichment inputs of one copy of an integration unit (F01) ----------------------------
# "ran" when the factor's step was ok, the service did not refuse the view of THAT factor, and the view's table was written and
# parses (an empty table is a result). `report`: the factors that count are the associated ones of this copy (none: no input to
# miss, the integration gate reads FAIL, R1) and an NA orientation of one is a missing input; freeze mode: every enriched factor.
dir_readable <- function(raw) !inherits(try(k347_direction_icu(raw, 1), silent = TRUE), "try-error")
targets_table_ok <- function(f, camera) {
    x <- rd(f)
    if (!has(x, c("factor", "set", "engine", "key", "p_adjusted", "direction_raw", "rank", "n_terms"))) return(FALSE)
    if (anyNA(x$key) || anyNA(num(x$p_adjusted)) || anyNA(num(x$rank)) || anyNA(x$direction_raw) || (nrow(x) && !dir_readable(x$direction_raw))) return(FALSE)
    if (camera) { s <- rd(sub("-targets\\.tsv$", "-sizes.tsv", f)); if (!has(s, c("set", "key", "size")) || !nrow(s) || anyNA(s$key) || anyNA(num(s$size))) return(FALSE) }
    TRUE
}
rows_memo <- new.env()
int_rows <- function(d, u, report) {
    mk <- paste(d, u, report, sep = "\r")
    if (exists(mk, rows_memo, inherits = FALSE)) return(get(mk, rows_memo, inherits = FALSE))
    I <- file.path(d, "integration")
    sf <- rd(file.path(d, "measure", "steps.tsv"))
    st <- if (has(sf, c("step", "context", "status"))) sf[which(grepl("^int:enrich:", sf$step) & sf$context == u), , drop = FALSE] else NULL
    as <- rd(file.path(I, paste0(u, "-association.tsv")))
    ori <- rd(file.path(I, paste0(u, "-orientation.tsv")))
    fs <- if (report) { if (has(as, c("factor", "p_adjusted"))) as$factor[which(num(as$p_adjusted) < K347$alpha)] else character() }
        else if (is.null(st)) character() else sub("^int:enrich:", "", st$step)
    files <- list.files(I, paste0("^", u, "-.*-targets\\.tsv$"))
    rows <- list()
    # freeze mode: a completed copy that enriched no factor at all has no enrichment input (report mode: no associated factor is a result, R1)
    if (!report && !length(fs)) for (cb in COMBOS) rows[[length(rows) + 1L]] <- data.frame(view = cb$view, engine = cb$engine, factor = NA_character_, status = "step_not_run", stringsAsFactors = FALSE)
    for (f in fs) {
        sk <- file.path(I, paste0(u, "-", f, "-skipped.txt"))   # the skip lines of THIS factor only (W3)
        skipped <- if (file.exists(sk)) readLines(sk, warn = FALSE) else character()
        step <- if (is.null(st)) character() else st$status[st$step == paste0("int:enrich:", f)]
        for (cb in COMBOS) {
            fl <- files[grepl(paste0("^", u, "-", f, "-", cb$ome, ".*", cb$pat, "\\.tsv$"), files)]
            status <- if (!length(step) || is.na(step[[1L]])) "step_not_run" else if (step[[1L]] != "ok") paste0("step_", step[[1L]])
                else if (any(grepl(paste0("^", cb$ome), skipped) & grepl(if (cb$engine == "integration_kegg") "kegg" else "string", skipped, ignore.case = TRUE) & !grepl("no identifier column", skipped))) "skipped_by_service"
                else if (!length(fl)) "no_table"
                else if (!all(vapply(file.path(I, fl), targets_table_ok, logical(1), camera = cb$engine == "integration_kegg"))) "unreadable_table"
                else if (report && !(has(ori, c("factor", "orientation")) && any(is.finite(num(ori$orientation[which(ori$factor == f)]))))) "orientation_missing"
                else "ran"
            rows[[length(rows) + 1L]] <- data.frame(view = cb$view, engine = cb$engine, factor = f, status = status, stringsAsFactors = FALSE)
        }
    }
    r <- if (length(rows)) do.call(rbind, rows) else data.frame(view = character(), engine = character(), factor = character(), status = character())
    assign(mk, r, rows_memo)
    r
}

# ---- which copy is read ---------------------------------------------------------------------------------------------------------
chosen_memo <- new.env()
chosen <- function(u, report = TRUE, da_only = FALSE) {   # the folder of the one copy that counts, or NULL
    k <- paste(u, report, da_only)
    if (!exists(k, chosen_memo, inherits = FALSE)) assign(k, {
        ok <- Filter(function(d) identical(copy_state(d, u, da_only), "ok"), cands(u))
        if (grepl("^(full-int$|intcurve-)", u)) {   # a copy whose enrichment inputs all ran beats one that did not (R2)
            all_ran <- Filter(function(d) all(int_rows(d, u, report)$status == "ran"), ok)
            if (length(all_ran)) ok <- all_ran
        }
        if (length(ok)) ok[[1L]] else ""
    }, chosen_memo)
    d <- get(k, chosen_memo, inherits = FALSE)
    if (nzchar(d)) d
}
full_inputs <- function(report = FALSE) {
    fp <- chosen("full-proteomics")
    rows <- list(data.frame(view = "protein", engine = "proteomics_gprofiler", factor = NA_character_,
        status = if (!is.null(fp)) "ran" else why_unit("full-proteomics"), stringsAsFactors = FALSE))
    d <- chosen("full-int", report)
    if (is.null(d)) for (cb in COMBOS[1:3]) rows[[length(rows) + 1L]] <- data.frame(view = cb$view, engine = cb$engine, factor = NA_character_, status = why_unit("full-int"), stringsAsFactors = FALSE)
    else rows[[length(rows) + 1L]] <- int_rows(d, "full-int", report)
    r <- do.call(rbind, rows)
    r$unit <- ifelse(r$engine == "proteomics_gprofiler", "full-proteomics", "full-int")   # the full-n unit that feeds the input
    r
}
# copies of a unit: the job folders (any run root) that hold a status row for it, whatever its status. A full-n input still missing after
# STUCK_COPIES copies is "stuck" (owner 2026-12-12, VAL-876): the freeze goes on without it and the gates it feeds read INVALID.
STUCK_COPIES <- 3L
copies_of <- function(u) sum(vapply(dirs, function(d) { x <- rd(file.path(d, "units-status.tsv")); has(x, "unit") && any(x$unit == u, na.rm = TRUE) }, logical(1)))

if (cmd == "freeze") {
    # the status of every full-n enrichment call, with no outcome: a missing one is re-dispatched (`units=`) before pairs.tsv exists (F01, W4)
    st <- full_inputs(FALSE)
    st$copies <- vapply(st$unit, copies_of, numeric(1))
    st$stuck <- st$status != "ran" & st$copies >= STUCK_COPIES
    trx_stuck <- is.null(chosen("full-transcriptomics")) && copies_of("full-transcriptomics") >= STUCK_COPIES   # its membership table sizes the RNA view
    k347_write_tsv(st, file.path(a$out, "full-enrichment-status.tsv"))
    cat(paste0("enrichment input ", st$view, " ", st$engine, ifelse(is.na(st$factor), "", paste0(" ", st$factor)), ": ", st$status, ifelse(st$stuck, " (STUCK after copies)", "")), sep = "\n")
    if (any(st$status != "ran" & !st$stuck)) {
        cat("ENRICHMENT INCOMPLETE: re-dispatch the missing calls with units=; no pairs.tsv and no sha256 are written\n")
        quit(status = 3L)
    }
    # the proteomics membership table also sizes the protein view of the STRING engine, the transcriptomics one the RNA view
    stuck_set <- unique(rbind(st[st$stuck, c("view", "engine"), drop = FALSE], if (trx_stuck) data.frame(view = "rna", engine = "integration_string"),
        if (any(st$stuck & st$unit == "full-proteomics")) data.frame(view = "protein", engine = "integration_string")))
    if (nrow(stuck_set)) cat("STUCK INPUT:", paste(stuck_set$view, stuck_set$engine, collapse = "; "), "- the freeze goes on without it; the gates it feeds read INVALID (not decided)\n")
    is_stuck <- function(v, e) nrow(stuck_set) > 0L && any(stuck_set$view == v & stuck_set$engine == e)
    read_membership <- function(ome) {   # from the ONE counted copy of full-<ome> (S3); a table written by another unit never counts (F03, W12)
        u <- paste0("full-", ome); d <- chosen(u)
        if (is.null(d)) k347_stop("no membership table for ", ome, "; the full-n ", ome, " unit has no copy that completed and wrote one (", why_unit(u), ")")
        x <- rd(file.path(d, paste0("membership-", ome, ".tsv")))
        x <- x[order(-num(x$term_size_in_background)), ]
        x[!duplicated(x$set), c("set", "term_size_in_background")]
    }
    int_dir <- chosen("full-int", FALSE)   # the camera sizes come from the one copy of the full-n integration unit that is read
    camera <- if (is.null(int_dir)) character() else list.files(file.path(int_dir, "integration"), "^full-int-.*-sizes\\.tsv$", full.names = TRUE)
    mem <- list(protein = if (is_stuck("protein", "proteomics_gprofiler")) NULL else read_membership("proteomics"), rna = if (trx_stuck) NULL else read_membership("transcriptomics"))
    if (length(camera)) {
        cam <- do.call(rbind, lapply(camera, rd))
        cam <- cam[grepl("^metabolomics.* kegg$", cam$set) & !is.na(cam$key), ]
        cam <- cam[order(-num(cam$size)), ]; cam <- cam[!duplicated(cam$key), ]
        mem$metabolite <- data.frame(set = cam$key, term_size_in_background = as.integer(cam$size))
    }
    rows <- list()
    for (i in seq_len(nrow(targets))) {
        engines <- strsplit(targets$engine[[i]], ";")[[1L]]; views <- strsplit(targets$view[[i]], ";")[[1L]]
        for (e in engines) for (v in intersect(views, ENGINE_VIEWS[[e]])) {
            if (is_stuck(v, e)) next
            if (is.null(mem[[v]])) k347_stop("no membership table for the ", v, " view (", e, "): the full-n integration unit did not write its KEGG sizes")
            r <- k347_size_rule(targets$term_key[[i]], v, mem[[v]])
            rows[[length(rows) + 1L]] <- cbind(set_id = targets$set[[i]], role = targets$role[[i]], expected = targets$expected[[i]], engine = e, r)
        }
    }
    pairs <- do.call(rbind, rows)
    if (is.null(pairs)) k347_stop("no pair could be built: every input is stuck")
    for (i in seq_len(nrow(stuck_set))) {   # a stuck input is recorded in the pair table the matrix run reads: its gate reads INVALID there
        m <- pairs[1L, , drop = FALSE]; m[] <- NA; m$set_id <- "(stuck input)"; m$role <- "stuck_input"; m$engine <- stuck_set$engine[[i]]; m$view <- stuck_set$view[[i]]; m$scored <- FALSE
        pairs <- rbind(pairs, m)
    }
    # KIT-428 H10: the STRING calibration of the two freeze jobs (term ids and counts only); with `--calibration required` a missing view stops the freeze
    cal <- do.call(rbind, lapply(c("rna", "protein"), function(v) { u <- paste0("calib-", v); d <- cands(u)[1L]
        if (is.na(d)) NULL else { x <- rd(file.path(d, paste0("calibration-", v, ".tsv"))); if (is.data.frame(x)) x } }))
    calib_expected <- function(v) targets$set[targets$view != "" & grepl("integration_string", targets$engine) & vapply(strsplit(targets$view, ";"), function(x) v %in% x, logical(1))]
    calib_complete <- !is.null(cal) && all(vapply(c("rna", "protein"), function(v) { z <- cal$set_id[cal$view == v]; !anyDuplicated(z) && setequal(z, calib_expected(v)) }, logical(1)))   # I428-03: one row per expected set and view
    if (identical(a$calibration, "required") && !calib_complete) {
        cat("CALIBRATION INCOMPLETE: re-dispatch the calibration jobs; no pairs.tsv and no sha256 are written\n"); quit(status = 3L)
    }
    if (!is.null(cal)) {
        cal <- cal[order(cal$view, cal$set_id), , drop = FALSE]
        k347_write_tsv(cal, file.path(a$out, "calibration.tsv"))
        writeLines(k347_sha256(file.path(a$out, "calibration.tsv")), file.path(a$out, "calibration.sha256"))
        k347_write_tsv(k347_calibration_counts(cal), file.path(a$out, "calibration-outcomes.tsv"))   # VAL-994
    }
    k347_write_tsv(pairs, file.path(a$out, "pairs.tsv"))
    sha <- k347_sha256(file.path(a$out, "pairs.tsv"))
    writeLines(sha, file.path(a$out, "pairs.sha256"))
    bad <- k347_assert_aggregate_only(a$out)   # I428-12: the freeze summary is asserted too
    if (length(bad)) { unlink(list.files(a$out, full.names = TRUE), recursive = TRUE); cat("NOT AGGREGATE-ONLY (K428 H14): the summary folder was emptied;", bad, "\n"); quit(status = 4L) }
    cat("pairs.tsv sha256", sha, "\n")
    cat(sum(pairs$role != "stuck_input"), "pairs,", sum(pairs$scored), "scored,", nrow(stuck_set), "stuck input(s)\n")
    quit(status = 0L)
}

# ---- report -----------------------------------------------------------------------------------------------------------
status <- dedupe_units(collect("units-status.tsv"))
# the unit-results row of every non-integration unit, from its one counted copy
res_units <- grep("^(null|curve|nullrel)-|^full-(proteomics|transcriptomics|lipidomics|metabolomics)$|^full-transcriptomics-edgeR$", ls(cand_idx), value = TRUE)
res <- local({
    rows <- lapply(res_units, function(u) { d <- chosen(u, da_only = grepl("^null-proteomics-", u)); if (is.null(d)) return(NULL); r <- results_rows(d, u); if (nrow(r)) r[1L, , drop = FALSE] })
    rows <- Filter(Negate(is.null), rows)
    keep <- c("unit", "ome", "exit", "n_tested", "n_bh_sig", "share_p05", "top20", "da_test_selected", "da_test_ran")   # a copy without a column (an older job, no DA test record) binds with NA, never stops the report
    if (length(rows)) do.call(rbind, lapply(rows, function(r) { for (m in setdiff(keep, names(r))) r[[m]] <- NA_character_; r[keep] }))
})
if (!is.null(res) && !"top20" %in% names(res)) res$top20 <- NA_character_
if (!is.null(res)) for (cn in c("da_test_selected", "da_test_ran")) if (!cn %in% names(res)) res[[cn]] <- NA_character_
# A chosen copy is one whose enrichment status says "ran" (enrich_state), so a folder with no terms file ran and produced no term
# (lists_with_terms 0: the driver writes the file only when some unit of the job has a term): zero terms, not "never ran" (R-4, VAL-894).
TERM_COLS <- c("tag", "contrast", "direction", "key", "p_adjusted", "direction_raw", "size", "rank", "n_terms")
prot_terms <- function(u) {
    d <- chosen(u)
    if (is.null(d)) return(NULL)
    t <- prot_terms_in(d, u)
    if (is.null(t)) t <- as.data.frame(stats::setNames(rep(list(character()), length(TERM_COLS)), TERM_COLS), stringsAsFactors = FALSE)
    t[, intersect(names(t), TERM_COLS), drop = FALSE]
}
if (!is.null(status)) out(as.data.frame(table(kind = status$kind, status = status$status)), "units-by-status.tsv")
planned <- collect("units.tsv")   # planned units with no counted copy: reported, never silently absent (W14)
if (!is.null(planned)) { miss <- setdiff(unique(planned$unit), if (is.null(status)) character() else status$unit); out(data.frame(unit = miss), "units-without-status.tsv") }
plan_units <- unlist(lapply(if (!is.null(a$plan)) list.files(file.path(a$plan, "units"), "\\.tsv$", full.names = TRUE), function(f) { x <- rd(f); if (has(x, "unit")) x$unit }))
all_planned <- unique(c(plan_units, if (!is.null(planned)) planned$unit))
if (length(all_planned)) {
    cand <- all_planned[vapply(all_planned, function(u) is.null(chosen(u)), logical(1))]
    why_missing <- function(u) { w <- why_unit(u); if (w != "not_found") return(w); s <- if (is.null(status)) NULL else status$status[status$unit == u]; if (length(s)) s[[1L]] else "no_status_row" }
    out(data.frame(unit = cand, reason = unname(vapply(cand, why_missing, ""))), "redispatch-candidates.tsv")   # every planned unit with no copy that counts: dead, lost, failed or unusable
}
# service versions across the run roots (VAL-845 (8), VAL-875 N3): STRING answer version, KEGG and Reactome release replies, g:Profiler release, UniProt annotation cache.
# Reported only: a change between the freeze run, the matrix run(s) and the jobs is written to service-version-changes.tsv and a summary line; no gate changes.
sv_rows <- list()
sv <- collect("service-versions.tsv")
if (has(sv, c("set", "field", "value"))) sv_rows[[1L]] <- data.frame(service = ifelse(sv$set == "release", sv$field, sv$set), field = ifelse(sv$set == "release", "release_reply", sv$field), value = as.character(sv$value), run = sv$run, job = sv$job, stringsAsFactors = FALSE)
up <- collect("uniprot-cache.tsv")
if (has(up, c("release", "sha256"))) sv_rows[[2L]] <- data.frame(service = "uniprot", field = c(rep("release", nrow(up)), rep("cache_sha256", nrow(up))), value = c(as.character(up$release), as.character(up$sha256)), run = rep(up$run, 2L), job = rep(up$job, 2L), stringsAsFactors = FALSE)
gp <- collect("prot-enrichment-status.tsv")
if (has(gp, c("service", "status"))) { gp <- gp[which(gp$status == "ran" & grepl("^gprofiler", gp$service)), , drop = FALSE]; if (nrow(gp)) sv_rows[[3L]] <- data.frame(service = "gprofiler", field = "release", value = as.character(gp$service), run = gp$run, job = gp$job, stringsAsFactors = FALSE) }
sv_all <- if (length(sv_rows)) do.call(rbind, sv_rows) else NULL
if (!is.null(sv_all)) {   # the STRING answer reports its version inside a JSON text whose other members vary in form ({} or null): compare the version number
    isv <- sv_all$field == "version" & grepl("string_version", sv_all$value)
    sv_all$value[isv] <- sub("^.*string_version[^0-9]*([0-9][0-9.]*).*$", "\\1", sv_all$value[isv])
    sv_all <- unique(sv_all)
}
sv_changed <- NULL
if (!is.null(sv_all) && nrow(sv_all)) {
    key <- paste(sv_all$service, sv_all$field)
    chg <- vapply(split(sv_all$value, key), function(v) length(unique(v)) > 1L, NA)
    if (any(chg)) sv_changed <- sv_all[key %in% names(chg)[chg], c("service", "field", "value", "run", "job"), drop = FALSE]
}
if (!is.null(sv_changed)) {
    out(sv_changed[order(sv_changed$service, sv_changed$field, sv_changed$run), ], "service-version-changes.tsv")
    msg <- paste("SERVICE VERSION CHANGED:", paste(unique(paste(sv_changed$service, sv_changed$field)), collapse = ", "), "(see service-version-changes.tsv; report only)")
} else msg <- if (is.null(sv_all)) "service versions: none recorded" else "service versions: no change between the runs and jobs"
writeLines(msg, file.path(a$out, "service-version-summary.txt")); cat(msg, "\n")

# 1. null calibration (gating), per ome: permutations with any feature at Benjamini-Hochberg < 0.05 (computed from p, F13)
# KIT-428 H12: the transcriptomics row is the 100 fresh-seed units run with the app's selected test (nullrel-app-*): one verdict, shown once; the
# KIT-347 permutations of the transcriptomics null are not planned in this run
perm <- if (is.null(res)) data.frame(unit = character(), ome = character(), exit = character(), n_bh_sig = integer(), share_p05 = numeric(), n_tested = integer()) else res[grepl("^null-|^nullrel-app-", res$unit), ]
# I428-08: the test the app selects for a transcriptomics unit (the rank test with 20 or more per group, edgeR below) and a check that the unit ran it
exp_test <- function(u) k347_expected_da_test(if (grepl("^curve-transcriptomics-n", u)) as.integer(sub("^curve-transcriptomics-n([0-9]+)-.*$", "\\1", u)) else 50L)
app_test_ok <- function(p) nrow(p) > 0L && all(!is.na(p$da_test_ran) & !is.na(p$da_test_selected) & p$da_test_selected == p$da_test_ran & p$da_test_ran == vapply(p$unit, exp_test, ""))
gate <- NULL
for (o in unique(c(perm$ome, OMES))) {
    p <- perm[perm$ome == o, ]
    k <- sum(num(p$n_bh_sig) > 0, na.rm = TRUE); mx <- k347_gate_max(100L)
    gate <- rbind(gate, data.frame(ome = o, completed_permutations = nrow(p), planned = 100L, with_any_discovery = k, max_allowed = mx,
        verdict = if (nrow(p) < 100L) "INCOMPLETE" else if (o == "transcriptomics" && any(grepl("^nullrel-app-", p$unit)) && !app_test_ok(p[grepl("^nullrel-app-", p$unit), , drop = FALSE])) "INVALID (test)" else if (k <= mx) "PASS" else "FAIL"))
    if (nrow(p)) out(cbind(ome = o, k347_share_summary(num(p$share_p05), round(stats::median(num(p$n_tested))))), paste0("calibration-share-", o, ".tsv"))
}
if (!is.null(gate)) out(gate, "gate-null-discovery.tsv")
# KIT-428 H12: the three RNA arms on the same fresh permutations: the app's selected test (gating, as above), limma-voom and edgeR (descriptive)
if (!is.null(res) && any(grepl("^nullrel-", res$unit))) out(do.call(rbind, lapply(c(app = "nullrel-app-", limma = "nullrel-limma-", edger = "nullrel-edger-"), function(pre) {
    p <- res[startsWith(res$unit, pre), , drop = FALSE]; k <- sum(num(p$n_bh_sig) > 0, na.rm = TRUE)
    data.frame(arm = sub("^nullrel-(.*)-$", "\\1", pre), completed_permutations = nrow(p), planned = 100L, with_any_discovery = k, max_allowed = k347_gate_max(100L),
        da_test_ran = paste(sort(unique(p$da_test_ran[!is.na(p$da_test_ran)])), collapse = ";"),
        verdict = if (nrow(p) < 100L) "INCOMPLETE" else if (pre == "nullrel-app-") (if (!app_test_ok(p)) "INVALID (test)" else if (k <= k347_gate_max(100L)) "PASS" else "FAIL") else "descriptive")
})), "gate-null-rna-arms.tsv")
# the proteomics enrichment null: any pathway at adjusted p < 0.05; the denominator is the permutations whose one counted copy ran its
# enrichment (a permutation with no list, or with only untestable lists, leaves no terms and counts as no discovery; one whose enrichment did not run is missing)
nulls <- res$unit[grepl("^null-proteomics-", res$unit)]
nulls <- nulls[!vapply(nulls, function(u) is.null(chosen(u)), logical(1))]   # the DA null counts a permutation on its DA alone; the enrichment null needs the enrichment too
# a permutation whose list exists but cannot be tested (every protein unnamed) is no discovery here (owner 2026-12-12, VAL-875); how many are is printed beside the gate
untestable <- vapply(nulls, function(u) { d <- chosen(u); ps <- rd(file.path(d, "prot-enrichment-status.tsv")); r <- if (has(ps, c("unit", "lists_not_tested"))) ps[which(ps$unit == u), , drop = FALSE] else NULL
    !is.null(r) && nrow(r) > 0L && isTRUE(num(r$lists_not_tested[[1L]]) - (if ("lists_not_tested_empty" %in% names(r)) num(r$lists_not_tested_empty[[1L]]) else 0) > 0) }, logical(1))
sig_units <- vapply(nulls, function(u) { t <- prot_terms(u); !is.null(t) && nrow(t) > 0L && any(num(t$p_adjusted) < K347$alpha, na.rm = TRUE) }, logical(1))
k <- sum(sig_units); mx <- k347_gate_max(100L)
out(data.frame(permutations_with_enrichment_run = length(nulls), planned = 100L, with_any_significant_pathway = if (length(nulls)) k else NA_integer_, max_allowed = mx,
    permutations_with_untestable_list = sum(untestable),
    verdict = if (length(nulls) < 100L) "INCOMPLETE" else if (k <= mx) "PASS" else "FAIL"), "gate-null-enrichment.tsv")
# the MOFA2 null: a permutation counts when its one counted copy has an association; one with any factor associated is a discovery
nm <- grep("^intnull-[0-9]+$", ls(cand_idx), value = TRUE)   # KIT-428 H11: gate 6 is the 20 fits at 20 per group; the 6 and 10 per group fits have their own rows below
nm <- nm[!vapply(nm, function(u) is.null(chosen(u)), logical(1))]
assoc_of <- function(u) { d <- chosen(u); if (is.null(d)) NULL else rd(file.path(d, "integration", paste0(u, "-association.tsv"))) }
k <- sum(vapply(nm, function(u) any(num(assoc_of(u)$p_adjusted) < K347$alpha, na.rm = TRUE), logical(1))); n <- length(nm); mx <- k347_gate_max(20L)
out(data.frame(permutations = n, planned = 20L, with_factor_associated_with_ICU = if (n) k else NA_integer_, max_allowed = mx,
    verdict = if (n < 20L) "INCOMPLETE" else if (k <= mx) "PASS" else "FAIL"), "gate-null-mofa2.tsv")
# KIT-428 H11 (coarse by design, VAL-979): permuted fits at 6 and 10 per group, at most 4 of 20 with a factor associated with ICU
small <- do.call(rbind, lapply(c(6L, 10L), function(g) {
    u <- grep(sprintf("^intnull-n%d-[0-9]+$", g), ls(cand_idx), value = TRUE); u <- u[!vapply(u, function(x) is.null(chosen(x)), logical(1))]
    k <- sum(vapply(u, function(x) any(num(assoc_of(x)$p_adjusted) < K347$alpha, na.rm = TRUE), logical(1)))
    data.frame(n_group = g, permutations = length(u), planned = 20L, with_factor_associated_with_ICU = if (length(u)) k else NA_integer_, max_allowed = k347_gate_max(20L),
        verdict = if (length(u) < 20L) "INCOMPLETE" else if (k <= k347_gate_max(20L)) "PASS" else "FAIL")
}))
if (any(small$permutations > 0L)) out(small, "gate-null-mofa2-small.tsv")

# 2. correctness at full n and the curve: recovery of the scored pairs (frozen before any outcome was read)
pairs <- if (!is.null(a$pairs)) k347_read_tsv(a$pairs) else NULL
empty_rows <- data.frame(key = character(), p_adjusted = numeric(), direction_icu = character(), rank = integer(), n_terms = integer())
# the tables of one integration unit, from its one counted copy: association, orientation and every view's targets in ICU space (F14)
int_memo <- new.env()
int_tables <- function(u) {
    if (exists(u, int_memo, inherits = FALSE)) return(get(u, int_memo, inherits = FALSE)[[1L]])
    d <- chosen(u)
    r <- if (!is.null(d)) {
        I <- file.path(d, "integration")
        as <- rd(file.path(I, paste0(u, "-association.tsv"))); ori <- rd(file.path(I, paste0(u, "-orientation.tsv")))
        fl <- list.files(I, paste0("^", u, "-.*-targets\\.tsv$"), full.names = TRUE)
        fl <- fl[vapply(fl, function(f) targets_table_ok(f, grepl("_kegg-targets\\.tsv$", f)), logical(1))]   # an unreadable table is a missing input (int_rows), never read
        parts <- Filter(function(x) is.data.frame(x) && nrow(x) > 0L, lapply(fl, rd))
        tg <- if (length(parts)) do.call(rbind, lapply(parts, function(x) x[c("factor", "set", "engine", "key", "p_adjusted", "direction_raw", "rank", "n_terms")])) else NULL
        assoc_f <- as$factor[which(num(as$p_adjusted) < K347$alpha)]
        if (!is.null(tg)) {
            o <- if (is.null(ori)) rep(NA_real_, nrow(tg)) else num(ori$orientation)[match(tg$factor, ori$factor)]
            tg$p_adjusted <- num(tg$p_adjusted); tg$rank <- num(tg$rank)
            tg$direction_icu <- unlist(lapply(seq_len(nrow(tg)), function(i) k347_direction_icu(tg$direction_raw[[i]], o[[i]])))
            tg$associated <- tg$factor %in% assoc_f
            tg$view_ome <- sub("^(proteomics|transcriptomics|metabolomics|lipidomics).*$", "\\1", tg$set)
        }
        list(dir = d, assoc = as, assoc_factors = assoc_f, tg = tg)
    }
    assign(u, list(r), int_memo)
    r
}
if (is.null(pairs)) {
    writeLines("no --pairs file: the correctness gate and the recovery curves are not computed", file.path(a$out, "NOT-COMPUTED-correctness.txt"))
} else {
    pairs$scored <- as.logical(pairs$scored)
    stuck_pairs <- pairs[which(pairs$role == "stuck_input"), c("view", "engine"), drop = FALSE]   # inputs that stayed missing after 3 copies at the freeze (owner 2026-12-12)
    pairs <- pairs[which(pairs$role != "stuck_input"), , drop = FALSE]
    # one row per pair for one unit; input_ok is FALSE when the unit's enrichment input for that pair was never produced
    unit_recovery <- function(u) {
        is_prot <- grepl("^(full|curve|null)-proteomics", u)
        do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
            p <- pairs[i, ]
            if (is_prot != (p$engine == "proteomics_gprofiler")) return(NULL)
            ok <- TRUE
            rows <- if (is_prot) {
                x <- prot_terms(u)
                if (is.null(x)) { ok <- FALSE; empty_rows } else if (nrow(x)) data.frame(key = x$key, p_adjusted = num(x$p_adjusted), direction_icu = x$direction, rank = num(x$rank), n_terms = num(x$n_terms)) else empty_rows
            } else {
                it <- int_tables(u)
                if (is.null(it)) { ok <- FALSE; empty_rows } else {
                    ir <- int_rows(it$dir, u, TRUE)
                    if (any(ir$view == p$view & ir$engine == p$engine & ir$status != "ran")) ok <- FALSE
                    x <- if (is.null(it$tg)) NULL else it$tg[it$tg$associated & it$tg$view_ome == VIEW_OME[[p$view]] & it$tg$engine == (if (p$engine == "integration_string") "string" else "camera"), , drop = FALSE]
                    if (!is.null(x) && nrow(x)) data.frame(key = x$key, p_adjusted = x$p_adjusted, direction_icu = x$direction_icu, rank = x$rank, n_terms = num(x$n_terms)) else empty_rows
                }
            }
            r <- k347_recovery(rows, p$set, p$expected)
            if (!ok) { r$recovered <- FALSE; r$best_rank <- NA_integer_ }
            cbind(unit = u, pairs[i, c("set_id", "role", "expected", "engine", "view", "set", "scored")], r, input_ok = ok)
        }))
    }
    full_units <- c("full-proteomics", "full-int")[!vapply(c("full-proteomics", "full-int"), function(u) is.null(chosen(u)), logical(1))]
    # F01: a result that was never produced is "not decided" (INVALID: the input is missing; INCOMPLETE: the unit did not complete),
    # never a scientific FAIL. An empty table is a result and is scored as it is.
    want <- unique(pairs[pairs$role == "target" & pairs$scored, c("view", "engine"), drop = FALSE])
    want$unit <- ifelse(want$engine == "proteomics_gprofiler", "full-proteomics", "full-int")
    inp <- if (length(full_units)) full_inputs(TRUE) else NULL
    bad <- function(view, engine) !is.null(inp) && any(inp$view == view & inp$engine == engine & inp$status != "ran")
    why <- function(view, engine) paste(unique(paste0(inp$status[inp$view == view & inp$engine == engine & inp$status != "ran"])), collapse = ", ")
    not_decided <- function(u) if (length(cands(u))) paste0("INVALID (input missing: ", why_unit(u), ")") else paste0("INCOMPLETE (unit ", u, " did not complete)")
    gc <- NULL
    if (length(full_units)) {
        full <- do.call(rbind, lapply(full_units, unit_recovery))
        out(full, "target-recovery-full.tsv")
        gc <- k347_gate_correctness(full)
        for (i in seq_len(nrow(gc))) if (gc$verdict[[i]] != "NO GATE (no scored target)" && bad(gc$view[[i]], gc$engine[[i]]))
            gc$verdict[[i]] <- paste0("INVALID (input missing: ", why(gc$view[[i]], gc$engine[[i]]), ")")
        out(full[full$role == "decoy", , drop = FALSE], "decoy-flags-full.tsv")   # reported, not gating
        # KIT-428 H9 (post hoc): the sets of frozen/targets-posthoc.tsv are scored without direction in this table only; the table above stays the original scoring
        tpf <- file.path(here, "frozen", "targets-posthoc.tsv")
        if (file.exists(tpf)) {
            pairs_orig <- pairs; pairs <- k347_apply_posthoc(pairs, k347_read_tsv(tpf))
            full_ph <- do.call(rbind, lapply(full_units, unit_recovery)); pairs <- pairs_orig
            out(full_ph, "target-recovery-full-posthoc.tsv")
            out(k347_gate_correctness(full_ph), "gate-correctness-posthoc.tsv")
        }
    }
    for (i in seq_len(nrow(want))) if (!(want$unit[[i]] %in% full_units) && !(!is.null(gc) && any(gc$view == want$view[[i]] & gc$engine == want$engine[[i]])))
        gc <- rbind(gc, data.frame(view = want$view[[i]], engine = want$engine[[i]], n_targets = NA_integer_, n_scored = NA_integer_, n_recovered = NA_integer_,
            verdict = not_decided(want$unit[[i]])))
    STUCK_TEXT <- paste0("INVALID (input stuck: its full-n unit failed in ", STUCK_COPIES, " copies at the freeze; not decided)")
    for (i in seq_len(nrow(stuck_pairs))) {
        hit <- if (is.null(gc)) integer() else which(gc$view == stuck_pairs$view[[i]] & gc$engine == stuck_pairs$engine[[i]])
        if (length(hit)) gc$verdict[hit] <- STUCK_TEXT
        else gc <- rbind(gc, data.frame(view = stuck_pairs$view[[i]], engine = stuck_pairs$engine[[i]], n_targets = NA_integer_, n_scored = NA_integer_, n_recovered = NA_integer_, verdict = STUCK_TEXT))
    }
    if (!is.null(gc)) out(gc, "gate-correctness.tsv")
    if ("full-int" %in% full_units) {
        it <- int_tables("full-int")
        any_assoc <- length(it$assoc_factors) > 0L
        v <- k347_gate_integration(full[full$unit == "full-int", , drop = FALSE], any_assoc)
        # any missing or failed input of a view that has a scored target makes the gate "not decided", PASS or FAIL alike (VAL-845 (7), VAL-870 (1));
        # a view with no scored target (the metabolite KEGG view, N5) is no input of the gate
        scored <- paste(want$view, want$engine)[want$engine != "proteomics_gprofiler"]
        miss <- inp$engine != "proteomics_gprofiler" & inp$status != "ran" & paste(inp$view, inp$engine) %in% scored
        if (any_assoc && any(miss)) v <- paste0("INVALID (input missing: ", paste(unique(inp$status[miss]), collapse = ", "), ")")
        if (any_assoc && any(stuck_pairs$engine != "proteomics_gprofiler")) v <- STUCK_TEXT   # a decided FAIL (no factor associated) does not depend on any view; a stuck full-int itself is the branch below (F5-2)
        sp <- rd(file.path(it$dir, "integration", "full-int-support.tsv"))   # KIT-349 support of the associated factors: recorded and reported, not gating (VAL-870 (3))
        sup <- if (has(sp, c("factor", "status", "refits"))) sp[sp$factor %in% it$assoc_factors, , drop = FALSE] else NULL
        out(data.frame(any_factor_associated = any_assoc, verdict = v,
            support_status = if (is.null(sup)) (if (is.null(sp)) "not_recorded" else "none") else if (!nrow(sup)) "none" else paste(paste0(sup$factor, "=", sup$status), collapse = ";"),
            support_refits = if (has(sp, "refits") && nrow(sp)) as.integer(sp$refits[[1L]]) else NA_integer_), "gate-integration.tsv")
    } else out(data.frame(any_factor_associated = NA, verdict = if (any(stuck_pairs$engine != "proteomics_gprofiler")) STUCK_TEXT else not_decided("full-int"), support_status = NA_character_, support_refits = NA_integer_), "gate-integration.tsv")
    # replication curve (descriptive): per n and scored target, recovery rate over the draws whose enrichment input was produced, with the
    # number of draws without one (did_not_run, hook or step error, service refusal, no table: VAL-870 (2)), median best rank with its IQR
    curve_units <- sort(unique(grep("^(curve-proteomics-|intcurve-)", c(ls(cand_idx), all_planned), value = TRUE)))   # planned draws too: a draw that never completed in any copy is a missing draw (N-1, N2, N-4)
    if (length(curve_units)) {
        cu <- do.call(rbind, lapply(curve_units, unit_recovery))
        cu$n_group <- as.integer(ifelse(grepl("^curve-", cu$unit), sub("^curve-[a-z]+-n([0-9]+)-.*$", "\\1", cu$unit), sub("^intcurve-n([0-9]+)-.*$", "\\1", cu$unit)))
        cu <- cu[cu$scored & cu$role == "target", , drop = FALSE]
        if (nrow(cu)) {
            agg <- do.call(rbind, lapply(split(cu, list(cu$engine, cu$view, cu$set_id, cu$n_group), drop = TRUE), function(g) {
                m <- g[g$input_ok, , drop = FALSE]; r <- m$best_rank[!is.na(m$best_rank)]
                data.frame(engine = g$engine[[1L]], view = g$view[[1L]], set_id = g$set_id[[1L]], n_group = g$n_group[[1L]], draws = nrow(m), draws_missing = nrow(g) - nrow(m),
                    recovery_rate = if (nrow(m)) mean(m$recovered) else NA_real_, median_rank = if (length(r)) stats::median(r) else NA_real_,
                    rank_q25 = if (length(r)) unname(stats::quantile(r, .25)) else NA_real_, rank_q75 = if (length(r)) unname(stats::quantile(r, .75)) else NA_real_)
            }))
            out(agg, "curve-recovery.tsv")
        }
    }
}


# ---- KIT-428: the exports of the real full-n integration unit and the permuted-factor enrichment null (H2 to H8, H15) ---------------------
# The summary holds aggregates only: variance explained, leave-out correlations, identifier counts, terms per category, pathway values.
fi <- chosen("full-int")
if (!is.null(fi)) {
    cp <- function(f, name = f) { x <- rd(file.path(fi, f)); if (is.data.frame(x) && nrow(x)) out(x[!names(x) %in% "job"], name) }
    cp(file.path("integration", "full-int-variance.tsv"), "variance-explained.tsv")
    cp(file.path("integration", "full-int-support.tsv"), "leave-out-correlations.tsv")
    cp(file.path("integration", "full-int-modelfeatures.tsv"), "model-features.tsv")
    cp("string-counts.tsv", "string-identifier-counts.tsv"); cp("rank-counts.tsv"); cp("string-term-sizes.tsv"); cp("string-target-detail.tsv")
    # I428-13: the redacted summary sentences of the real full-n answers (the feature id is replaced by the view and the sign)
    for (f in list.files(file.path(fi, "integration"), "-summary\\.txt$", full.names = TRUE)) file.copy(f, file.path(a$out, basename(f)), overwrite = TRUE)
}
if (!is.null(a$calibration) && file.exists(a$calibration)) {   # I428-13; VAL-994: the counts per omic
    file.copy(a$calibration, file.path(a$out, "calibration.tsv"), overwrite = TRUE)
    cal_all <- k347_read_tsv(a$calibration); if (has(cal_all, c("view", "can_return"))) k347_write_tsv(k347_calibration_counts(cal_all), file.path(a$out, "calibration-outcomes.tsv"))
}
if (!is.null(res) && any(res$ome == "transcriptomics")) {
    dt <- res[res$ome == "transcriptomics", c("unit", "ome", "da_test_selected", "da_test_ran"), drop = FALSE]
    dt$expected <- ifelse(grepl("^(curve-transcriptomics-|full-transcriptomics$|nullrel-app-)", dt$unit), vapply(dt$unit, exp_test, ""), NA_character_)   # the forced arms have no expected test
    dt$match <- ifelse(is.na(dt$expected), NA, !is.na(dt$da_test_ran) & dt$da_test_selected == dt$da_test_ran & dt$da_test_ran == dt$expected)
    out(dt, "da-test.tsv")
}
en_units <- grep("^enrichnull-", ls(cand_idx), value = TRUE)
if (length(en_units)) {
    en_units <- sort(en_units[!vapply(en_units, function(u) is.null(chosen(u)), logical(1))])
    # the identity of the factor each job scored against the freeze run's full-n unit (K428-R1-01)
    idr <- if (!is.null(fi)) rd(file.path(fi, "integration", "full-int-identity.tsv"))
    folders <- unique(vapply(en_units, chosen, ""))
    id_rows <- lapply(folders, function(d) {
        x <- rd(file.path(d, "integration", paste0("model-", sub("^k347-", "", basename(d)), "-identity.tsv")))
        data.frame(folder = d, run = basename(dirname(d)), job = basename(d), identity = if (has(x, c("field", "value")) && has(idr, c("field", "value"))) k347_identity_compare(idr, x) else "invalid", stringsAsFactors = FALSE)
    })
    id_tab <- if (length(id_rows)) do.call(rbind, id_rows)
    if (!is.null(id_tab)) out(id_tab[c("run", "job", "identity")], "enrichnull-identity.tsv")
    bad_folders <- if (is.null(id_tab)) character() else id_tab$folder[id_tab$identity == "invalid"]
    en_units <- en_units[!vapply(en_units, function(u) chosen(u) %in% bad_folders, logical(1))]   # outside the declared tolerance: invalid (mechanics, VAL-54)
    f_real <- if (has(idr, c("field", "value")) && any(idr$field == "factor")) idr$value[idr$field == "factor"][[1L]] else NA_character_
    terms_of <- function(u) rd(file.path(chosen(u), "enrichnull-terms.tsv"))
    sizes_of <- function(u) rd(file.path(chosen(u), "enrichnull-sizes.tsv"))
    ans <- do.call(rbind, lapply(en_units, function(u) { x <- rd(file.path(chosen(u), "enrichnull-answers.tsv")); x[which(x$unit == u), , drop = FALSE] }))
    if (!is.null(ans)) out(ans[c("unit", "set", "terms_total", if ("string_version" %in% names(ans)) "string_version", "state", "sent", "recognised", "unrecognised")], "enrichnull-answers.tsv")
    # I428-09: the STRING versions of the permuted answers, the calibration answers and the real full-n answers, side by side (a difference is reported)
    cal0 <- if (!is.null(a$calibration) && file.exists(a$calibration)) k347_read_tsv(a$calibration)
    sv0 <- rd(file.path(fi %||% "", "service-versions.tsv"))
    vv <- do.call(rbind, Filter(Negate(is.null), list(
        if (has(ans, "string_version")) data.frame(source = "enrichnull", version = ans$string_version, stringsAsFactors = FALSE),
        if (has(cal0, "string_version")) data.frame(source = "calibration", version = cal0$string_version, stringsAsFactors = FALSE),
        if (has(sv0, c("field", "value"))) { x <- sv0[grepl("string.*version|version.*string", sv0$field, ignore.case = TRUE), , drop = FALSE]; if (nrow(x)) data.frame(source = "full-int", version = as.character(x$value), stringsAsFactors = FALSE) })))
    if (!is.null(vv)) { vt <- as.data.frame(table(source = vv$source, version = vv$version, useNA = "ifany"), stringsAsFactors = FALSE); vt <- vt[vt$Freq > 0, , drop = FALSE]
        vt$distinct_versions <- length(unique(vv$version[!is.na(vv$version)])); out(vt, "enrichnull-string-versions.tsv") }
    # terms returned per category, real and permuted
    sz <- do.call(rbind, lapply(en_units, function(u) { x <- sizes_of(u); if (is.null(x)) NULL else x[which(x$unit == u), c("unit", "set", "category", "n_terms", "max_genes_in_set"), drop = FALSE] }))
    if (!is.null(sz) && nrow(sz)) {
        sz$view_ome <- sub("^(proteomics|transcriptomics).*$", "\\1", sz$set)
        # I428-02: real_terms is the scored factor's (not the maximum over factors); a unit that returned no term of a category counts 0 for it
        real_sz <- rd(file.path(fi %||% "", "string-term-sizes.tsv"))
        real_ok <- has(real_sz, c("unit", "factor", "set", "category", "n_terms")) && !is.na(f_real)
        rs <- if (real_ok) { x <- real_sz[real_sz$unit == "full-int" & real_sz$factor == f_real, , drop = FALSE]; x$view_ome <- sub("^(proteomics|transcriptomics).*$", "\\1", x$set); x }
        all_units <- sort(unique(sz$unit))
        cats <- sort(unique(c(sz$category[!is.na(sz$category)], if (real_ok) rs$category)))
        agg <- if (length(cats)) do.call(rbind, lapply(c("proteomics", "transcriptomics"), function(vw) do.call(rbind, lapply(cats, function(cat) {
            per <- vapply(all_units, function(u) sum(num(sz$n_terms[sz$unit == u & sz$view_ome == vw & !is.na(sz$category) & sz$category == cat])), numeric(1))
            r <- if (real_ok) rs$n_terms[rs$view_ome == vw & rs$category == cat] else NULL
            data.frame(view = vw, category = cat, permutations = length(all_units), terms_median = stats::median(per), terms_min = min(per), terms_max = max(per),
                real_terms = if (!real_ok) NA_real_ else if (length(r)) max(num(r)) else 0)
        }))))
        # the per-category ratio (descriptive, VAL-975): terms returned over the g:Profiler measured-set count of the same source, for KEGG, Reactome and GO only
        denom <- function(view, cat) {
            src <- K347_CATEGORY_SOURCE[cat]; ome <- view; fu <- chosen(paste0("full-", ome))
            m <- if (!is.null(fu) && !is.na(src)) rd(file.path(fu, paste0("membership-", ome, ".tsv"))) else NULL
            if (has(m, "source") && !is.na(src)) sum(m$source == src, na.rm = TRUE) else NA_real_
        }
        if (!is.null(agg)) {
            agg$testable_sets <- vapply(seq_len(nrow(agg)), function(i) denom(agg$view[[i]], agg$category[[i]]), numeric(1))
            agg$real_ratio <- ifelse(is.finite(agg$testable_sets) & agg$testable_sets > 0, agg$real_terms / agg$testable_sets, NA_real_)
            out(agg, "enrichnull-categories.tsv")
        }
    }
    # the pathway rule (H8): e0 from the freeze run's real answer for the scored factor, e_b from each valid permutation
    if (!is.null(pairs) && !is.null(fi) && has(idr, c("field", "value"))) {
        f_real <- idr$value[idr$field == "factor"][[1L]]
        it <- int_tables("full-int")
        real <- if (!is.null(it$tg)) it$tg[it$tg$factor == f_real & it$tg$engine == "string", , drop = FALSE]
        tpf <- file.path(here, "frozen", "targets-posthoc.tsv")
        pr <- if (file.exists(tpf)) k347_apply_posthoc(pairs, k347_read_tsv(tpf)) else pairs
        pr <- pr[pr$engine == "integration_string" & pr$scored, , drop = FALSE]
        cal <- if (!is.null(a$calibration) && file.exists(a$calibration)) k347_read_tsv(a$calibration)
        tt <- do.call(rbind, lapply(en_units, function(u) { x <- terms_of(u); if (is.null(x)) NULL else x[which(x$unit == u), , drop = FALSE] }))
        rule <- do.call(rbind, lapply(seq_len(nrow(pr)), function(i) {
            ome <- VIEW_OME[[pr$view[[i]]]]
            r0 <- if (is.null(real)) empty_rows else { x <- real[real$view_ome == ome, , drop = FALSE]; data.frame(key = x$key, p_adjusted = x$p_adjusted, direction_icu = x$direction_icu) }
            e0 <- k347_enrich_e(r0, pr$set[[i]], pr$expected[[i]])
            valid <- vapply(en_units, function(u) { a1 <- rd(file.path(chosen(u), "enrichnull-answers.tsv")); any(a1$unit == u & startsWith(a1$set, ome)) }, logical(1))
            eb <- vapply(en_units[valid], function(u) { x <- if (is.null(tt)) NULL else tt[tt$unit == u & startsWith(tt$set, ome), , drop = FALSE]
                k347_enrich_e(if (is.null(x)) empty_rows else x, pr$set[[i]], pr$expected[[i]]) }, numeric(1))
            r <- k347_pathway_rule(e0, unname(eb))
            can <- if (is.null(cal)) NA else { z <- cal$can_return[cal$view == pr$view[[i]] & cal$set_id == pr$set_id[[i]]]; if (length(z)) as.logical(z[[1L]]) else NA }
            cbind(set_id = pr$set_id[[i]], role = pr$role[[i]], view = pr$view[[i]], expected = pr$expected[[i]], r, can_return = can,
                new_rule_status = if (isFALSE(can)) "not scored under the new rule" else if (is.na(can)) "calibration missing" else if (identical(r$status, "INCOMPLETE")) "INCOMPLETE" else "scored")
        }))
        if (!is.null(rule)) out(rule, "enrichnull-rule.tsv")
    }
}

# 3. top-20 Jaccard against full-<ome> (descriptive), and the mean pairwise overlap between draws (computed by the jobs from the planner's seeds)
draws <- if (is.null(res)) NULL else res[grepl("^curve-", res$unit), ]
if (!is.null(draws) && nrow(draws)) {
    full <- res[res$unit == paste0("full-", res$ome), ]   # the reference is the full-n unit of the same ome (never the integration unit's sub-run)
    jac <- function(x, y) { x <- strsplit(x, ";")[[1L]]; y <- strsplit(y, ";")[[1L]]; length(intersect(x, y)) / length(union(x, y)) }
    draws$n_group <- as.integer(sub("^curve-[a-z]+-n([0-9]+)-.*$", "\\1", draws$unit))
    draws$jaccard_top20_vs_full <- vapply(seq_len(nrow(draws)), function(i) { f <- full$top20[full$ome == draws$ome[[i]]]; if (length(f) && !is.na(f[[1L]]) && !is.na(draws$top20[[i]])) jac(draws$top20[[i]], f[[1L]]) else NA_real_ }, numeric(1))
    out(do.call(rbind, lapply(split(draws, list(draws$ome, draws$n_group), drop = TRUE), function(g)
        data.frame(ome = g$ome[[1L]], n_group = g$n_group[[1L]], draws = nrow(g), jaccard_median = stats::median(g$jaccard_top20_vs_full, na.rm = TRUE),
            jaccard_q25 = unname(stats::quantile(g$jaccard_top20_vs_full, .25, na.rm = TRUE)), jaccard_q75 = unname(stats::quantile(g$jaccard_top20_vs_full, .75, na.rm = TRUE)),
            n_bh_sig_median = stats::median(num(g$n_bh_sig), na.rm = TRUE)))), "curve-summary.tsv")
}
ov <- unlist(lapply(dirs, function(d) { f <- file.path(d, "overlap.tsv"); f[file.exists(f)] }))
if (length(ov) && !is.null(rd(ov[[1L]]))) out(rd(ov[[1L]]), "curve-draw-overlap.tsv")

# 4. time and memory per ome x step x size (the tree peak from the 1 s sampler; the figures include earlier steps' memory); a job folder
# name repeats in a re-dispatch, so the tree rows are matched on the run as well as the job
steps <- collect("measure/steps.tsv")
tree <- collect("measure/tree.tsv")
if (!is.null(steps)) {
    steps$tree_peak_mib <- NA_real_; steps$tree_samples <- 0L
    if (!is.null(tree)) for (i in seq_len(nrow(steps))) {
        r <- tree[tree$run == steps$run[[i]] & tree$job == steps$job[[i]] & tree$label == paste0(steps$context[[i]], "|", steps$step[[i]]), ]
        steps$tree_samples[[i]] <- nrow(r); if (nrow(r)) steps$tree_peak_mib[[i]] <- max(r$tree_rss_mib)
    }
    out(steps, "measurement.tsv")
}
bad <- k347_assert_aggregate_only(a$out)
if (length(bad)) { unlink(list.files(a$out, full.names = TRUE), recursive = TRUE); cat("NOT AGGREGATE-ONLY (K428 H14): the summary folder was emptied;", bad, "\n"); quit(status = 4L) }
cat("report written\n")
