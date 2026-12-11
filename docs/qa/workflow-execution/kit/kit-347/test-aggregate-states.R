# KIT-347 whole-path invariant (VAL-845 (7)), checked empirically against aggregate.R over an enumerated state space.
# Evidence, not a gate: it runs to the end and prints every case that breaks the invariant; it need not pass on the current
# code. Exit 0 = the enumeration ran; exit 2 = a harness error (the all-valid baseline did not read as designed, or a case
# could not be built). Run: Rscript test-aggregate-states.R
#
# The invariant, per gate the report or freeze outputs:
#   - a gate with any bad input is INVALID or INCOMPLETE ("not decided"), or the freeze prints INCOMPLETE or stops;
#   - never PASS or FAIL;
#   - a fully valid null is FAIL (correctness and integration gates);
#   - a valid copy is never displaced by a bad one (any copy "ok" => the valid verdict).
#
# Synthetic job folders follow run-job.R (units-status.tsv, unit-results.tsv, prot-enrichment-status/terms.tsv,
# membership-<ome>.tsv, integration/<tag>-*.tsv, measure/steps.tsv, hook-errors.tsv, units.tsv) and the shapes of the
# lifecycle artifacts of run 48706020728.
#
# State space. Units under test (one at a time; every other unit valid in the current run's base folder):
#   report: null-<ome>-007 (x4 omes; full-n permutations: null discovery, and for proteomics the enrichment null),
#           intnull-07 (MOFA2 null, n = 20 per group), full-proteomics, full-int (correctness, integration),
#           full-proteomics and full-int again with a valid NULL payload (nothing significant);
#   freeze: full-proteomics, full-transcriptomics, full-int.
# Per-copy states: ok, absent, failed, hook_error, steps_no_output (status completed, step rows, no output file),
#   killed (step rows only, no status), empty (outputs 0 bytes), header (outputs header-only), na (NA values).
# Copies: every ordered pair (older run 101, newer run 202) of the nine states = 81 per configuration; this includes a
#   single copy in either run (one side absent) and the unit missing altogether (absent, absent).
# Left out (not enumerated here): curve-/intcurve-/size draws (descriptive, no gate), full-lipidomics/full-metabolomics
#   (no gate reads them), fullbatch units, three or more copies, two copies inside one run, a bad copy in the current run
#   root (copies are always in prior runs), stale or wrong-stage copies (lc- tags), NA in the full-int association table
#   (R1 decides it: NA = not associated), service refusals (skipped.txt), and partial rows (only 0-byte and header-only).
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "lib.R"))
root0 <- file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "k347-states"); unlink(root0, recursive = TRUE); dir.create(root0, recursive = TRUE)
results_file <- file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "k347-states-results.tsv")
OMES <- c("proteomics", "transcriptomics", "lipidomics", "metabolomics")
STATES <- c("ok", "absent", "failed", "hook_error", "steps_no_output", "killed", "empty", "header", "na")
GATES <- c(paste0("null-discovery:", OMES), "null-enrichment", "null-mofa2", "correctness:protein/proteomics_gprofiler",
    "correctness:protein/integration_string", "correctness:rna/integration_string", "correctness:metabolite/integration_kegg", "integration")
agg <- function(args) {
    o <- suppressWarnings(system2("Rscript", c(file.path(here, "aggregate.R"), args), stdout = TRUE, stderr = TRUE))
    list(out = o, status = as.integer(attr(o, "status") %||% 0L))
}

# ---- what run-job.R writes for one unit ---------------------------------------------------------------------------------
PROT_MEM <- data.frame(tag = "full-proteomics", view = "proteomics", n_background = 5000L, gprofiler_version = "e114",
    set = c("KEGG:04610", "GO:0006953", "REAC:114608", "REAC:909733", "KEGG:00100", "KEGG:00970", "KEGG:04146"),
    term_size_in_background = c(60L, 90L, 4L, 30L, 20L, 25L, 15L), source = "KEGG", stringsAsFactors = FALSE)
TRX_MEM <- data.frame(tag = "full-transcriptomics", view = "transcriptomics", n_background = 15000L, gprofiler_version = "e114",
    set = c("KEGG:04660", "REAC:6798695", "REAC:909733", "KEGG:00100", "KEGG:00970", "KEGG:04146"),
    term_size_in_background = c(80L, 400L, 60L, 40L, 70L, 60L), source = "KEGG", stringsAsFactors = FALSE)
unit_type <- function(u) if (grepl("^null-", u)) "perm" else if (grepl("^intnull-", u)) "intnull" else
    switch(u, "full-proteomics" = "fullprot", "full-transcriptomics" = "fulltrx", "full-int" = "fullint")
unit_ome <- function(u) if (grepl("^null-", u)) sub("^null-([a-z]+)-.*$", "\\1", u) else
    if (u == "full-proteomics") "proteomics" else if (u == "full-transcriptomics") "transcriptomics" else NA_character_
res_row <- function(unit, ome, exit = "completed", n_bh = 0L, na = FALSE) {
    done <- identical(exit, "completed") && !na
    data.frame(unit = unit, ome = ome, exit = exit, n_tested = if (done) 2000L else NA_integer_, n_bh_sig = if (done) as.integer(n_bh) else NA_integer_,
        n_s_own_sig = if (done) 0L else NA_integer_, share_p05 = if (done) 0.05 else NA_real_, top20 = if (done) "a;b" else NA_character_, stringsAsFactors = FALSE)
}
step_rows <- function(unit, steps, status = rep("ok", length(steps))) data.frame(job = "k347-x", context = unit, step = steps, status = status,
    started_utc = "2026-12-11T00:00:00.000Z", wall_s_total = 1, spacing_s = 0, wall_s_excl_spacing = 1, vmhwm_mib = 100, vmrss_mib = 100,
    gc_max_used_mib = 50, stringsAsFactors = FALSE)
terms_rows <- function(tag, keys, p) data.frame(tag = tag, contrast = "groupICU-groupnonICU", direction = "up", key = keys, p_adjusted = p,
    direction_raw = NA, size = 10, rank = seq_along(keys), n_terms = length(keys), stringsAsFactors = FALSE)
pstat_row <- function(unit, lists) data.frame(unit = unit, status = "ran", lists_with_terms = as.integer(lists), lists_not_tested = 0L,
    test_mode = FALSE, service = "gprofiler2:e114", stringsAsFactors = FALSE)
assoc_rows <- function(p1, p2) data.frame(factor = c("Factor1", "Factor2"), p_value = c(p1, p2), p_adjusted = c(p1, p2), status = "tested", stringsAsFactors = FALSE)
target_rows <- function(set, engine, keys, raw, p) { n <- length(keys)
    data.frame(tag = rep("full-int", n), factor = rep("Factor1", n), set = rep(set, n), engine = rep(engine, n), key = keys, p_adjusted = rep(p, n),
        direction_raw = raw, size = rep(NA_real_, n), rank = seq_len(n), n_terms = rep(100L, n), stringsAsFactors = FALSE) }
steps_for <- function(u) switch(unit_type(u),
    perm = paste0(unit_ome(u), ":", c("import", "design", "norm", "da", if (unit_ome(u) == "proteomics") "enrichment")),
    intnull = c(paste0(OMES, ":da"), "int:find_inputs", "int:open_project", "int:match_samples", "int:confirm_match", "int:train_model", "int:results"),
    fullprot = c("proteomics:import", "proteomics:design", "proteomics:da", "proteomics:enrichment", "membership:proteomics"),
    fulltrx = c("transcriptomics:import", "transcriptomics:design", "transcriptomics:da", "membership:transcriptomics"),
    fullint = c(paste0(OMES, ":da"), "int:find_inputs", "int:open_project", "int:match_samples", "int:confirm_match", "int:train_model", "int:results", "int:enrich:Factor1"))

# The output files of a unit. payload: "sig"/"nosig" (permutations: one discovery or none), "pos"/"null" (full-n: targets
# recovered or nothing significant). variant: "ok", "na" (NA values), "hook" (what is left when the post-cell hook errors),
# "template" (every file the unit can write, for the empty and header-only states).
files_for <- function(u, payload, variant = "ok") {
    t <- unit_type(u); o <- unit_ome(u); na <- variant == "na"; f <- list()
    if (t == "perm") {
        f[["unit-results.tsv"]] <- res_row(u, o, n_bh = if (payload == "sig") 1L else 0L, na = na)
        if (o == "proteomics" && variant != "hook") {   # the hook runs the enrichment: a hook error before it leaves no status row
            f[["prot-enrichment-status.tsv"]] <- pstat_row(u, if (payload == "sig") 1L else 0L)
            if (payload == "sig" || variant == "template") f[["prot-enrichment-terms.tsv"]] <- terms_rows(u, "GO:0000001", if (na) NA_real_ else 0.01)
        }
    } else if (t == "intnull") {
        f[[file.path("integration", paste0(u, "-association.tsv"))]] <- if (na) assoc_rows(NA_real_, NA_real_) else assoc_rows(if (payload == "sig") 0.01 else 0.6, 0.7)
        f[["unit-results.tsv"]] <- do.call(rbind, lapply(OMES, function(x) res_row(u, x)))
    } else if (t == "fullprot") {
        f[["unit-results.tsv"]] <- res_row(u, o, n_bh = 100L)
        # a hook error raised in run_membership comes after the status row "ran" was appended: no terms, no membership (T1 class)
        f[["prot-enrichment-status.tsv"]] <- pstat_row(u, if (payload == "pos") 2L else 0L)
        if (variant != "hook") {
            if (payload == "pos" || variant == "template") f[["prot-enrichment-terms.tsv"]] <- terms_rows(u, c("KEGG:04610", "GO:0006953", "REAC:909733"), if (na) NA_real_ else 0.01)
            m <- PROT_MEM; if (na) m$term_size_in_background <- NA_integer_; f[["membership-proteomics.tsv"]] <- m
        }
    } else if (t == "fulltrx") {
        f[["unit-results.tsv"]] <- res_row(u, o, n_bh = 100L)
        m <- TRX_MEM; if (na) m$term_size_in_background <- NA_integer_; f[["membership-transcriptomics.tsv"]] <- m
    } else {
        I <- function(x) file.path("integration", paste0("full-int-", x))
        pos <- payload == "pos" || variant == "template"; p <- if (na) NA_real_ else 0.001
        f[[I("association.tsv")]] <- assoc_rows(0.001, 0.6)
        f[[I("orientation.tsv")]] <- data.frame(factor = c("Factor1", "Factor2"), sign_icu_raw = 1, direction_sign = 1, orientation = 1)
        f[[I("Factor1-skipped.txt")]] <- list(lines = "none")
        f[[I("Factor1-proteomics_string-targets.tsv")]] <- target_rows("proteomics string", "string",
            if (pos) c("KEGG:04610", "GO:0006953", "REAC:909733") else character(), if (pos) c("top", "top", "top") else character(), p)
        f[[I("Factor1-transcriptomics_string-targets.tsv")]] <- target_rows("transcriptomics string", "string",
            if (pos) c("REAC:6798695", "KEGG:04660", "REAC:909733") else character(), if (pos) c("top", "bottom", "top") else character(), p)
        f[[I("Factor1-metabolomics_x_kegg-targets.tsv")]] <- target_rows("metabolomics_x kegg", "camera", if (pos) "KEGG:00380" else character(), if (pos) "Up" else character(), p)
        f[[I("Factor1-metabolomics_x_kegg-sizes.tsv")]] <- data.frame(set = "metabolomics_x kegg", key = c("KEGG:00380", "KEGG:00100"), size = if (na) NA_integer_ else c(7L, 3L))
        f[["unit-results.tsv"]] <- do.call(rbind, lapply(OMES, function(x) res_row(u, x, n_bh = 10L)))
    }
    f
}

# One copy of a unit in one state: status row, planned row, step rows, hook row, output files.
gen <- function(u, state, payload) {
    t <- unit_type(u); o <- unit_ome(u); st <- steps_for(u)
    kind <- c(perm = "perm", intnull = "integration_perm", fullprot = "full", fulltrx = "full", fullint = "integration")[[t]]
    idx <- if (grepl("-[0-9]+$", u)) as.integer(sub("^.*-", "", u)) else 1L
    n <- if (t == "intnull") 20L else 0L
    srow <- function(s) data.frame(unit = u, kind = kind, n = n, index = idx, arm = "primary", status = s, stringsAsFactors = FALSE)
    g <- list(plan = data.frame(unit = u, kind = kind, n = n, index = idx, arm = "primary", enrich = if (identical(o, "proteomics")) "true" else "false",
        omes = if (is.na(o)) paste(OMES, collapse = ",") else o, stringsAsFactors = FALSE), files = list())
    if (state == "absent") return(list(files = list()))
    if (state == "killed") { g$steps <- step_rows(u, st[1:2]); return(g) }
    if (state == "failed") {
        k <- if (t == "fullint") match("int:train_model", st) else grep(":da$", st)[[1L]]
        g$steps <- step_rows(u, st[seq_len(k)], c(rep("ok", k - 1L), "error:simpleError"))
        g$status <- srow(switch(t, intnull = "ome_not_completed:proteomics", fullint = "driver_error:simpleError:out of memory", "did_not_complete"))
        g$files[["unit-results.tsv"]] <- switch(t, fullint = do.call(rbind, lapply(OMES, function(x) res_row(u, x, n_bh = 10L))),
            intnull = res_row(u, "proteomics", "did_not_complete"), res_row(u, o, "did_not_complete"))
        return(g)
    }
    g$status <- srow("completed"); g$steps <- step_rows(u, st)
    if (state == "ok") g$files <- files_for(u, payload)
    else if (state == "na") g$files <- files_for(u, payload, "na")
    else if (state == "hook_error") {
        g$files <- files_for(u, payload, "hook")
        g$hook <- data.frame(unit = u, ome = if (is.na(o)) "lipidomics" else o, hook = "error", class = "simpleError", stringsAsFactors = FALSE)
        if (t == "fullprot") g$steps$status[g$steps$step == "membership:proteomics"] <- "error:k347_stop"
        if (t == "perm" && o == "proteomics") g$steps <- g$steps[g$steps$step != "proteomics:enrichment", , drop = FALSE]
    } else if (state == "steps_no_output") g$files <- list()
    else if (state %in% c("empty", "header")) {
        tf <- files_for(u, if (t %in% c("perm", "intnull")) "sig" else "pos", "template")
        g$files <- lapply(tf, function(x) if (state == "empty") "EMPTY" else if (is.data.frame(x)) x[0, , drop = FALSE] else x)
    } else stop("unknown state ", state)
    g
}

write_folder <- function(d, gens) {
    dir.create(file.path(d, "integration"), recursive = TRUE, showWarnings = FALSE)
    where <- c(status = "units-status.tsv", plan = "units.tsv", steps = "measure/steps.tsv", hook = "hook-errors.tsv")
    for (k in names(where)) {
        x <- Filter(Negate(is.null), lapply(gens, function(g) g[[k]]))
        if (length(x)) k347_write_tsv(do.call(rbind, x), file.path(d, where[[k]]))
    }
    files <- list()
    for (g in gens) for (p in names(g$files)) files[[p]] <- c(files[[p]], list(g$files[[p]]))
    for (p in names(files)) {
        path <- file.path(d, p); dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE); xs <- files[[p]]
        if (any(vapply(xs, identical, logical(1), "EMPTY"))) file.create(path)
        else if (is.data.frame(xs[[1L]])) k347_write_tsv(do.call(rbind, xs), path)
        else writeLines(unlist(lapply(xs, function(x) x$lines)), path)
    }
}

# ---- the base: every other unit valid, in the current run's folder ----------------------------------------------------------
BASE_UNITS <- c(sprintf("null-%s-%03d", rep(OMES, each = 100L), 1:100), sprintf("intnull-%02d", 1:20), "full-proteomics", "full-transcriptomics", "full-int")
# valid world "pos": 12 of 100 permutations with a discovery (11 + unit 007: FAIL; 007 removed: PASS would follow), 5 of 20 MOFA2
# permutations associated (4 + unit 07: FAIL), full-n targets recovered (PASS); world "null": nothing significant anywhere
base_payload <- function(u, world) {
    t <- unit_type(u); i <- suppressWarnings(as.integer(sub("^.*-", "", u)))
    if (world == "null") return(if (t %in% c("perm", "intnull")) "nosig" else "null")
    switch(t, perm = if (i %in% c(7L, 90:100)) "sig" else "nosig", intnull = if (i %in% c(7L, 17:20)) "sig" else "nosig", "pos")
}
build_base <- function(key, exclude = character(), world = "pos") {
    r <- file.path(root0, "base", key)
    write_folder(file.path(r, "k347-base"), lapply(setdiff(BASE_UNITS, exclude), function(u) gen(u, "ok", base_payload(u, world))))
    r
}

# ---- reading the outputs ---------------------------------------------------------------------------------------------------
read_gates <- function(out) {
    rd <- function(f) { p <- file.path(out, f); if (file.exists(p)) k347_read_tsv(p) }
    v <- stats::setNames(rep("MISSING", length(GATES)), GATES)
    g <- rd("gate-null-discovery.tsv"); for (o in OMES) if (!is.null(g) && any(g$ome == o)) v[[paste0("null-discovery:", o)]] <- g$verdict[g$ome == o][[1L]]
    g <- rd("gate-null-enrichment.tsv"); if (!is.null(g) && nrow(g)) v[["null-enrichment"]] <- g$verdict[[1L]]
    g <- rd("gate-null-mofa2.tsv"); if (!is.null(g) && nrow(g)) v[["null-mofa2"]] <- g$verdict[[1L]]
    g <- rd("gate-correctness.tsv")
    if (!is.null(g)) for (i in seq_len(nrow(g))) { k <- paste0("correctness:", g$view[[i]], "/", g$engine[[i]]); if (k %in% GATES) v[[k]] <- g$verdict[[i]] }
    g <- rd("gate-integration.tsv"); if (!is.null(g) && nrow(g)) v[["integration"]] <- g$verdict[[1L]]
    v
}
cls <- function(v) { if (is.na(v)) return("MISSING")
    for (k in c("PASS", "FAIL", "INVALID", "INCOMPLETE", "NO GATE", "MISSING", "CRASH", "STOP", "DECIDED_SAME", "DECIDED_CHANGED")) if (startsWith(v, k)) return(k)
    "OTHER" }
last_line <- function(o) { o <- o[nzchar(trimws(o))]; if (length(o)) substr(gsub("\t", " ", o[[length(o)]]), 1L, 160L) else "" }
run_freeze <- function(ins, out, sha_base) {
    r <- agg(c("freeze", "--in", ins, "--out", out)); pf <- file.path(out, "pairs.tsv")
    if (!file.exists(pf)) return(if (any(grepl("KIT-347 STOP", r$out))) paste("STOP:", last_line(r$out)) else paste("CRASH:", last_line(r$out)))
    if (any(grepl("ENRICHMENT INCOMPLETE", r$out))) return(paste0("INCOMPLETE (", paste(grep("^enrichment input .*: (?!ran$)", r$out, value = TRUE, perl = TRUE), collapse = "; "), ")"))
    if (identical(k347_sha256(pf), sha_base)) "DECIDED_SAME (pairs.tsv as the all-valid freeze, nothing printed INCOMPLETE)" else "DECIDED_CHANGED (pairs.tsv differs from the all-valid freeze, nothing printed INCOMPLETE)"
}

# ---- baselines -----------------------------------------------------------------------------------------------------------------
harness_error <- function(...) { cat("HARNESS ERROR:", ..., "\n"); quit(status = 2L) }
b1 <- build_base("all-pos")
sha_b1 <- NULL
fz <- agg(c("freeze", "--in", b1, "--out", file.path(root0, "frozen")))
FROZEN <- file.path(root0, "frozen", "pairs.tsv")
if (!file.exists(FROZEN) || any(grepl("ENRICHMENT INCOMPLETE", fz$out))) harness_error("the all-valid freeze did not write pairs.tsv cleanly:", paste(fz$out, collapse = " | "))
sha_b1 <- k347_sha256(FROZEN)
r <- agg(c("report", "--in", b1, "--out", file.path(root0, "b1-out"), "--pairs", FROZEN))
if (r$status != 0L) harness_error("the all-valid report crashed:", last_line(r$out))
B1 <- read_gates(file.path(root0, "b1-out"))
B1_DESIGN <- c(rep("FAIL", 6L), rep("PASS", 5L)); names(B1_DESIGN) <- GATES
if (!identical(unname(vapply(B1, cls, "")), unname(B1_DESIGN))) harness_error("the all-valid report does not read as designed: ", paste(names(B1), B1, sep = "=", collapse = "; "))
BASE_CLS <- vapply(B1, cls, "")
cat("baseline (all valid, positive world): ", paste(names(B1), B1, sep = "=", collapse = "; "), "\n", sep = "")

# ---- cases -----------------------------------------------------------------------------------------------------------------------
configs <- rbind(
    data.frame(unit = c(sprintf("null-%s-007", OMES), "intnull-07", "full-proteomics", "full-int"), mode = "report", payload = "valid", stringsAsFactors = FALSE),
    data.frame(unit = c("full-proteomics", "full-int"), mode = "report", payload = "null", stringsAsFactors = FALSE),
    data.frame(unit = c("full-proteomics", "full-transcriptomics", "full-int"), mode = "freeze", payload = "valid", stringsAsFactors = FALSE))
bases <- list()
for (u in unique(configs$unit)) bases[[u]] <- build_base(paste0("without-", u), exclude = u)
cases <- do.call(rbind, lapply(seq_len(nrow(configs)), function(i) {
    sp <- expand.grid(newer = STATES, older = STATES, stringsAsFactors = FALSE)
    data.frame(configs[rep(i, nrow(sp)), ], older = sp$older, newer = sp$newer, stringsAsFactors = FALSE, row.names = NULL)
}))
fed_gates <- function(u, mode) if (mode == "freeze") "freeze" else switch(unit_type(u),
    perm = c(paste0("null-discovery:", unit_ome(u)), if (unit_ome(u) == "proteomics") "null-enrichment"),
    intnull = "null-mofa2", fullprot = "correctness:protein/proteomics_gprofiler",
    fullint = c("correctness:protein/integration_string", "correctness:rna/integration_string", "correctness:metabolite/integration_kegg", "integration"))
valid_payload <- function(u, p) if (p == "null") "null" else if (unit_type(u) %in% c("perm", "intnull")) "sig" else "pos"
# mechanisms read from aggregate.R before the run (the label says only that the violation was predicted, not that it is accepted)
known <- function(u, states) {
    t <- unit_type(u); has_ok <- "ok" %in% states
    if (has_ok) return(NA_character_)
    if ("hook_error" %in% states) return("aggregate.R never reads hook-errors.tsv")
    if (t %in% c("perm", "intnull") && "na" %in% states) return("NA counts as no discovery (na.rm / which)")
    if (t == "intnull" && any(c("steps_no_output", "header") %in% states)) return("gate-null-mofa2 counts a completed status without its association table")
    NA_character_
}
one_case <- function(i) {
    cs <- cases[i, ]; cd <- file.path(root0, "cases", i); u <- cs$unit; vp <- valid_payload(u, cs$payload)
    for (pr in list(c("101", cs$older), c("202", cs$newer))) {
        dir.create(file.path(cd, "p", pr[[1L]]), recursive = TRUE, showWarnings = FALSE)
        if (pr[[2L]] != "absent") write_folder(file.path(cd, "p", pr[[1L]], "k347-copy"), list(gen(u, pr[[2L]], vp)))
    }
    ins <- paste(c(bases[[u]], file.path(cd, "p", c("101", "202"))), collapse = ":")
    states <- c(cs$older, cs$newer); valid <- "ok" %in% states; fed <- fed_gates(u, cs$mode)
    row <- function(gate, actual, expected, result) data.frame(unit = u, mode = cs$mode, payload = vp, older = cs$older, newer = cs$newer, gate = gate,
        fed = gate %in% fed, actual = actual, expected = expected, result = result, known = if (result == "violation") known(u, states) else NA_character_, stringsAsFactors = FALSE)
    if (cs$mode == "freeze") {
        a <- run_freeze(ins, file.path(cd, "out"), sha_b1); k <- cls(a)
        exp <- if (valid) "DECIDED_SAME" else "INCOMPLETE|STOP"
        res <- if (valid) (if (k == "DECIDED_SAME") "hold" else "violation") else if (k %in% c("INCOMPLETE", "STOP")) "hold" else if (k == "CRASH") "crash" else "violation"
        out <- row("freeze", a, exp, res)
    } else {
        r <- agg(c("report", "--in", ins, "--out", file.path(cd, "out"), "--pairs", FROZEN))
        if (r$status != 0L) {
            out <- row("(report)", paste("CRASH:", last_line(r$out)), if (valid) "the valid verdicts" else "INVALID|INCOMPLETE on the fed gates", if (valid) "violation" else "crash")
        } else {
            v <- read_gates(file.path(cd, "out"))
            out <- do.call(rbind, lapply(GATES, function(g) {
                k <- cls(v[[g]])
                if (g %in% fed && !valid) return(row(g, v[[g]], "INVALID|INCOMPLETE", if (k %in% c("INVALID", "INCOMPLETE")) "hold" else "violation"))
                e <- if (g %in% fed && vp == "null") "FAIL" else BASE_CLS[[g]]
                row(g, v[[g]], e, if (k == e) "hold" else "violation")
            }))
        }
    }
    unlink(cd, recursive = TRUE)
    out
}
cores <- max(1L, parallel::detectCores())
cat("cases:", nrow(cases), "(", nrow(configs), "configurations x", length(STATES)^2, "ordered copy states ) on", cores, "cores\n")
t0 <- proc.time()[["elapsed"]]
got <- parallel::mclapply(seq_len(nrow(cases)), function(i) tryCatch(one_case(i), error = function(e) structure(conditionMessage(e), class = "case_error")), mc.cores = cores)
errs <- which(vapply(got, function(x) inherits(x, "case_error") || inherits(x, "try-error") || is.null(x), logical(1)))
if (length(errs)) harness_error(length(errs), "cases could not be run, first:", errs[[1L]], as.character(got[[errs[[1L]]]]))
R <- do.call(rbind, got)

# the fully valid null world: every input present and valid, nothing significant (correctness and integration must read FAIL)
b2 <- build_base("all-null", world = "null")
r <- agg(c("report", "--in", b2, "--out", file.path(root0, "b2-out"), "--pairs", FROZEN))
B2_DESIGN <- stats::setNames(c(rep("PASS", 6L), rep("FAIL", 5L)), GATES)
B2 <- if (r$status == 0L) read_gates(file.path(root0, "b2-out")) else stats::setNames(rep(paste("CRASH:", last_line(r$out)), length(GATES)), GATES)
R <- rbind(R, do.call(rbind, lapply(GATES, function(g) data.frame(unit = "(all units)", mode = "report", payload = "null-world", older = "ok", newer = "ok", gate = g, fed = TRUE,
    actual = B2[[g]], expected = B2_DESIGN[[g]], result = if (cls(B2[[g]]) == B2_DESIGN[[g]]) "hold" else "violation", known = NA_character_, stringsAsFactors = FALSE))))
k347_write_tsv(R, results_file)

# ---- report ------------------------------------------------------------------------------------------------------------------------
key <- paste(R$unit, R$mode, R$payload, R$older, R$newer)
case_res <- tapply(R$result, key, function(x) if (any(x == "violation")) "violation" else if (any(x == "crash")) "crash" else "hold")
cat(sprintf("ran in %.0f s\n", proc.time()[["elapsed"]] - t0))
cat("cases:", length(case_res), "| hold:", sum(case_res == "hold"), "| violate:", sum(case_res == "violation"), "| crash on bad input only (no PASS/FAIL, but no verdict either):", sum(case_res == "crash"), "\n")
cat("gate checks:", nrow(R), "| hold:", sum(R$result == "hold"), "| violate:", sum(R$result == "violation"), "| crash:", sum(R$result == "crash"), "\n")
V <- R[R$result == "violation", , drop = FALSE]
fmt <- function(x, tag) sprintf("%s unit=%s mode=%s payload=%s older=%s newer=%s gate=%s actual='%s' expected=%s%s", tag, x$unit, x$mode, x$payload, x$older, x$newer, x$gate,
    x$actual, x$expected, ifelse(is.na(x$known), "", paste0(" [expected failure: ", x$known, "]")))
if (nrow(V)) cat(fmt(V, ifelse(V$fed, "VIOLATION", "VIOLATION(cross-gate)")), sep = "\n")
C <- R[R$result == "crash", , drop = FALSE]
if (nrow(C)) cat(fmt(C, "CRASH"), sep = "\n")
cat("\nviolating cases per unit and mode:\n")
vc <- unique(V[c("unit", "mode", "payload", "older", "newer")])
if (nrow(vc)) print(table(paste(vc$unit, vc$mode, vc$payload)))
cat("\ncovered: units", paste(unique(configs$unit), collapse = ", "), "| modes report, freeze | states", paste(STATES, collapse = ", "),
    "| every ordered pair of copies in runs 101 (older) and 202 (newer), with the rest valid in the current run; the fully valid null world.\n")
cat("left out: curve-/intcurve-/size draws (descriptive), full-lipidomics/full-metabolomics (no gate), fullbatch units, 3+ copies, two copies in one run,",
    "a bad copy in the current run root, stale/wrong-stage copies, NA in the full-int association (R1), service refusals, partial rows.\n")
cat("results:", results_file, "\n")
quit(status = 0L)
