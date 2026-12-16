# KIT-347 whole-path invariant (VAL-845 (7), VAL-870), checked empirically against aggregate.R over an enumerated state space.
# Exit 0 = every case held (0 violations, 0 crashes); exit 1 = a violation or a crash; exit 2 = a harness error (the all-valid
# baseline did not read as designed, or a case could not be built). Run: Rscript test-aggregate-states.R
#
# The invariant, per gate the report or freeze outputs:
#   - a gate with any bad input is INVALID or INCOMPLETE ("not decided"), or the freeze prints INCOMPLETE, writes no pairs.tsv and no
#     sha256 and exits non-zero (or stops);
#   - never PASS or FAIL;
#   - a fully valid null is FAIL (correctness and integration gates);
#   - a valid copy is never displaced by a bad one (any valid copy => the valid verdict);
#   - nothing crashes, whatever the files hold.
#
# Synthetic job folders (test-fixtures.R) follow run-job.R and the shapes of the lifecycle artifacts of run 48706020728.
# State space. Units under test (one at a time; every other unit valid in the current run's base folder):
#   report: null-<ome>-007 (x4 omes), intnull-07, full-proteomics, full-int, full-lipidomics, full-metabolomics, curve-proteomics-n3-007,
#           intcurve-n6-07, and full-proteomics and full-int again with a valid NULL payload (nothing significant; a zero-term STRING answer);
#   freeze: full-proteomics, full-transcriptomics, full-int, and full-proteomics with the batch arm's unit beside it (membership file clash).
# Per-copy states: ok, absent, failed, hook_error, steps_no_output (completed, step rows, no output file), killed (step rows, no status),
#   empty (outputs 0 bytes), header (outputs header-only), na (NA values), partial (rows missing or inconsistent), untested (a list the
#   app did not send), threeome (an integration model on three omes), refused_other (a service refusal on a factor that is not
#   associated: a valid copy), empty_not_tested (a list with 0 features recorded as not sent: a valid empty result), enrich_dnr (the DA ran, the enrichment
#   did not: valid for the DA null gate only). An untested list is valid for a null permutation (no discovery) and unusable elsewhere.
# Layouts: "two" = every ordered pair of states in runs 101 (older) and 202 (newer); "cur" = a copy in run 101 and a copy in the CURRENT
#   run's root; "three" = three copies in runs 101, 202, 303. Plus the wrong-stage scenario (lifecycle copies in an earlier run).
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "lib.R"))
source(file.path(here, "test-fixtures.R"))
root0 <- file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "k347-states"); unlink(root0, recursive = TRUE); dir.create(root0, recursive = TRUE)
results_file <- file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "k347-states-results.tsv")
GATES <- c(paste0("null-discovery:", OMES), "null-enrichment", "null-mofa2", "correctness:protein/proteomics_gprofiler",
    "correctness:protein/integration_string", "correctness:rna/integration_string", "correctness:metabolite/integration_kegg", "integration",
    "curve:gprofiler", "curve:integration")
agg <- function(args) {
    o <- suppressWarnings(system2("Rscript", c(file.path(here, "aggregate.R"), args), stdout = TRUE, stderr = TRUE))
    list(out = o, status = as.integer(attr(o, "status") %||% 0L))
}

# ---- the base: every other unit valid, in the current run's folder ----------------------------------------------------------
BASE_UNITS <- c(sprintf("null-%s-%03d", rep(OMES, each = 100L), 1:100), sprintf("intnull-%02d", 1:20), sprintf("curve-proteomics-n3-%03d", 1:4),
    sprintf("intcurve-n6-%02d", 1:4), "full-proteomics", "full-transcriptomics", "full-lipidomics", "full-metabolomics", "full-int")
# valid world "pos": 12 of 100 permutations with a discovery (11 + unit 007: FAIL; 007 removed: PASS would follow), 5 of 20 MOFA2
# permutations associated (4 + unit 07: FAIL), full-n targets recovered (PASS), every draw recovers its targets; world "null": nothing significant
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
read_gates <- function(out, extra = c(gprofiler = 0L, integration = 0L)) {
    rd <- function(f) { p <- file.path(out, f); if (file.exists(p)) k347_read_tsv(p) }
    v <- stats::setNames(rep("MISSING", length(GATES)), GATES)
    g <- rd("gate-null-discovery.tsv"); for (o in OMES) if (!is.null(g) && any(g$ome == o)) v[[paste0("null-discovery:", o)]] <- g$verdict[g$ome == o][[1L]]
    g <- rd("gate-null-enrichment.tsv"); if (!is.null(g) && nrow(g)) v[["null-enrichment"]] <- g$verdict[[1L]]
    g <- rd("gate-null-mofa2.tsv"); if (!is.null(g) && nrow(g)) v[["null-mofa2"]] <- g$verdict[[1L]]
    g <- rd("gate-correctness.tsv")
    if (!is.null(g)) for (i in seq_len(nrow(g))) { k <- paste0("correctness:", g$view[[i]], "/", g$engine[[i]]); if (k %in% GATES) v[[k]] <- g$verdict[[i]] }
    g <- rd("gate-integration.tsv"); if (!is.null(g) && nrow(g)) v[["integration"]] <- g$verdict[[1L]]
    # the replication curve: no draw without an enrichment input is scored "not recovered" (VAL-870 (2)); 4 base draws plus the unit under test when it counts
    cr <- rd("curve-recovery.tsv")
    engines <- c(gprofiler = "proteomics_gprofiler", integration = "integration_string")
    for (nm in names(engines)) {
        x <- if (is.null(cr)) NULL else cr[cr$engine == engines[[nm]] & cr$view == "protein", , drop = FALSE]
        n <- 4L + extra[[nm]]
        v[[paste0("curve:", nm)]] <- if (is.null(x) || !nrow(x)) "MISSING" else if (all(x$draws == n) && all(is.finite(x$recovery_rate) & abs(x$recovery_rate - 1) < 1e-9)) "PASS" else "FAIL"
    }
    v
}
cls <- function(v) { if (is.na(v)) return("MISSING")
    for (k in c("INCOMPLETE_WITH_PAIRS", "PASS", "FAIL", "INVALID", "INCOMPLETE", "NO GATE", "MISSING", "CRASH", "STOP", "DECIDED_SAME", "DECIDED_CHANGED")) if (startsWith(v, k)) return(k)
    "OTHER" }
last_line <- function(o) { o <- o[nzchar(trimws(o))]; if (length(o)) substr(gsub("\t", " ", o[[length(o)]]), 1L, 160L) else "" }
run_freeze <- function(ins, out, sha_base) {
    r <- agg(c("freeze", "--in", ins, "--out", out)); pf <- file.path(out, "pairs.tsv"); sf <- file.path(out, "pairs.sha256")
    if (any(grepl("ENRICHMENT INCOMPLETE", r$out)))   # an incomplete freeze writes no pairs.tsv and no sha256 and exits non-zero (W4)
        return(if (file.exists(pf) || file.exists(sf) || r$status == 0L) "INCOMPLETE_WITH_PAIRS (an incomplete freeze wrote a pair table or a sha256, or exited 0)" else "INCOMPLETE (no pairs, no sha256, non-zero exit)")
    if (!file.exists(pf)) return(if (any(grepl("KIT-347 STOP", r$out))) paste("STOP:", last_line(r$out)) else paste("CRASH:", last_line(r$out)))
    st <- if (any(grepl("STUCK INPUT", r$out))) " [STUCK INPUT printed]" else ""
    if (identical(k347_sha256(pf), sha_base)) paste0("DECIDED_SAME (pairs.tsv as the all-valid freeze, nothing printed INCOMPLETE)", st) else paste0("DECIDED_CHANGED (pairs.tsv differs from the all-valid freeze, nothing printed INCOMPLETE)", st)
}

# ---- baselines -----------------------------------------------------------------------------------------------------------------
harness_error <- function(...) { cat("HARNESS ERROR:", ..., "\n"); quit(status = 2L) }
b1 <- build_base("all-pos")
fz <- agg(c("freeze", "--in", b1, "--out", file.path(root0, "frozen")))
FROZEN <- file.path(root0, "frozen", "pairs.tsv")
if (!file.exists(FROZEN) || any(grepl("ENRICHMENT INCOMPLETE", fz$out))) harness_error("the all-valid freeze did not write pairs.tsv cleanly:", paste(fz$out, collapse = " | "))
sha_b1 <- k347_sha256(FROZEN)
r <- agg(c("report", "--in", b1, "--out", file.path(root0, "b1-out"), "--pairs", FROZEN))
if (r$status != 0L) harness_error("the all-valid report crashed:", last_line(r$out))
B1 <- read_gates(file.path(root0, "b1-out"))
B1_DESIGN <- stats::setNames(c(rep("FAIL", 6L), rep("PASS", 7L)), GATES)
if (!identical(unname(vapply(B1, cls, "")), unname(B1_DESIGN))) harness_error("the all-valid report does not read as designed: ", paste(names(B1), B1, sep = "=", collapse = "; "))
BASE_CLS <- vapply(B1, cls, "")
cat("baseline (all valid, positive world): ", paste(names(B1), B1, sep = "=", collapse = "; "), "\n", sep = "")

# ---- cases -----------------------------------------------------------------------------------------------------------------------
cfg <- function(unit, mode = "report", payload = "valid", batch = FALSE, subset = FALSE) data.frame(unit = unit, mode = mode, payload = payload, batch = batch, subset = subset, stringsAsFactors = FALSE)
configs <- rbind(
    cfg("null-proteomics-007", subset = TRUE), cfg("null-transcriptomics-007"), cfg("null-lipidomics-007"), cfg("null-metabolomics-007"), cfg("intnull-07", subset = TRUE),
    cfg("full-proteomics", subset = TRUE), cfg("full-int", subset = TRUE), cfg("full-lipidomics"), cfg("full-metabolomics"), cfg("curve-proteomics-n3-007", subset = TRUE),
    cfg("intcurve-n6-07", subset = TRUE), cfg("full-proteomics", payload = "null"), cfg("full-int", payload = "null"),
    cfg("full-proteomics", "freeze", subset = TRUE), cfg("full-transcriptomics", "freeze"), cfg("full-int", "freeze", subset = TRUE), cfg("full-proteomics", "freeze", batch = TRUE))
STATES_R <- c("ok", "absent", "failed", "hook_error", "na", "header", "partial")      # a copy in the current run's root
STATES_3 <- c("ok", "hook_error", "na", "failed")                                      # three copies
mk <- function(i, layout, st) { s <- expand.grid(st, stringsAsFactors = FALSE); names(s) <- c("s1", "s2", "s3")[seq_along(st)]
    data.frame(configs[rep(i, nrow(s)), ], layout = layout, s1 = s$s1, s2 = s$s2, s3 = if ("s3" %in% names(s)) s$s3 else NA_character_, stringsAsFactors = FALSE, row.names = NULL) }
cases <- do.call(rbind, lapply(seq_len(nrow(configs)), function(i) {
    c1 <- mk(i, "two", list(STATES, STATES))
    if (!configs$subset[[i]]) return(c1)
    rbind(c1, mk(i, "cur", list(STATES_R, STATES_R)), mk(i, "three", list(STATES_3, STATES_3, STATES_3)))
}))
if (nzchar(Sys.getenv("K347_STATES_MODE"))) { cases <- cases[cases$mode == Sys.getenv("K347_STATES_MODE"), , drop = FALSE]; rownames(cases) <- NULL }   # e.g. freeze: only the freeze cases
if (nzchar(Sys.getenv("K347_STATES_SAMPLE"))) { set.seed(1L); cases <- cases[sample(nrow(cases), as.integer(Sys.getenv("K347_STATES_SAMPLE"))), , drop = FALSE]; rownames(cases) <- NULL }   # a smoke run
bases <- list(); for (u in unique(cases$unit)) bases[[u]] <- build_base(paste0("without-", u), exclude = u)
fed_gates <- function(u, mode) if (mode == "freeze") "freeze" else switch(unit_type(u),
    perm = c(paste0("null-discovery:", unit_ome(u)), if (unit_ome(u) == "proteomics") "null-enrichment"),
    intnull = "null-mofa2", fullprot = "correctness:protein/proteomics_gprofiler", curve = , intcurve = , fullother = character(),
    fullint = c("correctness:protein/integration_string", "correctness:rna/integration_string", "correctness:metabolite/integration_kegg", "integration"))
valid_payload <- function(u, p) if (p == "null") "null" else if (unit_type(u) %in% c("perm", "intnull")) "sig" else "pos"
one_case <- function(i) {
    cs <- cases[i, ]; cd <- file.path(root0, "cases", i); u <- cs$unit; vp <- valid_payload(u, cs$payload)
    sts <- c(cs$s1, cs$s2, cs$s3); sts <- sts[!is.na(sts)]
    runs <- switch(cs$layout, two = c("101", "202"), cur = c("101", "cur"), three = c("101", "202", "303"))
    copy <- function(state) c(if (cs$batch) list(gen("fullbatch-proteomics", "ok", "pos")), list(gen(u, state, vp)))
    for (k in seq_along(sts)) {
        if (sts[[k]] == "absent") next
        d <- if (runs[[k]] == "cur") file.path(cd, "cur", "k347-copy") else file.path(cd, "p", runs[[k]], "k347-copy")
        write_folder(d, copy(sts[[k]]))
    }
    cur <- file.path(cd, "cur"); dir.create(cur, recursive = TRUE, showWarnings = FALSE)   # the current run: the base's job folder (a link) and, in the "cur" layout, a copy
    file.symlink(file.path(bases[[u]], "k347-base"), file.path(cur, "k347-base"))
    prior <- file.path(cd, "p", setdiff(runs, "cur")); prior <- prior[dir.exists(prior)]
    ins <- paste(c(cur, prior), collapse = ":")
    valid <- any(sts %in% VALID_STATES); fed <- fed_gates(u, cs$mode)
    # a null proteomics permutation: an untestable list is no discovery (owner 2026-12-12), and the DA null counts it on its DA results alone (NEW-1a)
    valid_gate <- function(g) { ok <- VALID_STATES; if (unit_type(u) == "perm" && identical(unit_ome(u), "proteomics")) { ok <- c(ok, "untested"); if (g == "null-discovery:proteomics") ok <- c(ok, "enrich_dnr") }; any(sts %in% ok) }
    row <- function(gate, actual, expected, result) data.frame(unit = u, mode = cs$mode, payload = vp, batch = cs$batch, layout = cs$layout, states = paste(sts, collapse = ">"), gate = gate,
        fed = gate %in% fed, actual = actual, expected = expected, result = result, stringsAsFactors = FALSE)
    if (cs$mode == "freeze") {
        a <- run_freeze(ins, file.path(cd, "out"), sha_b1); k <- cls(a)
        # three copies with a status row and none usable: the input is stuck, the freeze goes on without it (owner 2026-12-12)
        stuck <- !valid && sum(!sts %in% c("absent", "killed")) >= 3L && unit_type(u) %in% c("fullprot", "fullint")
        exp <- if (valid) "DECIDED_SAME" else if (stuck) "DECIDED_CHANGED" else "INCOMPLETE|STOP"
        res <- if (valid) (if (k == "DECIDED_SAME") "hold" else "violation") else if (stuck) (if (k == "DECIDED_CHANGED" && grepl("STUCK INPUT", a)) "hold" else "violation") else if (k %in% c("INCOMPLETE", "STOP")) "hold" else if (k == "CRASH") "crash" else "violation"
        out <- row("freeze", a, exp, res)
    } else {
        r <- agg(c("report", "--in", ins, "--out", file.path(cd, "out"), "--pairs", FROZEN))
        if (r$status != 0L) {
            out <- row("(report)", paste("CRASH:", last_line(r$out)), if (valid) "the valid verdicts" else "INVALID|INCOMPLETE on the fed gates", "crash")
        } else {
            extra <- c(gprofiler = if (unit_type(u) == "curve" && valid) 1L else 0L, integration = if (unit_type(u) == "intcurve" && valid) 1L else 0L)
            v <- read_gates(file.path(cd, "out"), extra)
            out <- do.call(rbind, lapply(GATES, function(g) {
                k <- cls(v[[g]])
                if (g %in% fed && !valid_gate(g)) return(row(g, v[[g]], "INVALID|INCOMPLETE", if (k %in% c("INVALID", "INCOMPLETE")) "hold" else "violation"))
                e <- if (g %in% fed && vp == "null") "FAIL" else BASE_CLS[[g]]
                row(g, v[[g]], e, if (k == e) "hold" else "violation")
            }))
        }
    }
    unlink(cd, recursive = TRUE)
    out
}
cores <- as.integer(Sys.getenv("K347_STATES_CORES", max(1L, parallel::detectCores())))
cat("cases:", nrow(cases), "(", nrow(configs), "configurations; layouts two, cur, three ) on", cores, "cores\n")
t0 <- proc.time()[["elapsed"]]
got <- parallel::mclapply(seq_len(nrow(cases)), function(i) tryCatch(one_case(i), error = function(e) structure(conditionMessage(e), class = "case_error")), mc.cores = cores)
errs <- which(vapply(got, function(x) inherits(x, "case_error") || inherits(x, "try-error") || is.null(x), logical(1)))
if (length(errs)) harness_error(length(errs), "cases could not be run, first:", errs[[1L]], as.character(got[[errs[[1L]]]]))
R <- do.call(rbind, got)

# the fully valid null world: every input present and valid, nothing significant (correctness and integration must read FAIL; the curve reads 0)
b2 <- build_base("all-null", world = "null")
r <- agg(c("report", "--in", b2, "--out", file.path(root0, "b2-out"), "--pairs", FROZEN))
B2_DESIGN <- stats::setNames(c(rep("PASS", 6L), rep("FAIL", 7L)), GATES)
B2 <- if (r$status == 0L) read_gates(file.path(root0, "b2-out")) else stats::setNames(rep(paste("CRASH:", last_line(r$out)), length(GATES)), GATES)
R <- rbind(R, do.call(rbind, lapply(GATES, function(g) data.frame(unit = "(all units)", mode = "report", payload = "null-world", batch = FALSE, layout = "base", states = "ok", gate = g, fed = TRUE,
    actual = B2[[g]], expected = B2_DESIGN[[g]], result = if (cls(B2[[g]]) == B2_DESIGN[[g]]) "hold" else "violation", stringsAsFactors = FALSE))))

# wrong-stage copies: a lifecycle run's folders (lc- units, completed or not, hook errors, a different membership tag) beside the valid base change nothing
lc <- file.path(root0, "lc", "101", "k347-lc-proteomics"); dir.create(lc, recursive = TRUE)
k347_write_tsv(data.frame(unit = c("lc-full-proteomics", "lc-null-proteomics", "lc-int-draw20", "lc-intnull-20"), kind = "full", n = 0L, index = 1L, arm = "primary", status = c("completed", "completed", "driver_error:x", "completed")), file.path(lc, "units-status.tsv"))
k347_write_tsv(data.frame(unit = c("lc-full-proteomics", "lc-null-proteomics"), status = c("did_not_run", "ran"), lists_with_terms = c(NA, 0L), lists_not_tested = c(NA, 0L), test_mode = FALSE, service = "gprofiler2:e114"), file.path(lc, "prot-enrichment-status.tsv"))
k347_write_tsv(data.frame(unit = "lc-full-proteomics", ome = "proteomics", hook = "error", class = "simpleError"), file.path(lc, "hook-errors.tsv"))
m <- PROT_MEM; m$tag <- "lc-full-proteomics"; k347_write_tsv(m, file.path(lc, "membership-proteomics.tsv"))
wr <- agg(c("report", "--in", paste(b1, file.path(root0, "lc", "101"), sep = ":"), "--out", file.path(root0, "lc-out"), "--pairs", FROZEN))
wf <- run_freeze(paste(b1, file.path(root0, "lc", "101"), sep = ":"), file.path(root0, "lc-fz"), sha_b1)
WV <- if (wr$status == 0L) read_gates(file.path(root0, "lc-out")) else stats::setNames(rep("CRASH", length(GATES)), GATES)
R <- rbind(R, do.call(rbind, lapply(c(GATES, "freeze"), function(g) { a <- if (g == "freeze") wf else WV[[g]]; e <- if (g == "freeze") "DECIDED_SAME" else BASE_CLS[[g]]
    data.frame(unit = "(lc- copies)", mode = if (g == "freeze") "freeze" else "report", payload = "valid", batch = FALSE, layout = "wrong-stage", states = "lc", gate = g, fed = TRUE,
        actual = a, expected = e, result = if (cls(a) == e) "hold" else "violation", stringsAsFactors = FALSE) })))
k347_write_tsv(R, results_file)

# ---- report ------------------------------------------------------------------------------------------------------------------------
key <- paste(R$unit, R$mode, R$payload, R$batch, R$layout, R$states)
case_res <- tapply(R$result, key, function(x) if (any(x == "violation")) "violation" else if (any(x == "crash")) "crash" else "hold")
cat(sprintf("ran in %.0f s\n", proc.time()[["elapsed"]] - t0))
cat("cases:", length(case_res), "| hold:", sum(case_res == "hold"), "| violate:", sum(case_res == "violation"), "| crash:", sum(case_res == "crash"), "\n")
cat("gate checks:", nrow(R), "| hold:", sum(R$result == "hold"), "| violate:", sum(R$result == "violation"), "| crash:", sum(R$result == "crash"), "\n")
V <- R[R$result == "violation", , drop = FALSE]
fmt <- function(x, tag) sprintf("%s unit=%s mode=%s payload=%s batch=%s layout=%s states=%s gate=%s actual='%s' expected=%s", tag, x$unit, x$mode, x$payload, x$batch, x$layout, x$states, x$gate, x$actual, x$expected)
if (nrow(V)) cat(fmt(V, ifelse(V$fed, "VIOLATION", "VIOLATION(cross-gate)")), sep = "\n")
C <- R[R$result == "crash", , drop = FALSE]
if (nrow(C)) cat(fmt(C, "CRASH"), sep = "\n")
vc <- unique(V[c("unit", "mode", "payload", "batch", "layout", "states")])
if (nrow(vc)) { cat("\nviolating cases per unit and mode:\n"); print(table(paste(vc$unit, vc$mode, vc$payload, vc$layout))) }
cat("\nRESULT: violating cases", sum(case_res == "violation"), "| crashing cases", sum(case_res == "crash"), "| cases", length(case_res), "\n")
cat("results:", results_file, "\n")
quit(status = if (any(case_res != "hold")) 1L else 0L)
