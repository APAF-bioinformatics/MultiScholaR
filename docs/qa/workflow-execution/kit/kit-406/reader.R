# KIT-406 reader of the counted outputs: rules A1, A2, A3, B1, B2, part C table, D1 and the one terminal outcome (T1 to T4), written BEFORE the
# counted run so no rule code is written after results exist. Base R only, on top of rules.R (sourced by the caller; its blocks are used unchanged).
# Input: the job folders (each with units.tsv, grp-counts.tsv, changed.tsv, thin.tsv, curve.tsv, checks.tsv). Nothing is re-run, nothing trimmed.
# k406_read(dirs, expect = c(a = 200, b = 100, c = 100, d = 100)) returns list(decision, terminal, tables); k406_write(res, out) writes the files.
# Rules are those of tickets/kit/KIT-406.md (Design, Yardstick, Terminal outcomes). Bootstrap seeds: kind 6, one per rule: 1 A1 thresholds,
# 2 A1 steps, 3 A1 within 0.02, 4 A2, 5 B1, 6 B2.

K406_TESTS <- c("default", "voom", "weighted", "rank")
k406_rd <- function(f) utils::read.delim(f, stringsAsFactors = FALSE, check.names = FALSE)

k406_load <- function(dirs) {
    dirs <- dirs[dir.exists(dirs)]
    get <- function(name) {
        l <- lapply(dirs, function(d) if (file.exists(file.path(d, name))) k406_rd(file.path(d, name)) else NULL)
        l <- l[!vapply(l, is.null, NA)]
        if (length(l)) do.call(rbind, l) else NULL
    }
    out <- list(units = get("units.tsv"), grp = get("grp-counts.tsv"), chg = get("changed.tsv"), curve = get("curve.tsv"), checks = get("checks.tsv"))
    if (!is.null(out$units)) out$units <- out$units[!duplicated(paste(out$units$part, out$units$unit, out$units$variant, out$units$test)), , drop = FALSE]
    out
}

#' I406-01: of the job folders (<root>/<run id>/k406-<job>) only the last run's folder per job is read (order of run_order, the dispatch's from_run).
#' A superseded folder that was itself a complete result (driver exit 0 and every check ok) stops the reading: two complete results for one job go back to the owner.
k406_select <- function(dirs, run_order = NULL) {
    job <- basename(dirs); run <- basename(dirname(dirs))
    if (is.null(run_order)) run_order <- unique(run)
    named <- startsWith(job, "k406-")
    if (!all(run[named] %in% run_order)) stop("KIT-406 reader: a job folder belongs to a run that is not in the list of runs: ", paste(setdiff(run[named], run_order), collapse = " "))
    job[!named] <- dirs[!named]
    ord <- ifelse(named, match(run, run_order), 1L)
    last <- vapply(seq_along(dirs), function(i) ord[i] == max(ord[job == job[i]]), NA)
    complete_result <- function(d) {
        ex <- file.path(d, "driver-exit.txt"); ck <- file.path(d, "checks.tsv")
        if (!file.exists(ex) || !file.exists(ck)) return(FALSE)
        grepl("^driver exit 0 ", readLines(ex, n = 1L, warn = FALSE)) && { x <- k406_rd(ck); nrow(x) > 0L && all(x$ok) }
    }
    sup <- data.frame(folder = dirs[!last], job = job[!last], run = run[!last], complete_result = vapply(dirs[!last], complete_result, NA, USE.NAMES = FALSE), stringsAsFactors = FALSE)
    if (any(sup$complete_result)) stop("KIT-406 reader: two complete results for job ", paste(unique(sup$job[sup$complete_result]), collapse = ", "), ": back to the owner")
    list(keep = dirs[last], superseded = sup)
}

#' The units and tests the counted run must hold: data.frame(part, unit, variant, test, set), set = the part's name for completeness.
k406_expected <- function(a = 200L, b = 100L, c = 100L, d = 100L) {
    mk <- function(part, unit, variant, tests) data.frame(part = part, unit = rep(unit, each = length(tests)), variant = variant, test = rep(tests, times = length(unit)), stringsAsFactors = FALSE)
    all4 <- K406_TESTS; no_rank <- setdiff(K406_TESTS, "rank")
    ex <- list(mk("A", sprintf("A-perm-%03d", seq_len(a)), "plain", all4))
    for (n in c(6L, 10L, 20L)) for (v in c("plain", "added")) ex[[length(ex) + 1L]] <- mk("B", sprintf("B-n%02d-draw-%03d", n, seq_len(b)), v, if (n >= 8L) all4 else no_rank)
    ex[[length(ex) + 1L]] <- mk("B", sprintf("A-perm-%03d", seq_len(min(b, a))), "added", all4)
    ex[[length(ex) + 1L]] <- mk("C", "C-n00-full-001", "plain", all4)
    for (n in c(3L, 6L, 10L, 20L)) ex[[length(ex) + 1L]] <- mk("C", sprintf("C-n%02d-draw-%03d", n, seq_len(c)), "plain", if (n >= 8L) all4 else no_rank)
    ex[[length(ex) + 1L]] <- mk("D", sprintf("D-split-%03d", seq_len(d)), "plain", all4)
    ex[[length(ex) + 1L]] <- mk("D", sprintf("D-n06-draw-%03d", seq_len(d)), "plain", no_rank)
    ex[[length(ex) + 1L]] <- mk("D", sprintf("D-n10-draw-%03d", seq_len(d)), "plain", all4)
    do.call(rbind, ex)
}

# --- helpers ---------------------------------------------------------------------------------------------------------------------------------
k406_drow <- function(rule, clause, outcome, est = NA_real_, lo = NA_real_, hi = NA_real_, thr = NA_real_, test = "", size = NA_integer_, note = "")
    data.frame(rule = rule, clause = clause, test = test, size = size, estimate = est, lo = lo, hi = hi, threshold = thr, outcome = outcome, note = note, stringsAsFactors = FALSE)
k406_finite <- function(...) all(is.finite(c(...)))
#' The bootstrap of rules.R; a resample that cannot be computed (a zero denominator) makes the reading "not decided", never an error.
k406_boot_safe <- function(n_units, stat, seed) tryCatch(k406_boot(n_units, stat, seed), error = function(e) list(est = tryCatch(stat(seq_len(n_units)), error = function(e2) NaN), lo = NA_real_, hi = NA_real_))
k406_read_outcome <- function(b, thr, side = "ge") if (k406_finite(b$est, b$lo, b$hi)) k406_outcome(b$est, b$lo, b$hi, thr, side) else "not decided"
k406_rule_seed <- function(id) k406_seed("bootstrap", 0L, id)

#' Per test: rejections and gene counts by group, units x groups, over the part A units that every wanted test has. isA = FALSE (outside the 16), TRUE or NULL (all).
k406_arrays <- function(grp, tests, set, isA = NULL, ok_units = NULL) {
    g <- grp[grp$part == "A" & grp$set == set & grp$test %in% tests, , drop = FALSE]
    if (!is.null(isA)) g <- g[g$isA == isA, , drop = FALSE]
    if (!is.null(ok_units)) g <- g[g$unit %in% ok_units, , drop = FALSE]
    have <- lapply(tests, function(t) unique(g$unit[g$test == t]))
    U <- sort(Reduce(intersect, have))
    out <- lapply(tests, function(t) {
        x <- g[g$test == t & g$unit %in% U, , drop = FALSE]
        x <- stats::aggregate(cbind(n_genes, rej05) ~ unit + group, x, sum)
        m <- function(col) { z <- tapply(x[[col]], list(factor(x$unit, U), factor(x$group)), sum); z[is.na(z)] <- 0; z }
        list(rej = m("rej05"), n = m("n_genes"))
    })
    stats::setNames(out, tests)
}

k406_read <- function(dirs, expect = c(a = 200, b = 100, c = 100, d = 100)) {
    L <- k406_load(dirs)
    u <- L$units; grp <- L$grp; chg <- L$chg; cur <- L$curve; chk <- L$checks
    if (is.null(u)) u <- data.frame(part = character(), unit = character(), variant = character(), test = character(), status = character(), n_bh_sig = integer(), n_calls = integer(), calls_unchanged = integer(), stringsAsFactors = FALSE)
    if (is.null(grp)) grp <- data.frame(part = character(), unit = character(), test = character(), set = character(), group = integer(), isA = logical(), n_genes = integer(), rej05 = integer(), stringsAsFactors = FALSE)
    if (is.null(chg)) chg <- data.frame(part = character(), unit = character(), test = character(), fc = numeric(), n_declared = integer(), n_in_filter = integer(), n_called = integer(), stringsAsFactors = FALSE)
    if (is.null(chk)) chk <- data.frame(check = character(), ok = logical(), detail = character(), stringsAsFactors = FALSE)
    nA <- as.integer(expect[["a"]]); nB <- as.integer(expect[["b"]]); nC <- as.integer(expect[["c"]]); nD <- as.integer(expect[["d"]])
    ex <- k406_expected(nA, nB, nC, nD)
    key <- function(x) paste(x$part, x$unit, x$variant, x$test)
    okkeys <- key(u[u$status == "ok", , drop = FALSE])
    ex$present <- key(ex) %in% okkeys
    comp <- stats::aggregate(present ~ part + test, ex, function(x) c(have = sum(x), expected = length(x)))
    comp <- data.frame(part = comp$part, test = comp$test, have = comp$present[, "have"], expected = comp$present[, "expected"], stringsAsFactors = FALSE)
    complete <- function(part, tests = K406_TESTS) { s <- comp[comp$part == part & comp$test %in% tests, ]; nrow(s) > 0L && all(s$have == s$expected) }
    errs <- u[u$status != "ok" & u$part %in% c("A", "B", "C", "D"), c("part", "unit", "variant", "test", "status"), drop = FALSE]

    # --- instrument checks of the check job -----------------------------------------------------------------------------------------------
    chk_ok <- function(prefix) { s <- chk[startsWith(chk$check, prefix), ]; nrow(s) > 0L && all(s$ok) }
    rep100_ok <- chk_ok("reproduction: the default test reproduces the stored counts of the first 100")
    curve_ok <- chk_ok("reproduction: the KIT-347 curve draws use") && chk_ok("reproduction: the default test reproduces the stored n_bh_sig") && chk_ok("reproduction: the full-size real-label count")
    other_failed <- chk$check[!chk$ok & !startsWith(chk$check, "reproduction:") & !startsWith(chk$check, "the job ran every unit")]
    budget_failed <- chk$check[!chk$ok & startsWith(chk$check, "the job ran every unit")]

    D <- list(); add <- function(x) D[[length(D) + 1L]] <<- x
    tabs <- list(completeness = comp, errors = errs)
    reads <- c(A1 = "not read", A2 = "not read", A3 = "not read", B1 = "not read", B2 = "not read", D1 = "not read")

    smoke_bad <- Filter(function(t) any(!chk$ok & startsWith(chk$check, paste0("smoke: ", t, " "))), setdiff(K406_TESTS, "default"))
    if (!rep100_ok && length(budget_failed)) {
        terminal <- data.frame(terminal = "T4", reason = "a job stopped at its ceiling before the 83-of-100 reproduction could be shown (a ceiling stop of the check job, not a failed reproduction): no rule read, back to the owner", stringsAsFactors = FALSE)
        add(k406_drow("T4", "ceiling stop before the reproduction of the first 100 permutations", "back to the owner"))
        return(list(decision = do.call(rbind, D), terminal = terminal, tables = tabs))
    }
    if (!rep100_ok) {
        terminal <- data.frame(terminal = "T3", reason = "the stored 83 of 100 (the default test on the first 100 permutations) is not shown reproduced: no part is read", stringsAsFactors = FALSE)
        add(k406_drow("T3", "reproduction of the first 100 permutations", "instrument failure"))
        return(list(decision = do.call(rbind, D), terminal = terminal, tables = tabs))
    }

    # --- part A ---------------------------------------------------------------------------------------------------------------------------------
    a_ok <- function(tests) complete("A", tests) && !any(tests %in% smoke_bad)
    A3_pass <- stats::setNames(rep(NA, 4L), K406_TESTS)
    ua <- u[u$part == "A" & u$variant == "plain" & u$status == "ok", ]
    for (t in K406_TESTS) {
        x <- ua[ua$test == t, ]
        if (!a_ok(t) || nrow(x) == 0L) { add(k406_drow("A3", "permutations with any gene at BH < 0.05", "not read", test = t, note = if (t %in% smoke_bad) "the test's smoke check failed" else "the test's rows are not all present and ok")); next }
        k <- sum(x$n_bh_sig > 0); n <- nrow(x); lim <- k406_limit(n); ci <- k406_binom_ci(k, n)
        A3_pass[[t]] <- k <= lim
        add(k406_drow("A3", sprintf("%d of %d permutations with a discovery, limit %d; exact interval of the rate %.4f to %.4f", k, n, lim, ci[1], ci[2]), if (k <= lim) "pass" else "fail", est = k, lo = ci[1], hi = ci[2], thr = lim, test = t))
    }
    if (all(!is.na(A3_pass))) reads[["A3"]] <- "read"

    if (a_ok(K406_TESTS)) {
        ar <- k406_arrays(grp, K406_TESTS, "share", isA = FALSE)
        nU <- nrow(ar$default$rej)
        rate <- function(x, ix, g) sum(x$rej[ix, g]) / sum(x$n[ix, g])
        gap <- function(ix, g) rate(ar$default, ix, g) - rate(ar$rank, ix, g)
        # A1: thresholds, increase across the five groups, the two alternatives within 0.02 of the rank test
        cl <- list()
        for (g in 3:5) {
            thr <- c(0.04, 0.09, 0.27)[g - 2L]
            b <- k406_boot_safe(nU, function(ix) gap(ix, g), k406_rule_seed(1L)); o <- k406_read_outcome(b, thr)
            cl[[length(cl) + 1L]] <- o; add(k406_drow("A1", sprintf("gap default - rank, group %d at least %.2f", g, thr), o, b$est, b$lo, b$hi, thr, size = g))
        }
        for (g in 1:4) {
            b <- k406_boot_safe(nU, function(ix) gap(ix, g + 1L) - gap(ix, g), k406_rule_seed(2L))
            o <- if (k406_finite(b$lo, b$hi)) k406_step_outcome(b$lo, b$hi) else "not decided"
            cl[[length(cl) + 1L]] <- o; add(k406_drow("A1", sprintf("step of the gap, group %d to %d, above 0", g, g + 1L), o, b$est, b$lo, b$hi, 0, size = g))
        }
        for (t in c("voom", "weighted")) for (g in 1:5) {
            b <- k406_boot_safe(nU, function(ix) rate(ar[[t]], ix, g) - rate(ar$rank, ix, g), k406_rule_seed(3L))
            o <- if (k406_finite(b$lo, b$hi)) k406_within_outcome(b$lo, b$hi, 0.02) else "not decided"
            cl[[length(cl) + 1L]] <- o; add(k406_drow("A1", sprintf("%s within 0.02 of the rank test, group %d", t, g), o, b$est, b$lo, b$hi, 0.02, test = t, size = g))
        }
        a1 <- k406_combine(unlist(cl)); add(k406_drow("A1", "all clauses", a1)); reads[["A1"]] <- "read"
        # A2: closure by voom and the weighted fit, share of the excess above 0.03; the readability floor applies to the closure only
        all_ix <- seq_len(nU)
        S <- which(vapply(1:5, function(g) gap(all_ix, g), 0) >= 0.005)
        add(k406_drow("A2", "gap of the lowest group (reported, no rule)", "reported", est = gap(all_ix, 1L), size = 1L))
        cl2 <- list()
        for (t in c("voom", "weighted")) {
            clos <- function(ix) { dr <- vapply(S, function(g) sum(ar$default$rej[ix, g]) - sum(ar[[t]]$rej[ix, g]), 0); ex_ <- vapply(S, function(g) sum(ar$default$rej[ix, g]) - sum(ar$rank$rej[ix, g]), 0); sum(dr) / sum(ex_) }
            b <- if (length(S)) k406_boot_safe(nU, clos, k406_rule_seed(4L)) else list(est = NaN, lo = NA_real_, hi = NA_real_)
            o <- k406_read_outcome(b, 0.5); cl2[[length(cl2) + 1L]] <- o
            add(k406_drow("A2", sprintf("closure of the gap by %s at least half (groups entering: %s)", t, paste(S, collapse = ",")), o, b$est, b$lo, b$hi, 0.5, test = t))
        }
        share75 <- function(ix) { e <- vapply(1:5, function(g) sum(ar$default$rej[ix, g]) - sum(ar$rank$rej[ix, g]), 0); sum(e[2:5]) / sum(e) }
        b <- k406_boot_safe(nU, share75, k406_rule_seed(4L)); o <- k406_read_outcome(b, 0.75); cl2[[length(cl2) + 1L]] <- o
        add(k406_drow("A2", "at least 75% of the excess in genes with a share above 0.03 (all five groups)", o, b$est, b$lo, b$hi, 0.75))
        a2 <- k406_combine(unlist(cl2)); add(k406_drow("A2", "all clauses", a2)); reads[["A2"]] <- "read"
    } else {
        add(k406_drow("A1", "all clauses", "not read", note = "part A is not complete for all four tests"))
        add(k406_drow("A2", "all clauses", "not read", note = "part A is not complete for all four tests"))
    }

    # --- B2 (needs part A at the lowest expression decile) ------------------------------------------------------------------------------------------
    b2_met <- FALSE
    if (a_ok(c("weighted", "rank")) && !is.na(A3_pass[["weighted"]])) {
        ad <- k406_arrays(grp, c("weighted", "rank"), "decile", isA = NULL)
        nU2 <- nrow(ad$weighted$rej)
        dr <- function(x, ix) sum(x$rej[ix, 1L]) / sum(x$n[ix, 1L])
        b <- k406_boot_safe(nU2, function(ix) dr(ad$weighted, ix) - 1.25 * dr(ad$rank, ix), k406_rule_seed(6L))
        o_ratio <- k406_read_outcome(b, 0, "le")
        o_lim <- if (A3_pass[["weighted"]]) "met" else "not met"
        add(k406_drow("B2", "the weighted fit is within the A3 limit", o_lim, test = "weighted"))
        add(k406_drow("B2", sprintf("lowest-decile rate: weighted %.4f, rank %.4f; difference to 1.25 x the rank rate at most 0", dr(ad$weighted, seq_len(nU2)), dr(ad$rank, seq_len(nU2))), o_ratio, b$est, b$lo, b$hi, 0, test = "weighted"))
        b2 <- k406_combine(c(o_lim, o_ratio)); add(k406_drow("B2", "all clauses (only met admits the weighted fit)", b2)); b2_met <- identical(b2, "met"); reads[["B2"]] <- "read"
    } else add(k406_drow("B2", "all clauses", "not read", note = "part A is not complete for the weighted fit and the rank test"))

    # --- part B: B1 -----------------------------------------------------------------------------------------------------------------------------------
    sizes <- c(6L, 10L, 20L, 50L)
    unit_ids <- function(n) if (n == 50L) sprintf("A-perm-%03d", seq_len(min(nB, nA))) else sprintf("B-n%02d-draw-%03d", n, seq_len(nB))
    plain_u <- function(n) if (n == 50L) u[u$part == "A" & u$variant == "plain" & u$status == "ok", ] else u[u$part == "B" & u$variant == "plain" & u$status == "ok", ]
    added_u <- u[u$part == "B" & u$variant == "added" & u$status == "ok", ]
    Btab <- list(); b1_ready <- TRUE; boundary <- NA_integer_; presel <- stats::setNames(rep(NA_character_, length(sizes)), sizes)
    cand_for <- function(n) c("default", "voom", if (n >= 8L) "rank", if (b2_met) "weighted")
    for (n in sizes) {
        ids <- unit_ids(n); cands <- cand_for(n)
        have_all <- !any(cands %in% smoke_bad) && all(vapply(cands, function(t) all(paste(ids) %in% plain_u(n)$unit[plain_u(n)$test == t]) && all(ids %in% added_u$unit[added_u$test == t]), NA))
        if (!have_all) { b1_ready <- FALSE; add(k406_drow("B1", sprintf("size %d", n), "not read", size = n, note = "units or tests missing, or a test's smoke check failed")); next }
        if (!b2_met) add(k406_drow("B1", sprintf("size %d: the weighted fit is left out of the candidates (B2 is not met or not read)", n), "reported", size = n))
        pu <- plain_u(n)
        disc <- lapply(stats::setNames(cands, cands), function(t) { x <- pu[pu$test == t & pu$unit %in% ids, ]; as.integer(x$n_bh_sig[match(ids, x$unit)] > 0) })
        k <- vapply(disc, sum, 0L); lim <- k406_limit(length(ids))
        diffv <- disc$default - disc$voom
        bb <- k406_boot_safe(length(ids), function(ix) sum(diffv[ix]), k406_rule_seed(5L))
        det <- vapply(cands, function(t) { x <- chg[chg$part == "B" & chg$test == t & chg$unit %in% ids & chg$fc == 1.5, ]; sum(x$n_called) / sum(x$n_declared) }, 0)
        unch_x <- lapply(cands, function(t) added_u[added_u$test == t & added_u$unit %in% ids & added_u$n_calls > 0, ])
        unch <- vapply(unch_x, function(x) if (nrow(x)) mean(x$calls_unchanged / x$n_calls) else NA_real_, 0)
        unch_n <- vapply(unch_x, nrow, 0L)
        Btab[[length(Btab) + 1L]] <- data.frame(size = n, test = cands, units = length(ids), draws_with_discovery = as.integer(k), passing = k <= lim, limit = lim, detection_1.5 = det, share_calls_unchanged = unch, units_averaged_for_share = unch_n, stringsAsFactors = FALSE)
        add(k406_drow("B1", sprintf("default minus limma-voom draws with a discovery (%d vs %d); bootstrap interval printed, does not decide", k[["default"]], k[["voom"]]), "reported", bb$est, bb$lo, bb$hi, 5, size = n))
        presel[[as.character(n)]] <- if (isTRUE(bb$est >= 5)) "triggered" else "default"
        if (is.na(boundary) && isTRUE(bb$est >= 5)) boundary <- n
    }
    if (b1_ready && length(Btab)) {
        Bt <- do.call(rbind, Btab)
        for (n in sizes) {
            if (is.na(boundary) || n < boundary) { pick <- "default"; why <- "the default test stays pre-selected" } else {
                s <- Bt[Bt$size == n & Bt$passing, ]
                dd <- Bt$detection_1.5[Bt$size == n & Bt$test == "default"]
                if (!nrow(s)) { pick <- "back to the owner"; why <- "no test passes (at most the limit of draws with a discovery)" } else {
                    tied <- s$test[abs(s$detection_1.5 - max(s$detection_1.5)) <= 1e-12]
                    best <- s[s$test == (if ("default" %in% tied) "default" else tied[1L]), ]
                    if (!("default" %in% tied) && length(tied) > 1L) { pick <- "not decided"; why <- sprintf("tie at 1.5-fold detection %.3f among other tests only (%s), the default is not among them: back to the owner", best$detection_1.5, paste(tied, collapse = ", ")) }
                    else if (isTRUE(best$detection_1.5 >= 0.9 * dd)) { pick <- best$test; why <- sprintf("the passing test with the highest detection at 1.5-fold (%.3f; default %.3f)", best$detection_1.5, dd) } else {
                        pick <- "back to the owner"; why <- sprintf("the best passing test's detection %.3f is under 90%% of the default's %.3f", best$detection_1.5, dd) }
                }
            }
            add(k406_drow("B1", sprintf("pre-selected test at %d per group (point reading; no error rate is claimed; at 6, 10, 20 the limit is a decision threshold)", n), pick, size = n, note = why))
        }
        add(k406_drow("B1", "boundary size for KIT-407's notice", if (is.na(boundary)) "20 kept (B1 changes nothing)" else as.character(boundary), size = if (is.na(boundary)) 20L else boundary))
        tabs$B <- Bt; reads[["B1"]] <- "read"
    } else add(k406_drow("B1", "all sizes", "not read", note = "part B is not complete"))

    # --- part C: printed side by side, released only by a test that passes A3 ----------------------------------------------------------------------------
    c_exp <- ex[ex$part == "C", ]
    c_complete <- complete("C") && curve_ok && !is.null(cur) && nrow(cur) >= 1L + 4L * nC
    released <- stats::setNames(!is.na(A3_pass) & A3_pass & !(K406_TESTS %in% smoke_bad), K406_TESTS)
    if (!is.null(cur)) {
        ct <- cur; for (t in K406_TESTS) ct[[paste0("held_", t)]] <- !released[[t]]
        tabs$C <- ct
    }
    add(k406_drow("C", "calls per test, in common, default only and flagged; rows of a test that does not pass A3 are held", if (c_complete) "printed" else "not read",
        note = paste("released tests:", paste(names(released)[released], collapse = ","), "| held:", paste(names(released)[!released], collapse = ","))))

    # --- part D ----------------------------------------------------------------------------------------------------------------------------------------
    ud <- u[u$part == "D" & u$status == "ok", ]
    cls <- function(id) ifelse(startsWith(id, "D-split"), "split21", ifelse(startsWith(id, "D-n06"), "draw6", "draw10"))
    if (nrow(ud)) {
        ud$cls <- cls(ud$unit); ud$one <- 1L; ud$disc <- as.integer(ud$n_bh_sig > 0)
        dc <- stats::aggregate(cbind(one, disc) ~ cls + test, ud, sum); names(dc) <- c("cls", "test", "units", "discoveries")
        tabs$D_counts <- dc
        g <- grp[grp$part == "D" & grp$set == "share", ]
        if (nrow(g)) { g$cls <- cls(g$unit); gs <- stats::aggregate(cbind(n_genes, rej05) ~ cls + test + group, g, sum); gs$rate_p05 <- gs$rej05 / gs$n_genes; tabs$D_share <- gs }
    }
    d1_ids <- sprintf("D-split-%03d", seq_len(nD))
    x <- ud[ud$test == "default" & ud$unit %in% d1_ids, ]
    if (nD > 0L && length(unique(x$unit)) == nD) {
        k <- sum(x$n_bh_sig > 0); n <- nrow(x); lim <- k406_limit(n); ci <- k406_binom_ci(k, n)
        add(k406_drow("D1", sprintf("%d of %d splits with a discovery at 21 per group, limit %d; exact interval %.4f to %.4f; a failure is read from the share table", k, n, lim, ci[1], ci[2]), if (k <= lim) "pass" else "fail", est = k, lo = ci[1], hi = ci[2], thr = lim, test = "default"))
        reads[["D1"]] <- "read"
    } else add(k406_drow("D1", "splits at 21 per group", "not read", test = "default", note = "the default test's rows of the D-split units are not all present and ok"))

    # --- the one terminal outcome (T3 handled above) -----------------------------------------------------------------------------------------------------
    n_read <- sum(reads == "read")
    reasons <- character()
    if (any(reads != "read")) reasons <- c(reasons, paste("not read:", paste(names(reads)[reads != "read"], collapse = ", ")))
    if (!c_complete) reasons <- c(reasons, "part C is not complete or its curve or full-size reproduction failed (part C only)")
    if (length(budget_failed)) reasons <- c(reasons, paste("a job stopped at its ceiling:", length(budget_failed)))
    if (length(other_failed)) reasons <- c(reasons, paste("failed instrument checks:", paste(other_failed, collapse = " | ")))
    if (nrow(errs)) reasons <- c(reasons, paste(nrow(errs), "error rows"))
    terminal <- if (n_read == 0L && length(budget_failed) > 0L) data.frame(terminal = "T4", reason = paste("a job stopped at its ceiling and no rule could be read:", length(budget_failed), "ceiling stop(s)"), stringsAsFactors = FALSE)
        else if (n_read == 0L) data.frame(terminal = "none", reason = "none: no rule read, instrument failure, back to the owner", stringsAsFactors = FALSE)
        else if (length(reasons)) data.frame(terminal = "T2", reason = paste("partly run:", paste(reasons, collapse = "; ")), stringsAsFactors = FALSE)
        else data.frame(terminal = "T1", reason = "every rule of A, B and D1 is read; part C is printed", stringsAsFactors = FALSE)
    list(decision = do.call(rbind, D), terminal = terminal, tables = tabs)
}

k406_write <- function(res, out) {
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    w <- function(x, f) utils::write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    w(res$decision, "decision.tsv"); w(res$terminal, "terminal.tsv")
    for (nm in names(res$tables)) w(res$tables[[nm]], paste0("table-", nm, ".tsv"))
    invisible(out)
}
