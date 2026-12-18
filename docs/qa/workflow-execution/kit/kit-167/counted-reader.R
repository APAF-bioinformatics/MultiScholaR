# KIT-167 counted reader (K167D-06): the one pinned procedure that turns the nine counted invocations' published
# tables into the D1 verdicts. Fail closed at every step: a problem stops with "no result", never a pass. Sourced beside
# plan-reader.R, gate-f7.R, gate-v9.R, checks.R and arms-k167.R. Pure over tables (`k167CountedDecide`); `k167ReadRun`
# and the command-line driver read the published run folders.
#
#   Rscript <stage folder>/counted-reader.R <runs dir> <stage folder> <package commit> <harness tree> <declaration commit> [<windows log> [<output dir> [<unresolved lengths tsv>]]]
# The stage folder is `evidence/counted`: the reader sources its own pinned code copies and tables from it (not from the
# kit folder), and takes the regime evidence from the stage folder's parent (`evidence`, where `lifecycle/ticket-coverage.tsv`
# is). A regimes error stops the reader; it is never read as a V9 "no_decision" (K167D-14).
#
# F6 passed on all four references (feasibility.md), so V9 carries its criterion on every strain.

K167_V1_FIELDS <- c("self_missing", "group_not_tie", "unlisted_long")
K167_V9_FIELDS <- c("share", "control", sprintf("del_%02d", 1:20))
K167_V7_STAGE_LINUX <- "linux"

#' The published tables of one invocation folder (`runs/<label>`)
k167ReadRun <- function(dir) {
    rd <- function(f) utils::read.delim(file.path(dir, f), colClasses = "character", na.strings = character(),
                                        quote = "", stringsAsFactors = FALSE)
    prov <- jsonlite::fromJSON(file.path(dir, "provenance.json"), simplifyVector = FALSE)
    list(cells = rd("cells.tsv"), calls = rd("calls.tsv"), metrics = rd("metrics.tsv"), scored = k167ReadScored(dir),
         provenance = data.frame(request = basename(dir), phase = as.character(prov$phase),
                                 package_commit = as.character(prov$code$package_commit),
                                 harness_tree = as.character(prov$code$harness$tree),
                                 declaration_commit = as.character(prov$code$declaration$commit),
                                 stringsAsFactors = FALSE))
}

#' The rows of `scored.tsv.gz` that carry a class and belong to their own unit (the V8 construction keys); NULL when the folder has
#' no scored table (a check invocation publishes one too, but without V8 classes)
k167ReadScored <- function(dir) {
    f <- file.path(dir, "scored.tsv.gz")
    if (!file.exists(f)) return(NULL)
    x <- utils::read.delim(gzfile(f), colClasses = c(unit = "character", key = "character", class = "character"),
                           na.strings = "NA", quote = "", stringsAsFactors = FALSE)
    x <- x[!is.na(x$class) & startsWith(x$key, paste0(x$unit, "|")), c("unit", "key", "class", "estimate", "p", "called_own"), drop = FALSE]
    x$called_own <- as.logical(x$called_own)
    x
}

#' K167D-15 (ticket rows A3 and 6.3): the descriptive V8 results derived from the published `metrics.tsv` and `scored.tsv.gz`, per
#' reference: the per-rate and indel rows of E8a, E8c, E8b and the distinct wrong-partner events beside E8a; E8h with its exact
#' interval and the identity floors 40, 60 and 80 percent; E8d with its per-class counts; and the lists (E8a wrong pairs, E8h false
#' pairs with their identity, E8d deviations). Nothing here decides anything. Fails closed when a V8 run has no scored table.
k167E8Lists <- function(runs, metrics, v8_units) {
    scored <- do.call(rbind, lapply(runs, `[[`, "scored"))
    if (is.null(scored) || !nrow(scored)) stop("k167E8Lists: no scored table with V8 classes; no result", call. = FALSE)
    lines <- character()
    lists <- list()
    for (r in unique(v8_units$reference)) {
        units <- v8_units$unit[v8_units$reference == r]
        rows <- scored[scored$unit %in% units, , drop = FALSE]
        if (!nrow(rows)) stop(sprintf("k167E8Lists: no scored rows for %s; no result", r), call. = FALSE)
        calls <- k167RowsToCalls(data.frame(key = rows$key, class = rows$class, called_own = rows$called_own, estimate = rows$estimate,
                                            p = rows$p, stringsAsFactors = FALSE))
        # per-rate and indel rows (pooled over the reference's units) and the distinct wrong-partner events
        # K167D-20: the lists are decoded here, with the accession order of the MultiScholaR installed where the reader runs. They are
        # accepted only where they reproduce the published metrics; a different order shows as a different count and stops the reader.
        pool <- function(id) {
            st <- metrics$status[metrics$metric == id & metrics$unit %in% units]
            if (!length(st)) stop(sprintf("k167E8Lists: no %s metric rows for %s; no result", id, r), call. = FALSE)
            v <- unlist(lapply(st, k167E8ParseStatus))              # fields absent in a seed (a class without keys) add nothing
            tapply(v, names(v), sum)[sort(unique(names(v)))]
        }
        same <- function(what, listed, published) {
            if (length(listed) != length(published) || !isTRUE(all.equal(as.numeric(listed), as.numeric(published)))) {
                stop(sprintf("k167E8Lists: %s %s: the list gives %s, metrics.tsv gives %s (the reader's MultiScholaR differs from the arms'?); no result",
                             r, what, paste(listed, collapse = "/"), paste(published, collapse = "/")), call. = FALSE)
            }
        }
        for (id in c("e8a", "e8c")) {
            tot <- pool(id)
            lines <- c(lines, sprintf("%s %s pooled counts: %s", r, toupper(id), paste(sprintf("%s=%d", names(tot), as.integer(tot)), collapse = " ")))
        }
        b <- k167E8b(calls)
        lines <- c(lines, sprintf("%s E8B (descriptive beside its rule): %d of %d class (b) proteins called one_to_one; %d of %d where a candidate paralogue was left",
                                  r, b$called, b$n, b$called_left, b$n_left))
        a <- k167E8a(calls)
        unit_of <- sub("\\|.*$", "", calls$key)
        a$events <- sum(vapply(units, function(u) k167E8a(calls[unit_of == u, , drop = FALSE])$events, 1))   # events are counted per seed, then summed
        wrong <- calls[calls$key %in% a$wrong_keys, c("key", "class", "partner", "pident"), drop = FALSE]
        pa <- pool("e8a")
        same("E8a wrong pairs and events", c(nrow(wrong), a$events), c(pa[["wrong"]], pa[["events"]]))
        pb <- pool("e8b")
        same("E8b class (b) proteins and calls", c(b$n, b$called), c(pb[["n"]], pb[["called"]]))
        lists[[paste0("e8a_wrong_pairs_", r)]] <- wrong
        lines <- c(lines, sprintf("%s E8A: %d wrong partners in %d calls, %d distinct events (list: %d rows)", r, a$wrong, a$calls, a$events, nrow(wrong)))
        h <- k167E8h(calls)
        for (fl in list(NULL, 40, 60, 80)) {
            hf <- k167E8h(calls, floor = fl)
            ci <- msrval::valInterval(as.integer(hf$called), "clopper_pearson", conf = 0.95, n = as.integer(hf$n), scope = "within_run")
            if (!is.null(fl)) {
                ph <- pool(sprintf("e8h%d", fl))
                same(sprintf("E8h at %d", fl), c(hf$n, hf$called), c(ph[["n"]], ph[["called"]]))
            }
            lines <- c(lines, sprintf("%s E8H%s: %d of %d disjoint proteins called one_to_one (every call false), exact 95%% interval %.6f to %.6f",
                                      r, if (is.null(fl)) " (no floor)" else sprintf(" (identity >= %d%%)", fl), hf$called, hf$n, ci$ci_low, ci$ci_high))
        }
        lists[[paste0("e8h_false_pairs_", r)]] <- h$pairs
        d <- k167E8d(calls)
        lines <- c(lines, sprintf("%s E8D class %s: %d of %d as expected (%s)", r, d$kind, d$n_as_expected, d$n, d$expected))
        kind <- k167ClassKind(calls$class)
        want <- unname(K167_EXPECTED_STATUS[kind])
        off <- !is.na(want) & !is.na(calls$status) & calls$status != want
        dev <- calls[off, c("key", "class", "status"), drop = FALSE]
        dev$expected <- want[off]
        lists[[paste0("e8d_deviations_", r)]] <- dev
        pd <- pool("e8d")
        same("E8d class counts", c(d$n, d$n_as_expected), c(pd[paste0("n_", d$kind)], pd[paste0("ok_", d$kind)]))
        lines <- c(lines, sprintf("%s E8D: %d deviations listed (descriptive, no rule)", r, nrow(dev)))
    }
    list(lines = lines, lists = lists)
}

#' The rows of a `k167PackList` field as a data frame with the named columns (an empty field has no rows)
k167UnpackList <- function(x, columns) {
    rows <- if (is.na(x) || !nzchar(x)) character() else strsplit(x, ",", fixed = TRUE)[[1L]]
    parts <- strsplit(rows, ":", fixed = TRUE)
    if (any(lengths(parts) != length(columns))) stop("k167UnpackList: a malformed list entry; no result", call. = FALSE)
    out <- as.data.frame(matrix(unlist(parts), ncol = length(columns), byrow = TRUE), stringsAsFactors = FALSE)
    stats::setNames(out, columns)
}

#' V9's unsupported pairs, V9b's disagreeing pairs and V5's per-protein categories from the cells' text (K167D-21), each checked
#' against the cell's own counts: unsupported = n - supported; disagreeing = v9b_n - v9b_equal; V9's mapping hash = V6's t4 decision
#' hash of the same strain; V5's list = its population and every category count
k167PairLists <- function(calls, strains = K167_STRAINS, which = c("v9", "v5")) {
    bad <- function(...) stop(sprintf(...), call. = FALSE)
    lists <- list()
    if ("v9" %in% which) {
    v9 <- k167ReadCheckFields(calls, paste0("v9_", strains), c("primary", "supported", "v9b_equal", "v9b_n", "decision_sha256"))
    v6 <- k167ReadCheckFields(calls, paste0("v6_", strains, "_map_t4"), "decision_sha256")
    for (i in seq_along(strains)) {
        s <- strains[[i]]; f <- v9[[i]]
        un <- k167UnpackList(f[["unsupported"]], c("strain_protein", "reference_locus"))
        dis <- k167UnpackList(f[["v9b_diff"]], c("strain_protein", "reference_locus", "strain_gene", "reference_gene"))
        if (nrow(un) != as.integer(f[["primary"]]) - as.integer(f[["supported"]])) {
            bad("k167PairLists: %s unsupported list has %d rows, the cell gives %s - %s; no result", s, nrow(un), f[["primary"]], f[["supported"]])
        }
        if (nrow(dis) != as.integer(f[["v9b_n"]]) - as.integer(f[["v9b_equal"]])) {
            bad("k167PairLists: %s disagreeing list has %d rows, the cell gives %s - %s; no result", s, nrow(dis), f[["v9b_n"]], f[["v9b_equal"]])
        }
        if (!identical(f[["decision_sha256"]], v6[[i]][["decision_sha256"]])) {
            bad("k167PairLists: %s V9 mapping hash differs from V6's decision hash; no result", s)
        }
        lists[[paste0("v9_unsupported_pairs_", s)]] <- un
        lists[[paste0("v9b_disagreeing_pairs_", s)]] <- dis
    }
    }
    if ("v5" %in% which) {
    v5 <- k167ReadCheckFields(calls, paste0("v5_", strains), "primary")
    for (i in seq_along(strains)) {
        s <- strains[[i]]; f <- v5[[i]]
        pc <- k167UnpackList(f[["protein_categories"]], c("strain_protein", "category"))
        if (nrow(pc) != as.integer(f[["primary"]])) bad("k167PairLists: %s V5 list has %d rows, the population is %s; no result", s, nrow(pc), f[["primary"]])
        cats <- f[startsWith(names(f), "cat_")]
        got <- table(pc$category)
        want <- stats::setNames(as.integer(cats), sub("^cat_", "", names(cats)))
        if (!identical(sort(names(got)), sort(names(want[want > 0L]))) || any(as.integer(got[names(want[want > 0L])]) != want[want > 0L])) {
            bad("k167PairLists: %s V5 category counts differ from the list; no result", s)
        }
        lists[[paste0("v5_protein_categories_", s)]] <- pc
    }
    }
    lists
}

#' A6 (V4): the re-derived unresolved identifier lists, each as long as the counted V4 cell's count of it
k167UnresolvedCheck <- function(lengths, v4_cmp) {
    want <- paste0(rep(K167_STRAINS, each = 3L), ".", c("dia_wp_unresolved", "dda_majority_unresolved_ambiguous", "dda_majority_unresolved"))
    if (anyDuplicated(names(lengths)) || !setequal(names(lengths), want)) {
        stop(sprintf("k167UnresolvedCheck: the lengths must cover exactly the 12 unresolved items (missing: %s; extra: %s); no result",
                     paste(setdiff(want, names(lengths)), collapse = ","), paste(setdiff(names(lengths), want), collapse = ",")), call. = FALSE)
    }
    items <- want
    obs <- stats::setNames(v4_cmp$observed, v4_cmp$item)
    off <- items[is.na(obs[items]) | obs[items] != lengths[items]]
    if (length(off)) {
        stop(sprintf("k167UnresolvedCheck: re-derived list lengths differ from the V4 cells (%s); no result", paste(off, collapse = ", ")), call. = FALSE)
    }
    sprintf("A6: %d re-derived unresolved lists, each as long as its V4 cell's count", length(items))
}

#' V7's Linux lines rendered from the eight V6 `map` units at threads 1 and 4 (route (i) of K167D-08): six lines per
#' cell in the grammar of `k167V7Lines`; the cell text carries the status counts with "," in place of ";"
k167V7LinuxLines <- function(calls, strains = K167_V7_STRAINS, threads = K167_V7_THREADS, stage = K167_V7_STAGE_LINUX) {
    units <- as.vector(outer(sprintf("v6_%s_map_t", strains), threads, paste0))
    f <- k167ReadCheckFields(calls, units, c("rows", K167_V7_FIELDS))
    unlist(lapply(units, function(u) {
        s <- sub("^v6_(.*)_map_t[14]$", "\\1", u)
        th <- sub("^.*_t([14])$", "\\1", u)
        v <- f[[u]][K167_V7_FIELDS]
        v[["status_counts"]] <- gsub(",", ";", v[["status_counts"]], fixed = TRUE)
        sprintf("KIT167 %s %s %s %s %s", stage, s, th, K167_V7_FIELDS, v)
    }), use.names = FALSE)
}

#' @param runs named list (names = plan requests) of `k167ReadRun` values
#' @param plan,expected,expect as `k167PlanCheck`
#' @param v4_expected data frame (item, expected): `expected-v4.tsv` and `expected-v4b.tsv` together (76 items)
#' @param regimes the classifier's regime table (`msrval::valClassifierRegimes()`)
#' @param unresolved_lengths named integer vector (V4 item -> length of the re-derived unresolved list), or NULL
#' @param windows_lines the Windows leg's `KIT167 win ...` lines (96 in all with Linux's); NULL means V7 is no result
#' @param v8_units data frame (unit, reference): the 40 counted V8 units
#' @return list(ok, lines, ...): `lines` is the text the results note carries; stops on any no-result condition
k167CountedDecide <- function(runs, plan, expected, expect, v4_expected, regimes, windows_lines = NULL, v8_units, unresolved_lengths = NULL) {
    stopifnot(is.list(runs), !is.null(names(runs)))
    prov <- do.call(rbind, lapply(runs, `[[`, "provenance"))
    pc <- k167PlanCheck(plan, lapply(runs, `[[`, "cells"), prov, expected, expect)
    if (!pc$ok) stop("k167CountedDecide: the run does not match the plan; no result: ", paste(pc$problems, collapse = "; "), call. = FALSE)
    calls <- do.call(rbind, lapply(runs, function(r) r$calls[, c("unit", "call_statistic")]))
    metrics <- do.call(rbind, lapply(runs, `[[`, "metrics"))
    lines <- character()
    # ---- V8: E8a, E8c, E8b per reference, per-seed rates beside each verdict ----
    mpath <- tempfile(fileext = ".tsv")
    utils::write.table(metrics, mpath, sep = "\t", quote = FALSE, row.names = FALSE)
    e8 <- stats::setNames(lapply(unique(v8_units$reference), function(r) k167E8Decide(mpath, v8_units$unit[v8_units$reference == r])),
                          unique(v8_units$reference))
    for (r in names(e8)) lines <- c(lines, k167E8Note(e8[[r]], r)[1:3], k167E8PerSeedLines(e8[[r]], r))
    lines <- c(lines, "The harness's comparisons.tsv carries a run-level paired_t row per metric: informational, not the E8 interval.")
    # ---- V1 (i) to (iv) per reference ----
    refs <- unname(K167_STRAIN_REFERENCE)
    v1 <- k167ReadCheckFields(calls, paste0("v1_", refs), K167_V1_FIELDS)
    v1t <- do.call(rbind, lapply(names(v1), function(u) {
        n <- as.integer(v1[[u]][c("primary", K167_V1_FIELDS)])
        data.frame(unit = u, wrong_partner = n[[1L]], self_missing = n[[2L]], group_not_tie = n[[3L]], unlisted_long = n[[4L]])
    }))
    v1_pass <- all(rowSums(v1t[, -1L]) == 0L)
    lines <- c(lines, sprintf("V1 %s: (i) wrong partners %d, (ii) self missing %d, (iii) group not tie %d, (iv) unlisted long %d",
                              v1t$unit, v1t$wrong_partner, v1t$self_missing, v1t$group_not_tie, v1t$unlisted_long),
               sprintf("V1: %s", if (v1_pass) "pass (all four counts zero on every reference)" else "FAIL"))
    # ---- V2 ----
    v2_units <- c("v2_shuffle_B36", "v2_shuffle_BPH2900", "v2_reverse_B36", "v2_reverse_BPH2900")
    v2 <- k167ReadCheckCounts(calls, v2_units)
    lines <- c(lines, sprintf("V2 %s: %d one_to_one", v2_units, v2), sprintf("V2: %s", if (all(v2 == 0L)) "pass" else "FAIL"))
    # ---- V3, descriptive ----
    v3 <- k167ReadCheckCounts(calls, "v3_B36_NCTC8325")
    lines <- c(lines, sprintf("V3 (descriptive) B36 against NCTC 8325: %d one_to_one", v3))
    # ---- V5, descriptive: agreement with the authors' hits (no rule) ----
    v5 <- k167ReadCheckFields(calls, paste0("v5_", K167_STRAINS), c("evaluable", "same_share", "ci_low", "ci_high", "resolved_share"))
    lines <- c(lines, sprintf("V5 (descriptive) %s: population %s, same partner share %s (95%% interval %s to %s), authors' accessions resolved %s, %s",
                              names(v5), vapply(v5, `[[`, "", "primary"), vapply(v5, `[[`, "", "same_share"), vapply(v5, `[[`, "", "ci_low"),
                              vapply(v5, `[[`, "", "ci_high"), vapply(v5, `[[`, "", "resolved_share"),
                              ifelse(vapply(v5, `[[`, "", "evaluable") == "1", "evaluable", "not evaluable")))
    # ---- V4: all 76 items ----
    strains <- K167_STRAINS
    v4 <- k167ReadCheckFields(calls, paste0("v4_", strains))
    obs <- do.call(rbind, lapply(v4, function(f) {
        f <- f[names(f) != "primary"]
        data.frame(item = names(f), observed = suppressWarnings(as.integer(f)), stringsAsFactors = FALSE)
    }))
    exp4 <- v4_expected
    exp4$expected <- as.integer(exp4$expected)
    if (nrow(exp4) != 76L || anyDuplicated(exp4$item) || nrow(obs) != 76L || anyDuplicated(obs$item) || anyNA(obs$observed)) {
        stop("k167CountedDecide: V4 needs 76 expected and 76 observed items, each once and numeric; no result", call. = FALSE)
    }
    cmp <- k167V4(obs, exp4)
    v4_pass <- nrow(cmp) == 76L && all(cmp$equal)
    lines <- c(lines, sprintf("V4: %d of 76 items equal; %s", sum(cmp$equal), if (v4_pass) "pass" else "FAIL"),
               if (!v4_pass) sprintf("V4 differs: %s expected %s observed %s", cmp$item[!cmp$equal], cmp$expected[!cmp$equal],
                                     cmp$observed[!cmp$equal]))
    # ---- V6 descriptive, V7 across platforms, the determinism repeat ----
    lin <- k167V7Read(k167V7LinuxLines(calls), K167_V7_STAGE_LINUX)
    win <- if (is.null(windows_lines)) list(ok = FALSE, problems = "no Windows lines", table = NULL) else k167V7Read(windows_lines, "win")
    v7 <- k167V7Compare(lin, win)
    lines <- c(lines, sprintf("V7: %s", v7$result), if (!is.null(v7$cells)) sprintf("V7 %s: decision %s, full-text %s", v7$cells$cell,
               ifelse(v7$cells$decision_equal, "equal", "DIFFERENT"), ifelse(v7$cells$full_equal, "equal", "different")),
               if (length(v7$problems)) paste("V7 problem:", v7$problems))
    rep_units <- paste0("v6_", strains, "_map_t1_rep")
    one_units <- paste0("v6_", strains, "_map_t1")
    rep <- k167ReadCheckFields(calls, rep_units, c("decision_sha256", "full_sha256"))
    one <- k167ReadCheckFields(calls, one_units, c("decision_sha256", "full_sha256"))
    det <- vapply(seq_along(strains), function(i) identical(rep[[i]][["decision_sha256"]], one[[i]][["decision_sha256"]]) &&
                      identical(rep[[i]][["full_sha256"]], one[[i]][["full_sha256"]]), NA)
    lines <- c(lines, sprintf("Determinism %s: %s", strains, ifelse(det, "repeat identical to job 2", "DIFFERENT")))
    v6_units <- grep("^v6_[A-Za-z0-9]+_(map|tantan)_t4$", k167CountedCheckUnits()$unit, value = TRUE)
    v6 <- k167ReadCheckCounts(calls, v6_units)
    lines <- c(lines, sprintf("V6 (descriptive) %s: %d one_to_one", v6_units, v6))
    # ---- V9 per strain: jackknife lower limit >= 0.80 and the shuffled control <= 0.05 ----
    v9 <- k167ReadCheckFields(calls, paste0("v9_", strains), c("primary", K167_V9_FIELDS))
    v9t <- do.call(rbind, lapply(names(v9), function(u) {
        f <- v9[[u]]
        del <- suppressWarnings(as.numeric(f[sprintf("del_%02d", 1:20)]))
        dec <- if (anyNA(del) || is.na(suppressWarnings(as.numeric(f[["share"]])))) {
            list(decision = "no_decision", ci_low = NA_real_, reason = "an undefined deletion value or share")
        } else {
            k167V9Decide(list(share = as.numeric(f[["share"]]), deletions = del), regimes)
        }
        ctl <- as.numeric(f[["control"]])
        data.frame(unit = u, share = as.numeric(f[["share"]]), ci_low = dec$ci_low, control = ctl, decision = dec$decision,
                   verdict = if (dec$decision == "no_decision") "no_decision" else if (dec$decision == "pass" && !is.na(ctl) && ctl <= 0.05) "pass" else "fail",
                   stringsAsFactors = FALSE)
    }))
    lines <- c(lines, sprintf("%s: share %.4f, jackknife lower limit %s, shuffled control %.4f (limit 0.05): %s", v9t$unit,
                              v9t$share, format(v9t$ci_low, digits = 4), v9t$control, v9t$verdict))
    # K167D-22: the descriptive lists come after every verdict, each in its own tryCatch. A list that fails its check is "no result" for
    # that list only (no file, a reason line); the verdicts above never depend on a list and stand.
    lists <- list()
    failures <- character()
    attempt <- function(name, expr) {
        got <- tryCatch(expr, error = function(e) e)
        if (inherits(got, "error")) {
            failures[[name]] <<- conditionMessage(got)
            lines <<- c(lines, sprintf("%s: no result (%s)", name, conditionMessage(got)))
            NULL
        } else got
    }
    desc <- attempt("V8 lists", k167E8Lists(runs, metrics, v8_units))
    if (!is.null(desc)) { lines <- c(lines, desc$lines); lists <- c(lists, desc$lists) }
    for (w in c("v9", "v5")) {
        pl <- attempt(if (w == "v9") "V9 and V9b lists" else "V5 lists", k167PairLists(calls, which = w))
        if (!is.null(pl)) lists <- c(lists, pl)
    }
    if (!is.null(unresolved_lengths)) {
        a6 <- attempt("A6 unresolved lists", k167UnresolvedCheck(unresolved_lengths, cmp))
        if (!is.null(a6)) lines <- c(lines, a6)
    }
    list(ok = TRUE, lines = lines, lists = lists, list_failures = failures, e8 = e8, v1 = v1t, v2 = v2, v4 = cmp, v7 = v7, determinism = stats::setNames(det, strains), v9 = v9t)
}

if (sys.nframe() == 0L && length(commandArgs(trailingOnly = TRUE)) >= 5L) {
    a <- commandArgs(trailingOnly = TRUE)
    stage <- normalizePath(a[[2L]], mustWork = TRUE)
    evidence <- dirname(stage)
    for (f in c("plan-reader.R", "gate-f7.R", "gate-v9.R", "checks.R", "arms-k167.R", "construct-v8.R", "score-k167.R")) {
        source(file.path(stage, f))
    }
    plan <- utils::read.delim(file.path(stage, "design-invocations.tsv"), colClasses = "character")
    expected <- utils::read.delim(file.path(stage, "expected-cells.tsv"), colClasses = "character")
    runs <- stats::setNames(lapply(plan$request, function(r) k167ReadRun(file.path(a[[1L]], r))), plan$request)
    v4 <- rbind(utils::read.delim(file.path(stage, "expected-v4.tsv"), colClasses = "character"),
                utils::read.delim(file.path(stage, "expected-v4b.tsv"), colClasses = "character"))
    v8 <- do.call(rbind, lapply(K167_V8_REFERENCES, function(r) data.frame(
        unit = utils::read.delim(file.path(stage, sprintf("units-v8_%s.tsv", r)), colClasses = "character")$unit, reference = r)))
    win <- if (length(a) >= 6L && nzchar(a[[6L]])) readLines(a[[6L]], warn = FALSE) else NULL
    if (!is.null(win)) win <- sub("^[^K]*(KIT167 )", "\\1", win)
    # the regimes are built here, eagerly: an error stops the reader (K167D-14), it is never a V9 no_decision
    regimes <- msrval::valClassifierRegimes(jsonlite::fromJSON(file.path(stage, "declaration.json"), simplifyVector = FALSE), evidence)
    ul <- if (length(a) >= 8L && nzchar(a[[8L]])) { x <- utils::read.delim(a[[8L]], colClasses = "character"); stats::setNames(as.integer(x$length), x$item) }
    res <- k167CountedDecide(runs, plan, expected, list(phase = "counted", package_commit = a[[3L]], harness_tree = a[[4L]],
                             declaration_commit = a[[5L]]), v4, regimes, win, v8, ul)
    cat(res$lines, sep = "\n")
    if (length(a) >= 7L && nzchar(a[[7L]])) {
        dir.create(a[[7L]], showWarnings = FALSE, recursive = TRUE)
        for (n in names(res$lists)) utils::write.table(res$lists[[n]], file.path(a[[7L]], paste0(n, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
    }
    if (length(res$list_failures)) quit(save = "no", status = 1L)   # every verdict is printed above; a failed list check is an exit status
}
