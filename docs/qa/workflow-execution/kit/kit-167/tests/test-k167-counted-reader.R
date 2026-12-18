# The counted reader (counted-reader.R, K167D-06): synthetic runs shaped like the nine counted invocations' published
# tables. The reader must give every verdict from them, print the per-seed rates and the frozen sentence, and refuse
# (stop, no result) on a wrong phase or commit, a missing V1 field, a missing deletion value, 47 V7 lines, a repeated
# or missing row. The refusals are asserted on the reader's behaviour, not on a function being absent.

rdr <- k167Source("counted-reader.R")
local({
    for (f in c("plan-reader.R", "gate-f7.R", "gate-v9.R", "checks.R", "arms-k167.R", "construct-v8.R", "score-k167.R")) {
        e <- k167Source(f)
        for (n in ls(e, all.names = TRUE)) assign(n, get(n, e), rdr)
    }
})

cr_draft <- function() file.path(k167Dir(), "evidence", "counted-draft")
cr_text <- function(f) utils::read.delim(file.path(cr_draft(), f), colClasses = "character", quote = "")

cr_chk_text <- function(unit) {
    s <- rdr$k167UnitStrain(unit)
    v <- function(...) rdr$k167ChkText(...)
    switch(sub("_.*$", "", unit),
           v1 = v(0L, list(self_missing = 0L, group_not_tie = 0L, unlisted_long = 0L, no_self_hit = 3L, groups = 5L, proteins = 100L)),
           v2 = v(0L, list(rows = 100L)),
           v3 = v(12L, list(rows = 100L)),
           v4 = {
               exp <- rbind(utils::read.delim(file.path(k167Dir(), "expected-v4.tsv"), colClasses = "character"),
                            utils::read.delim(file.path(k167Dir(), "v4-retrieval", "expected-v4b.tsv"), colClasses = "character"))
               exp <- exp[startsWith(exp$item, paste0(s, ".")), ]
               v(nrow(exp), stats::setNames(as.list(exp$expected), exp$item))
           },
           v5 = v(10L, list(evaluable = 1L, resolved_share = "1.000000", same_share = "0.800000", ci_low = "0.5", ci_high = "0.9",
                            cat_same_partner = 8L, cat_different_partner = 2L,
                            protein_categories = rdr$k167PackList(sprintf("WP_%03d.1", 1:10), rep(c("same_partner", "different_partner"), c(8, 2))))),
           v6 = {
               t <- rdr$k167UnitThreads(unit)
               v(900L, list(rows = 1000L, decision_sha256 = paste0("d", s, if (grepl("tantan", unit)) "T" else ""),
                            full_sha256 = paste0("f", s), status_counts = "one_to_one=900,no_hit=100", cpu_model = "TestCPU",
                            avx512f = "FALSE"))
           },
           v9 = {
               del <- stats::setNames(as.list(sprintf("%.17g", 0.90 + 0.001 * (1:20))), sprintf("del_%02d", 1:20))
               v(800L, c(list(share = "0.9", control = "0.01", supported = 797L, v9b_equal = 8L, v9b_n = 10L, decision_sha256 = paste0("d", s)), del,
                         list(unsupported = rdr$k167PackList(sprintf("WP_%03d.1", 1:3), sprintf("R%03d", 1:3)),
                              v9b_diff = rdr$k167PackList(sprintf("WP_%03d.1", 4:5), sprintf("R%03d", 4:5), c("abc", "xyz"), c("ABD", "xyw")))))
           },
           v10 = v(500L, list(reproduced = 490L)))
}

# K167D-20: the arms' accession order is the reader's order (here a synthetic one, set where score-k167.R lives)
assign("K167_ACC_ORDER", sprintf("P%05d", 1:200), environment(rdr$k167AccOrder))

cr_scored <- function(u, bad = FALSE) {
    n <- 8L
    src <- sprintf("P%05d", 1:n)
    kind <- c("a", "a", "b", "c_copy", "d", "h1", "h1", "h1")
    cls <- c(k167ClassOfStub("a", src[1], 0.05, 0L), k167ClassOfStub("a", src[2], 0.1, 1L), k167ClassOfStub("b", src[3]),
             k167ClassOfStub("c_copy", src[4], 0.05, 0L), k167ClassOfStub("d", src[5], 0.05, 0L), paste0("h1|", src[6:8]))
    st <- c("one_to_one", "one_to_one", "no_hit", "tie", "below_threshold", "one_to_one", "no_hit", "one_to_one")
    one <- st == "one_to_one"
    partner <- ifelse(one, match(c(src[1], src[2], NA, NA, NA, "P00099", NA, "P00098"), rdr$k167AccOrder()), NA)
    est <- ifelse(one, partner, 0) + 1e8 * match(st, rdr$K167_STATUS_LEVELS)
    out <- data.frame(unit = u, key = paste0(u, "|M", sprintf("%06d", 1:n)), class = cls, estimate = est, p = ifelse(one, 0.55 + 0.1 * (1:n), 1),
                      called_own = one, stringsAsFactors = FALSE)
    if (bad) {                                               # 100 more class (a) calls, 3 of them to another protein: rate 3 / 102 > 0.02
        sa <- sprintf("P%05d", 101:200)
        pa <- match(sa, rdr$k167AccOrder())
        pa[1:3] <- pa[1:3] + 1L
        out <- rbind(out, data.frame(unit = u, key = paste0(u, "|M", sprintf("%06d", 9:108)),
                                     class = vapply(sa, function(x) k167ClassOfStub("a", x, 0.05, 0L), ""),
                                     estimate = pa + 1e8 * match("one_to_one", rdr$K167_STATUS_LEVELS), p = 0.9, called_own = TRUE,
                                     stringsAsFactors = FALSE))
    }
    out
}
# the metric rows the arms publish, taken from the same scored rows (E8c stays a fixed row: the lists do not read it)
cr_metrics <- function(u, sc) {
    m <- list(e8a = rdr$k167MetricE8a, e8b = rdr$k167MetricE8b, e8d = rdr$k167MetricE8d, e8h40 = rdr$k167MetricE8h40,
              e8h60 = rdr$k167MetricE8h60, e8h80 = rdr$k167MetricE8h80)
    rows <- sc[, c("key", "class", "estimate", "p", "called_own")]
    st <- vapply(m, function(fn) fn(rows)$status, "")
    data.frame(metric = c(names(m), "e8c"), unit = u, status = c(unname(st), "n=1000;right=990"), stringsAsFactors = FALSE)
}
k167ClassOfStub <- function(kind, src, rate = NA_real_, indel = NA) rdr$k167ClassOf(kind, src, rate, indel)

cr_runs <- function(per_seed_bad = FALSE) {
    plan <- cr_text("design-invocations.tsv")
    exp <- cr_text("expected-cells.tsv")
    v8 <- do.call(rbind, lapply(c("UP000000625", "UP000008816", "UP000000265", "UP000000750"), function(r)
        data.frame(unit = cr_text(sprintf("units-v8_%s.tsv", r))$unit, reference = r, stringsAsFactors = FALSE)))
    runs <- stats::setNames(lapply(plan$request, function(rq) {
        d <- plan$dataset[plan$request == rq]
        e <- exp[exp$dataset == d, ]
        calls <- if (all(e$arm == "chk")) data.frame(unit = e$unit, call_statistic = vapply(e$unit, cr_chk_text, ""),
                                                      stringsAsFactors = FALSE) else data.frame(unit = character(), call_statistic = character())
        scored <- if (all(e$arm == "map")) do.call(rbind, lapply(e$unit, function(u)
            cr_scored(u, bad = per_seed_bad && grepl("_s3_main$", u) && startsWith(u, "UP000000625")))) else NULL
        metrics <- if (all(e$arm == "map")) {
            do.call(rbind, lapply(e$unit, function(u) cr_metrics(u, scored[scored$unit == u, , drop = FALSE])))
        } else data.frame(metric = character(), unit = character(), status = character())
        list(cells = data.frame(unit = e$unit, arm = e$arm, exit = "completed", stringsAsFactors = FALSE), calls = calls, metrics = metrics, scored = scored,
             provenance = data.frame(request = rq, phase = "counted", package_commit = "pc", harness_tree = "ht",
                                     declaration_commit = "dc", stringsAsFactors = FALSE))
    }), plan$request)
    list(runs = runs, plan = plan, expected = exp, v8 = v8)
}

cr_win <- function(runs) {
    calls <- do.call(rbind, lapply(runs, function(r) r$calls))
    sub("^KIT167 linux", "KIT167 win", sub("TestCPU", "OtherCPU", rdr$k167V7LinuxLines(calls)))
}

cr_regimes <- function() {
    lc <- file.path(k167Dir(), "evidence", "lifecycle")
    decl <- msrval:::valReadDeclaration(file.path(lc, "declaration.json"))
    msrval::valClassifierRegimes(decl, file.path(k167Dir(), "evidence"))
}

cr_decide <- function(x, windows = cr_win(x$runs), expect = list(phase = "counted", package_commit = "pc", harness_tree = "ht",
                                                                  declaration_commit = "dc")) {
    exp4 <- rbind(utils::read.delim(file.path(k167Dir(), "expected-v4.tsv"), colClasses = "character"),
                  utils::read.delim(file.path(k167Dir(), "v4-retrieval", "expected-v4b.tsv"), colClasses = "character"))
    rdr$k167CountedDecide(x$runs, x$plan, x$expected, expect, exp4, cr_regimes(), windows, x$v8)
}

test_that("T-CR-1: synthetic counted runs give every verdict, the per-seed rates and the identical V7 table", {
    skip_if_not_installed("msrval")
    skip_if_not_installed("MultiScholaR")
    x <- cr_runs()
    res <- cr_decide(x)
    expect_true(res$ok)
    expect_true(all(unlist(res$v1[, -1L]) == 0L))
    expect_identical(nrow(res$v4), 76L)
    expect_true(all(res$v4$equal))
    expect_identical(res$v7$result, "identical")
    expect_identical(nrow(res$v7$cells), 8L)
    expect_true(all(res$determinism))
    expect_identical(nrow(res$v9), 4L)
    expect_true(all(res$v9$verdict %in% c("pass", "fail", "no_decision")))
    txt <- paste(res$lines, collapse = "\n")
    expect_match(txt, "UP000000625_s1_main 0/2 = 0.000000", fixed = TRUE)         # per-seed counts beside the verdict
    expect_false(grepl("per-seed rule failed: no claim", txt, fixed = TRUE))
    expect_match(txt, "UP000000625 E8A: exact Clopper-Pearson", fixed = TRUE)          # the E8 note names its reference (K167D-19)
    expect_match(txt, "E8H (identity >= 60%)", fixed = TRUE)                            # K167D-15: derived, descriptive lists
    expect_true(nrow(res$lists[["e8h_false_pairs_UP000000625"]]) > 0L)
    expect_true(all(c("key", "partner", "pident") %in% names(res$lists[["e8h_false_pairs_UP000000625"]])))
    expect_true(nrow(res$lists[["e8d_deviations_UP000000625"]]) > 0L)
    expect_true("key" %in% names(res$lists[["e8a_wrong_pairs_UP000000625"]]))
    expect_match(txt, "V4: 76 of 76 items equal", fixed = TRUE)
})

test_that("T-CR-2: a seed beyond twice the margin prints the frozen sentence although the pooled interval could pass", {
    skip_if_not_installed("msrval")
    skip_if_not_installed("MultiScholaR")
    res <- cr_decide(cr_runs(per_seed_bad = TRUE))
    txt <- paste(res$lines, collapse = "\n")
    expect_match(txt, "UP000000625 E8A: per-seed rule failed: no claim", fixed = TRUE)
    expect_false(res$e8[["UP000000625"]]$e8a$pass)
    expect_true(res$e8[["UP000008816"]]$e8a$per_seed_ok)
})

test_that("T-CR-3: the reader refuses on behaviour: wrong phase or commit, a missing V1 field, a missing deletion, 47 V7 lines, a repeated row, a missing cell", {
    skip_if_not_installed("msrval")
    skip_if_not_installed("MultiScholaR")
    x <- cr_runs()
    expect_error(cr_decide(x, expect = list(phase = "lifecycle", package_commit = "pc", harness_tree = "ht", declaration_commit = "dc")), "no result")
    expect_error(cr_decide(x, expect = list(phase = "counted", package_commit = "other", harness_tree = "ht", declaration_commit = "dc")), "no result")
    y <- cr_runs()
    r <- y$runs[["c-checks_core"]]
    i <- which(r$calls$unit == "v1_UP000000625")
    r$calls$call_statistic[[i]] <- sub(";self_missing=0", "", r$calls$call_statistic[[i]])
    y$runs[["c-checks_core"]] <- r
    expect_error(cr_decide(y), "required field")
    y <- cr_runs()
    r <- y$runs[["c-checks_core"]]
    i <- which(r$calls$unit == "v9_B36")
    r$calls$call_statistic[[i]] <- sub(";del_07=[^;]*", "", r$calls$call_statistic[[i]])
    y$runs[["c-checks_core"]] <- r
    expect_error(cr_decide(y), "required field")
    y <- cr_runs()
    r <- y$runs[["c-checks_core"]]
    i <- which(r$calls$unit == "v9_B36")
    r$calls$call_statistic[[i]] <- sub("del_07=[^;]*", "del_07=NA", r$calls$call_statistic[[i]])
    y$runs[["c-checks_core"]] <- r
    res <- cr_decide(y)                                      # an undefined deletion is no decision, never a pass
    expect_identical(res$v9$verdict[res$v9$unit == "v9_B36"], "no_decision")
    w <- cr_win(x$runs)
    res <- cr_decide(x, windows = w[-1L])                    # 47 lines
    expect_identical(res$v7$result, "no_result")
    expect_identical(cr_decide(x, windows = sub("^(KIT167 win B36 4 decision_sha256) .*$", "\\1 deadbeef", w))$v7$result, "different")
    y <- cr_runs()
    r <- y$runs[["c-checks_core"]]
    r$calls <- rbind(r$calls, r$calls[1L, ])
    y$runs[["c-checks_core"]] <- r
    expect_error(cr_decide(y), "no result")
    y <- cr_runs()
    y$runs[["c-checks_det"]]$cells <- y$runs[["c-checks_det"]]$cells[-1L, ]
    expect_error(cr_decide(y), "did not run|no result")
})

test_that("T-CR-4: the E8 lists must reproduce metrics.tsv (K167D-20); V9, V9b and V5 lists are read from the cells and checked against their counts; A6 lengths", {
    skip_if_not_installed("msrval")
    skip_if_not_installed("MultiScholaR")
    x <- cr_runs(per_seed_bad = TRUE)
    res <- cr_decide(x)
    w <- res$lists[["e8a_wrong_pairs_UP000000625"]]
    pub <- sum(vapply(x$v8$unit[x$v8$reference == "UP000000625"], function(u) {
        m <- do.call(rbind, lapply(x$runs, `[[`, "metrics"))
        rdr$k167E8ParseStatus(m$status[m$metric == "e8a" & m$unit == u])[["wrong"]]
    }, 1))
    expect_identical(nrow(w), as.integer(pub))
    expect_gt(nrow(w), 0L)
    # a reader whose accession order differs from the arms' reproduces other counts: no result, never a list that contradicts metrics.tsv
    env <- environment(rdr$k167AccOrder)
    good <- get("K167_ACC_ORDER", env)
    on.exit(assign("K167_ACC_ORDER", good, env), add = TRUE)
    assign("K167_ACC_ORDER", rev(good), env)
    bad_order <- cr_decide(x)                                # K167D-22: the verdicts stand, only the V8 lists are "no result"
    expect_true(bad_order$ok)
    expect_match(bad_order$list_failures[["V8 lists"]], "metrics.tsv gives")
    expect_false(any(grepl("^e8", names(bad_order$lists))))
    expect_true(any(grepl("^V8 lists: no result \\(", bad_order$lines)))
    expect_true(any(grepl("^V1 ", bad_order$lines)) && any(grepl("^v9_B36: ", bad_order$lines)))
    assign("K167_ACC_ORDER", good, env)
    # the pair lists
    expect_identical(nrow(res$lists[["v9_unsupported_pairs_B36"]]), 3L)
    expect_identical(nrow(res$lists[["v9b_disagreeing_pairs_KPC2"]]), 2L)
    expect_identical(names(res$lists[["v9b_disagreeing_pairs_KPC2"]]), c("strain_protein", "reference_locus", "strain_gene", "reference_gene"))
    expect_identical(nrow(res$lists[["v5_protein_categories_HKU419"]]), 10L)
    edit <- function(unit, pattern, replacement) {
        y <- cr_runs()
        for (rq in names(y$runs)) {
            r <- y$runs[[rq]]
            i <- which(r$calls$unit == unit)
            if (length(i)) { r$calls$call_statistic[[i]] <- sub(pattern, replacement, r$calls$call_statistic[[i]]); y$runs[[rq]] <- r }
        }
        y
    }
    fails <- function(y) cr_decide(y)$list_failures
    expect_match(fails(edit("v9_B36", "unsupported=WP_001.1:R001,", "unsupported="))[["V9 and V9b lists"]], "unsupported list has 2 rows")
    expect_match(fails(edit("v9_B36", "v9b_diff=WP_004.1:R004:abc:ABD,", "v9b_diff="))[["V9 and V9b lists"]], "disagreeing list has 1 rows")
    y9 <- cr_decide(edit("v9_B36", "decision_sha256=dB36", "decision_sha256=other"))
    expect_match(y9$list_failures[["V9 and V9b lists"]], "mapping hash differs")
    expect_false("V5 lists" %in% names(y9$list_failures))      # the V5 lists are checked on their own
    expect_true(any(grepl("^v9_B36: ", y9$lines)))
    expect_match(fails(edit("v5_KPC2", "WP_010.1:different_partner", "WP_010.1:same_partner"))[["V5 lists"]], "category counts differ")
    expect_match(fails(edit("v5_KPC2", ",WP_010.1:different_partner", ""))[["V5 lists"]], "V5 list has 9 rows")
    # A6: the re-derived unresolved lists are as long as the cells' counts
    e4 <- rbind(utils::read.delim(file.path(k167Dir(), "expected-v4.tsv"), colClasses = "character"),
                utils::read.delim(file.path(k167Dir(), "v4-retrieval", "expected-v4b.tsv"), colClasses = "character"))
    want <- paste0(rep(rdr$K167_STRAINS, each = 3L), ".", c("dia_wp_unresolved", "dda_majority_unresolved_ambiguous", "dda_majority_unresolved"))
    un <- e4[e4$item %in% want, ]
    lens <- stats::setNames(as.integer(un$expected), un$item)[want]
    expect_length(lens, 12L)
    expect_match(rdr$k167UnresolvedCheck(lens, res$v4), "A6: 12 re-derived")
    expect_error(rdr$k167UnresolvedCheck(lens[-1L], res$v4), "exactly the 12")                              # K167D-24: a missing item
    expect_error(rdr$k167UnresolvedCheck(c(lens, B36.other_unresolved = 0L), res$v4), "exactly the 12")      # an extra item
    lens[[2L]] <- lens[[2L]] + 1L
    expect_error(rdr$k167UnresolvedCheck(lens, res$v4), "differ from the V4 cells")
})
