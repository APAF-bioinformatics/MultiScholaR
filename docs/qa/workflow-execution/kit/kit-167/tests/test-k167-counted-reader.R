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
           v5 = v(10L, list(evaluable = 1L, resolved_share = "1.000000", same_share = "0.800000", ci_low = "0.5", ci_high = "0.9")),
           v6 = {
               t <- rdr$k167UnitThreads(unit)
               v(900L, list(rows = 1000L, decision_sha256 = paste0("d", s, if (grepl("tantan", unit)) "T" else ""),
                            full_sha256 = paste0("f", s), status_counts = "one_to_one=900,no_hit=100", cpu_model = "TestCPU",
                            avx512f = "FALSE"))
           },
           v9 = {
               del <- stats::setNames(as.list(sprintf("%.17g", 0.90 + 0.001 * (1:20))), sprintf("del_%02d", 1:20))
               v(800L, c(list(share = "0.9", control = "0.01"), del))
           },
           v10 = v(500L, list(reproduced = 490L)))
}

cr_scored <- function(u) {
    n <- 8L
    src <- sprintf("P%05d", 1:n)
    kind <- c("a", "a", "b", "c_copy", "d", "h1", "h1", "h1")
    cls <- c(k167ClassOfStub("a", src[1], 0.05, 0L), k167ClassOfStub("a", src[2], 0.1, 1L), k167ClassOfStub("b", src[3]),
             k167ClassOfStub("c_copy", src[4], 0.05, 0L), k167ClassOfStub("d", src[5], 0.05, 0L), paste0("h1|", src[6:8]))
    st <- c("one_to_one", "one_to_one", "one_to_one", "tie", "below_threshold", "one_to_one", "no_hit", "one_to_one")
    one <- st == "one_to_one"
    partner <- ifelse(one, match(c(src[1], src[2], src[3], NA, NA, "P00099", NA, "P00098"), rdr$k167AccOrder()), NA)
    est <- ifelse(one, partner, 0) + 1e8 * match(st, rdr$K167_STATUS_LEVELS)
    data.frame(unit = u, key = paste0(u, "|M", sprintf("%06d", 1:n)), class = cls, estimate = est, p = ifelse(one, 0.55 + 0.1 * (1:n), 1),
               called_own = one, stringsAsFactors = FALSE)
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
        metrics <- if (all(e$arm == "map")) {
            do.call(rbind, lapply(e$unit, function(u) {
                bad <- per_seed_bad && grepl("_s3_main$", u) && startsWith(u, "UP000000625")
                data.frame(metric = c("e8a", "e8c", "e8b"), unit = u,
                           status = c(sprintf("calls=1000;wrong=%d;events=%d", if (bad) 30L else 0L, if (bad) 30L else 0L),
                                      "n=1000;right=990", "n=100;called=1"), stringsAsFactors = FALSE)
            }))
        } else data.frame(metric = character(), unit = character(), status = character())
        scored <- if (all(e$arm == "map")) do.call(rbind, lapply(e$unit, cr_scored)) else NULL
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
    expect_match(txt, "UP000000625_s1_main 0/1000 = 0.000000", fixed = TRUE)         # per-seed counts beside the verdict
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
