# Phase 2 item 1 (written before the code it checks): k167AccOrder, the V8 kernel's DA-table encoding,
# and gate-f7.R's E8 decision (VAL-1097: the exact Clopper-Pearson interval over the pooled per-seed key
# counts, computed with the harness's valInterval). Hand-computed values are closed forms of the exact
# interval: for 0 of n, upper = 1 - 0.025^(1/n); for n of n, lower = 0.025^(1/n).

sc <- k167Source("score-k167.R")

test_that("T-ACC-1: the partner code is the rank among the sorted accessions of the shipped references", {
    ord <- sc$k167AccOrder()
    expect_length(ord, 14108L)              # 5126 + 4403 + 1690 + 2889 entries, all distinct
    expect_identical(ord, sort(unique(ord), method = "radix"))
    expect_identical(ord[[1L]], "A0A385XJ53")
    expect_identical(ord[[7000L]], "P11071")
    expect_identical(ord[[length(ord)]], "V9HVX0")
    expect_identical(match("P11071", ord), 7000L)
})

test_that("T-ACC-2: an explicitly set order (as the tests do) replaces the shipped one", {
    own <- k167Source("score-k167.R")          # its own environment: the override must not leak
    own$K167_ACC_ORDER <- c("Q1", "Q2", "Q3")
    expect_identical(own$k167AccOrder(), c("Q1", "Q2", "Q3"))
    expect_length(sc$k167AccOrder(), 14108L)
})

stubKernel <- function() {
    env <- k167Source("checks.R")
    env$k167ReferenceList <- function(...) list()
    env$k167Map <- function(...) {
        list(mapping = data.frame(
            strain_accession = c("s1", "s2", "s3", "s4"),
            map_status = c("one_to_one", "one_to_one", "tie", "one_to_one"),
            reference_accession_used = c("P11071", NA, "A0A385XJ53", "A0A385XJ53"),
            pident = c(97.5, 90, 80, NA), stringsAsFactors = FALSE))
    }
    env
}

test_that("T-V8-1: the kernel writes the harness DA table with the partner code in log2fc", {
    # k167AccOrder is the scoring script's; the kernel finds it in its own environment, so provide it
    env <- stubKernel()
    env$k167AccOrder <- sc$k167AccOrder
    out <- env$k167KernelV8("strain.faa", "ref.faa", "ignored")
    expect_identical(names(out), c("feature_id", "assay", "contrast", "log2fc", "p", "s_own",
                                   "call_statistic", "called_own", "mean_expression"))
    expect_identical(out$feature_id, c("s1", "s2", "s3", "s4"))
    expect_identical(out$contrast, rep("map", 4L))
    expect_identical(as.integer(out$log2fc), c(7000L, NA, NA, 1L))   # tie and the NA partner: no code
    expect_equal(out$p, c(0.975, 1, 1, 1))                            # no partner or no pident: 1
    expect_identical(out$s_own, c(0, 1, 1, 0))
    expect_identical(out$called_own, c(TRUE, FALSE, FALSE, TRUE))
})

test_that("T-V8-2: the metric reads the code back to the accession (round trip, as the scored table delivers it)", {
    # estimate = partner code, plus K167_CAND_OFFSET when the top hit is a candidate; the row is finite whether called or not
    rows <- data.frame(key = c("s1", "s4", "s3"), class = c("a|r05|i0|P11071", "a|r10|i1|A0A385XJ53", "b|r05|i0|X"),
                       estimate = c(7000, 1 + sc$K167_CAND_OFFSET, 0), called_own = c(TRUE, TRUE, FALSE),
                       p = c(0.975, 1, 1), stringsAsFactors = FALSE)
    calls <- sc$k167RowsToCalls(rows)
    expect_identical(calls$partner, c("P11071", "A0A385XJ53", NA))
    expect_identical(calls$called, c(TRUE, TRUE, FALSE))
    expect_identical(calls$cand, c(FALSE, TRUE, FALSE))
    expect_equal(calls$pident, c(97.5, 100, NA))
    a <- sc$k167E8a(calls)
    expect_identical(c(a$calls, a$wrong), c(2L, 0L))
})

f7 <- k167Source("gate-f7.R")

status3 <- function(metric, ...) {
    v <- c(...)
    switch(metric,
           e8a = sprintf("calls=%d;wrong=%d;events=%d", v[[1L]], v[[2L]], v[[3L]]),
           e8c = sprintf("n=%d;right=%d", v[[1L]], v[[2L]]),
           e8b = sprintf("n=%d;called=%d", v[[1L]], v[[2L]]))
}

test_that("T-E8-1: pooled key counts give the exact Clopper-Pearson limits (hand-computed closed forms)", {
    a <- f7$k167E8Interval(c(status3("e8a", 5, 0, 0), status3("e8a", 5, 0, 0)), "e8a")
    expect_identical(c(a$x, a$n), c(0L, 10L))
    expect_equal(a$ci_high, 1 - 0.025^(1 / 10), tolerance = 1e-12)    # 0.3084971078
    expect_equal(a$ci_low, 0)
    expect_identical(a$method, "clopper_pearson")
    expect_identical(a$scope, "within_run")
    expect_false(a$pass)                                              # 0.308 is not below 0.005
    c1 <- f7$k167E8Interval(c(status3("e8c", 4, 4), status3("e8c", 6, 6)), "e8c")
    expect_equal(c1$ci_low, 0.025^(1 / 10), tolerance = 1e-12)        # 0.6915028922
    expect_false(c1$pass)                                             # not above 0.95
})

test_that("T-E8-2: the pooled interval decides, and a seed over twice the margin withholds the claim", {
    ok <- f7$k167E8Interval(rep(status3("e8a", 800, 0, 0), 5L), "e8a")
    expect_equal(ok$ci_high, 1 - 0.025^(1 / 4000), tolerance = 1e-12) # 0.0009217947
    expect_true(ok$interval_pass)
    expect_true(ok$per_seed_ok)
    expect_true(ok$pass)
    bad <- f7$k167E8Interval(c(rep(status3("e8a", 1000, 0, 0), 4L), status3("e8a", 1000, 11, 4)), "e8a")
    expect_identical(c(bad$x, bad$n), c(11L, 5000L))
    expect_true(bad$interval_pass)                                    # 11 / 5000: upper about 0.0039
    expect_false(bad$per_seed_ok)                                     # one seed at 1.1 percent, over 1
    expect_false(bad$pass)
    expect_equal(bad$per_seed$rate, c(0, 0, 0, 0, 0.011))
})

test_that("T-E8-3: E8b passes at or below 5 percent, E8c needs a seed recall of at least 90 percent", {
    b <- f7$k167E8Interval(rep(status3("e8b", 169, 0, 0), 5L), "e8b")
    expect_equal(b$ci_high, 1 - 0.025^(1 / 845), tolerance = 1e-12)
    expect_true(b$pass)
    c2 <- f7$k167E8Interval(c(rep(status3("e8c", 1000, 999), 4L), status3("e8c", 1000, 850)), "e8c")
    expect_true(c2$interval_pass)                                     # 4846 of 5000: lower above 0.95
    expect_false(c2$per_seed_ok)                                      # one seed at 85 percent
    expect_false(c2$pass)
})

test_that("T-E8-4: k167E8Decide pools the lifecycle-style per-seed rows of the metrics file", {
    rows <- do.call(rbind, lapply(c("u01", "u02"), function(u) {
        data.frame(unit = u, metric = c("e8a", "e8c", "e8b"),
                   status = c(status3("e8a", 5, 0, 0), status3("e8c", 5, 5), status3("e8b", 5, 0)),
                   stringsAsFactors = FALSE)
    }))
    p <- withr::local_tempfile(fileext = ".tsv")
    utils::write.table(rows, p, sep = "\t", quote = FALSE, row.names = FALSE)
    d <- f7$k167E8Decide(p, units = c("u01", "u02"))
    expect_identical(names(d), c("e8a", "e8c", "e8b"))
    expect_equal(d$e8a$ci_high, 1 - 0.025^(1 / 10), tolerance = 1e-12)
    expect_equal(d$e8c$ci_low, 0.025^(1 / 10), tolerance = 1e-12)
    only1 <- f7$k167E8Decide(p, units = "u01")
    expect_identical(only1$e8a$n, 5L)
})
