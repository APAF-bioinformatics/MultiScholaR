# Lifecycle run 50148876178: the E8 metrics failed on the harness's scored table, which has no `call_statistic`
# (SCORED_COLUMNS), and the accuracy view dropped every row without a finite estimate. A scored table shaped like the
# harness's, built by the harness's own functions, must carry what the metrics need.

sc <- k167Source("score-k167.R")
arms <- k167Source("arms-k167.R")

scoredFromDa <- function(da, truth, view = "intersection") {
    tab <- data.frame(key = da$feature_id, assay = da$assay, contrast = da$contrast, estimate = da$log2fc, p = da$p,
                      s_own = da$s_own, stringsAsFactors = FALSE)
    universe <- data.frame(assay = "all", key = truth$key, stringsAsFactors = FALSE)
    s <- msrval::valScoreTable(list(map = tab), truth, universe, unit = "u", truth_id = "primary")
    msrval::valViews(s, "map", view, "accuracy")
}

v8Fixture <- function() {
    acc <- sc$k167AccOrder()
    cls <- c("a|r05|i0|%s", "a|r05|i0|%s", "a|r10|i1|%s", "b|r05|i0|X", "b|r05|i0|X")
    keys <- c("s1", "s2", "s3", "s4", "s5")
    truth <- data.frame(key = keys, class = c(sprintf(cls[1:3], acc[c(7L, 8L, 9L)]), cls[4:5]), expected = NA_real_,
                        truth_status = "scored", stringsAsFactors = FALSE)
    da <- data.frame(feature_id = keys, assay = "all", contrast = "map",
                     log2fc = c(7L, NA, 9L, 3L, NA), p = c(0.99, 1, 0.97, 0.9, 1), s_own = c(0, 1, 0, 0, 1),
                     call_statistic = c("one_to_one", "no_hit", "one_to_one|cand", "one_to_one", "no_hit|cand"),
                     called_own = c(TRUE, FALSE, TRUE, TRUE, FALSE), mean_expression = NA_real_, stringsAsFactors = FALSE)
    list(da = da, truth = truth)
}

test_that("T-SC-1: k167RowsToCalls on a scored table shaped like SCORED_COLUMNS gives one row per key (the length-0 data.frame failure)", {
    scored <- data.frame(truth_id = "primary", unit = "u", arm = "map", assay = "all", contrast = "map",
                         key = c("s1", "s2"), key_status = "ok", class = c("a|r05|i0|P11071", "b|r05|i0|X"),
                         truth_status = "scored", expected = NA_real_, estimate = c(7000, 0), p = c(0.975, 1), s_own = c(0, 1),
                         s_bh = NA_real_, called_own = c(TRUE, FALSE), called_bh = NA, quantified = TRUE, testable = TRUE,
                         stringsAsFactors = FALSE)
    expect_false("call_statistic" %in% names(scored))
    calls <- sc$k167RowsToCalls(scored)
    expect_identical(nrow(calls), 2L)
    expect_identical(calls$called, c(TRUE, FALSE))
})

test_that("T-SC-2: through the harness's scoring and accuracy view every key reaches the metrics, called or not", {
    skip_if_not_installed("msrval")
    f <- v8Fixture()
    legacy <- scoredFromDa(f$da, f$truth)                       # the arm as it was: uncalled rows have no estimate
    expect_lt(nrow(legacy), 5L)                                 # the old table lost the uncalled rows
    kept <- scoredFromDa(sc$k167EncodeDa(f$da), f$truth)
    expect_identical(nrow(kept), 5L)
    expect_false("call_statistic" %in% names(kept))
    calls <- sc$k167RowsToCalls(kept)
    expect_identical(calls$called, c(TRUE, FALSE, TRUE, TRUE, FALSE))
    expect_identical(calls$cand, c(FALSE, FALSE, TRUE, FALSE, TRUE))
    c8 <- sc$k167MetricE8c(kept)
    expect_match(c8$status, "^n=3;right=2")                     # three class (a) proteins; the uncalled one is a miss
    b8 <- sc$k167MetricE8b(kept)
    expect_match(b8$status, "^n=2;called=1;n_left=1;called_left=0")
})

test_that("T-SC-3: the check metric reads its count from the estimate of the scored table", {
    skip_if_not_installed("msrval")
    row <- arms$k167ChkRow("v6_x", arms$k167ChkText(1574L, list(rows = 1861L)))
    truth <- arms$k167CheckTruth("v6_x")
    kept <- scoredFromDa(row, truth)
    expect_identical(nrow(kept), 1L)
    m <- arms$k167MetricCheck(kept)
    expect_identical(m$value, 1574)
    expect_identical(m$status, "primary=1574")
})

test_that("T-SC-4: a called row without a partner code stops the encoding (K167S-03)", {
    f <- v8Fixture()
    f$da$log2fc[1L] <- NA_integer_                              # called_own is TRUE for s1
    expect_error(sc$k167EncodeDa(f$da), "no partner code")
    f$da$log2fc[1L] <- 7L
    expect_no_error(sc$k167EncodeDa(f$da))
})

test_that("T-SC-5: E8d has no result when the scored table carries no status, and equals the DA-table value when it does (K167S-02)", {
    skip_if_not_installed("msrval")
    f <- v8Fixture()
    kept <- scoredFromDa(sc$k167EncodeDa(f$da), f$truth)
    d <- sc$k167MetricE8d(kept)
    expect_true(is.na(d$value))
    expect_identical(d$status, "no_result")
    withStatus <- cbind(kept, call_statistic = f$da$call_statistic[match(kept$key, f$da$feature_id)])
    expect_false(identical(sc$k167MetricE8d(withStatus)$status, "no_result"))   # the fixture has no class (c) to (f) key, so the value itself is NA
})
