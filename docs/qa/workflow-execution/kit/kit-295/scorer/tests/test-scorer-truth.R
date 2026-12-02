# KIT-295 scorer: known-answer tests of the truth accuracy (6.4.1) and the refused-cell text. Needs K295_ROOT.
root <- Sys.getenv("K295_ROOT")
if (!nzchar(root)) root <- "."
source(file.path(root, "docs/qa/workflow-execution/kit/kit-295/scorer/scorer-lib.R"))

# truth: P1..P5 positives (theta +1, +1, -0.5, -1, +2), N1..N5 nulls, R1 a scored non-null reference negative,
# X1 excluded
truth <- data.frame(
    key = c(paste0("P", 1:5), paste0("N", 1:5), "R1", "X1"),
    class = c(rep("changed", 5), rep("null", 5), "reference_negative", NA),
    expected = c(1, 1, -0.5, -1, 2, rep(0, 5), 0.3, NA),
    truth_status = c(rep("scored", 11), "excluded"), reason = NA_character_, stringsAsFactors = FALSE)

# the option's DA rows: P5 has no p (untested) but a stray TRUE call; Z9 is in no truth table
da <- data.frame(
    key = c(paste0("P", 1:5), paste0("N", 1:5), "R1", "Z9"),
    log2fc = c(1.5, 0.5, 0.5, -1, 2, 0.1, -0.1, 0, 0, 0, 1, 1),
    p = c(0.001, 0.001, 0.001, 0.001, NA, 0.001, 0.001, 0.5, 0.5, 0.5, 0.001, 0.001),
    called = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, TRUE, TRUE),
    stringsAsFactors = FALSE)
all_keys <- truth$key

test_that("FDP counts wrong-sign calls on positives and any call on a null; NA p is untested", {
    a <- scTruthAccuracy(da, truth, base_tested_keys = all_keys)
    expect_equal(a$n_tested, 11L)                  # P5 (NA p) is not tested
    expect_equal(a$n_calls, 6L)                    # P1 to P4 and N1, N2: the NA-p call, R1 and Z9 are not scored calls
    expect_equal(a$n_true_calls, 3L)               # P1, P2, P4
    expect_equal(a$n_wrong_sign_calls, 1L)         # P3
    expect_equal(a$n_null_calls, 2L)               # N1, N2
    expect_equal(a$n_false_calls, 3L)
    expect_equal(a$fdp, 0.5)
    expect_equal(a$calls_outside_reference, 4L)    # N1, N2, R1, Z9
    expect_equal(a$n_tested_not_scored, 2L)        # R1 and Z9
    expect_equal(a$n_truth_not_scored, 1L)         # X1
})

test_that("an untested positive counts as not called: TPR over the positives the baseline tested", {
    a <- scTruthAccuracy(da, truth, base_tested_keys = all_keys)
    expect_equal(a$tpr_denominator, 5L)
    expect_equal(a$tpr, 3 / 5)
    # a positive the baseline did not test either leaves the denominator
    b <- scTruthAccuracy(da, truth, base_tested_keys = setdiff(all_keys, "P5"))
    expect_equal(b$tpr_denominator, 4L)
    expect_equal(b$tpr, 3 / 4)
    # the baseline itself (no base keys): its own tested positives
    s <- scTruthAccuracy(da, truth)
    expect_equal(s$tpr_denominator, 4L)
})

test_that("bias and RMSE are split over positives and nulls and exist in a second frame", {
    a <- scTruthAccuracy(da, truth, base_tested_keys = all_keys, frames = list(uncentred = 0, centred = 0.1))
    e <- a$error
    g <- function(frame, cl, col) e[[col]][e$frame == frame & e$class == cl]
    # positives P1 to P4: e = 0.5, -0.5, 1, 0
    expect_equal(g("uncentred", "positive", "n"), 4L)
    expect_equal(g("uncentred", "positive", "bias"), 0.25)
    expect_equal(g("uncentred", "positive", "rmse"), sqrt(0.375), tolerance = 1e-12)
    # nulls N1 to N5: e = 0.1, -0.1, 0, 0, 0
    expect_equal(g("uncentred", "null", "n"), 5L)
    expect_equal(g("uncentred", "null", "bias"), 0, tolerance = 1e-12)
    expect_equal(g("uncentred", "null", "rmse"), sqrt(0.02 / 5), tolerance = 1e-12)
    expect_equal(g("centred", "positive", "bias"), 0.15, tolerance = 1e-12)
    expect_equal(g("centred", "null", "bias"), -0.1, tolerance = 1e-12)
})

test_that("no calls: FDP is 0 and the call count is reported", {
    none <- da
    none$called <- FALSE
    a <- scTruthAccuracy(none, truth, base_tested_keys = all_keys)
    expect_equal(a$n_calls, 0L)
    expect_equal(a$fdp, 0)
    expect_equal(a$tpr, 0)
})

test_that("a null-only truth has no positives: TPR not applicable", {
    nul <- truth[truth$class %in% "null", ]
    a <- scTruthAccuracy(da, nul, base_tested_keys = all_keys)
    expect_true(is.na(a$tpr))
    expect_match(a$tpr_status, "^not applicable")
    expect_equal(a$null_call_rate, 2 / 5)
})

test_that("the feature-resampling interval is seeded, restores the RNG and is not computed on small counts", {
    small <- scTruthAccuracy(da, truth, base_tested_keys = all_keys)
    bs <- scTruthBootstrap(small, B = 50L, seed = 3L)
    expect_match(bs$fdp$status, "^not computed")
    expect_match(bs$tpr$status, "^not computed")
    pos <- data.frame(key = paste0("p", 1:50), class = "changed", expected = 1, truth_status = "scored", reason = NA)
    nul <- data.frame(key = paste0("n", 1:50), class = "null", expected = 0, truth_status = "scored", reason = NA)
    t2 <- rbind(pos, nul)
    d2 <- data.frame(key = t2$key, log2fc = c(rep(1, 50), rep(0, 50)), p = c(rep(0.001, 50), rep(0.5, 50)),
                     called = c(rep(TRUE, 50), rep(FALSE, 50)), stringsAsFactors = FALSE)
    acc <- scTruthAccuracy(d2, t2, base_tested_keys = t2$key)
    expect_equal(acc$fdp, 0)
    expect_equal(acc$tpr, 1)
    b1 <- scTruthBootstrap(acc, B = 200L, seed = 7L)
    b2 <- scTruthBootstrap(acc, B = 200L, seed = 7L)
    expect_identical(b1, b2)
    expect_identical(b1$fdp$status, "computed")
    expect_equal(c(b1$fdp$lower, b1$fdp$upper), c(0, 0))
    expect_equal(c(b1$tpr$lower, b1$tpr$upper), c(1, 1))
    set.seed(5)
    a1 <- stats::runif(1)
    set.seed(5)
    invisible(scTruthBootstrap(acc, B = 20L, seed = 99L))
    expect_equal(stats::runif(1), a1)
})

test_that("a refused cell is reported with its step and class and never as a value", {
    expect_identical(scCellStatus("refused", "normalisation", "omics_ruv_factors_refused"),
                     "not computed: refused at normalisation, omics_ruv_factors_refused")
    expect_identical(scCellStatus("refused", NA_character_, "NA"), "not computed: refused at unknown, unclassed")
    expect_identical(scCellStatus("completed"), "completed")
    expect_match(scCellStatus("failed", "design", "val_spec_invalid"), "^not computed: failed at design")
    expect_identical(scRefusedText("a", "b"), "not computed: refused at a, b")
})
