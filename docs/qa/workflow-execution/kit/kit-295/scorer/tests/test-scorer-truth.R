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

test_that("bias and RMSE are split over positives and nulls", {
    a <- scTruthAccuracy(da, truth, base_tested_keys = all_keys)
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

test_that("SC-03: the TPR numerator counts only true calls among the positives the baseline tested", {
    tr <- data.frame(key = c("P1", "P2", "P3", "N1"), class = c("changed", "changed", "changed", "null"),
                     expected = c(1, 1, 1, 0), truth_status = "scored", reason = NA, stringsAsFactors = FALSE)
    d <- data.frame(key = c("P1", "P2", "P3", "N1"), log2fc = c(1, 1, 1, 0), p = 0.001, called = c(TRUE, TRUE, TRUE, FALSE),
                    stringsAsFactors = FALSE)
    a <- scTruthAccuracy(d, tr, base_tested_keys = c("P1", "P2", "N1"))
    expect_equal(a$tpr_denominator, 2L)
    expect_equal(a$n_true_calls, 3L)
    expect_equal(a$n_true_calls_in_denominator, 2L)
    expect_equal(a$n_true_calls_outside_denominator, 1L)
    expect_equal(a$tpr, 1)
    # the resampling rows follow the same rule
    expect_equal(sum(a$rows$true_call), 2L)
})

test_that("SC-04: truth keys by adapter; an unmapped feature has no key and is counted", {
    fk <- function(ids, arm) data.frame(key = c(a1 = "K1", a2 = "K2", a3 = "x")[ids], status = c(a1 = "ok", a2 = "ok", a3 = "unmapped")[ids],
                                        reason = NA, stringsAsFactors = FALSE)
    k <- scTruthKeys(c("a1", "a2", "a3", "a1"), "all", "featureKey", fk)
    expect_equal(k$key, c("K1", "K2", NA, "K1"))
    expect_equal(k$n_unmapped, 1L)
    expect_equal(scTruthKeys(c("f1", "f2"), c("pos", "neg"), "assay_feature")$key, c("pos:f1", "neg:f2"))
    expect_equal(scTruthKeys(c("f1", "f2"), "all", "identity")$key, c("f1", "f2"))
    expect_error(scTruthKeys("f1", "all", "featureKey"), "needs key_fn")
    # an unmapped row is not scored
    tr <- data.frame(key = "K1", class = "changed", expected = 1, truth_status = "scored", reason = NA, stringsAsFactors = FALSE)
    d <- data.frame(key = c("K1", NA), log2fc = c(1, 1), p = 0.001, called = TRUE, stringsAsFactors = FALSE)
    a <- scTruthAccuracy(d, tr)
    expect_equal(a$n_tested, 1L)
    expect_equal(a$n_unmapped, 1L)
})

test_that("SC-05: the E. coli-centred frame is computed per option and contrast; a qPCR centred rmsd by KIT-163", {
    tr <- data.frame(key = c("E1", "E2", "E3", "Y1", "Y2"), class = c("null", "null", "null", "changed", "changed"),
                     expected = c(0, 0, 0, 1, 1), truth_status = "scored", reason = NA,
                     species = c("ecoli", "ecoli", "ecoli", "yeast", "yeast"), stringsAsFactors = FALSE)
    mk <- function(ecoli) data.frame(key = tr$key, log2fc = c(ecoli, 1.5, 1.3), p = 0.001, called = FALSE, stringsAsFactors = FALSE)
    a <- scTruthAccuracy(mk(c(0.2, 0.3, 0.4)), tr, frame_rule = "ecoli")
    fo <- a$frame_offsets
    expect_equal(fo$offset[fo$frame == "ecoli_centred"], 0.3, tolerance = 1e-12)
    e <- a$error
    expect_equal(e$bias[e$frame == "uncentred" & e$class == "positive"], 0.4, tolerance = 1e-12)
    expect_equal(e$bias[e$frame == "ecoli_centred" & e$class == "positive"], 0.1, tolerance = 1e-12)
    b <- scTruthAccuracy(mk(c(0.1, 0.1, 0.1)), tr, frame_rule = "ecoli")
    expect_equal(b$frame_offsets$offset[b$frame_offsets$frame == "ecoli_centred"], 0.1, tolerance = 1e-12)
    noset <- scTruthAccuracy(mk(c(0.2, 0.3, 0.4)), tr[, setdiff(names(tr), "species")], frame_rule = "ecoli")
    expect_identical(noset$frame_offsets$status[noset$frame_offsets$frame == "ecoli_centred"], "not computed: species not supplied")
    expect_true(is.na(noset$error$bias[noset$error$frame == "ecoli_centred"][[1L]]))
    # qPCR
    qt <- data.frame(key = c("g1", "g2", "g3", "g4", "g5"), class = "changed", expected = c(1, 2, 3, 9, 9),
                     truth_status = c("scored", "scored", "scored", "scored", "ambiguous"), reason = NA, stringsAsFactors = FALSE)
    qd <- data.frame(key = c("g1", "g2", "g3", "g4", "gx"), log2fc = c(2, 4, 6, 5, 1), p = c(0.01, 0.01, 0.01, NA, 0.01),
                     called = FALSE, stringsAsFactors = FALSE)
    q <- scQpcrError(qd, qt)
    expect_equal(q$n, 3L)
    expect_equal(q$offset, 2)
    expect_equal(q$rmsd_centred, sqrt(2 / 3), tolerance = 1e-12)
    expect_equal(q$bias_uncentred, 2)
    expect_equal(q$rmse_uncentred, sqrt(14 / 3), tolerance = 1e-12)
})

test_that("SC-06: Schurch by direction, Quartet RNA, T-L4, all-null and qPCR modes", {
    sch <- data.frame(key = c("S1", "S2", "S3", "S4", "N1", "N2"), class = c(rep("changed", 4), "null", "null"),
                      expected = NA_real_, direction = c("up", "up", "down", NA, NA, NA), truth_status = "scored", reason = NA,
                      stringsAsFactors = FALSE)
    d <- data.frame(key = c("S1", "S2", "S3", "S4", "N1", "N2"), log2fc = c(1, -1, -1, 1, 1, 0), p = c(rep(0.001, 5), 0.5),
                    called = c(TRUE, TRUE, TRUE, FALSE, TRUE, FALSE), stringsAsFactors = FALSE)
    a <- scTruthScore(d, sch, mode = "standard")
    expect_equal(a$n_calls, 4L)
    expect_equal(a$n_false_calls, 2L)
    expect_equal(a$fdp, 0.5)
    expect_equal(a$tpr_denominator, 3L)
    expect_equal(a$tpr, 2 / 3)
    expect_equal(a$n_positive_direction_only, 3L)
    expect_equal(a$n_positive_no_sign, 1L)
    expect_equal(a$error$n[a$error$class == "positive"][[1L]], 0L)
    # Quartet RNA
    qr <- data.frame(key = c("D1", "D2", "R1", "X1"), class = c("changed", "changed", "reference_negative", NA),
                     expected = c(0.5, -0.5, 0.1, NA), direction = c("up", "down", NA, NA),
                     truth_status = c("scored", "scored", "scored", "excluded"), reason = NA, stringsAsFactors = FALSE)
    dq <- data.frame(key = c("D1", "D2", "R1", "X1", "Z"), log2fc = c(1, 1, 1, 1, 1), p = 0.001, called = TRUE, stringsAsFactors = FALSE)
    q <- scTruthScore(dq, qr, mode = "quartet_rna")
    expect_equal(q$calls_outside_reference, 2L)
    expect_equal(q$calls_on_excluded_reference, 1L)
    expect_equal(q$n_wrong_sign_calls, 1L)
    expect_match(q$fdp_status, "^not applicable: the reference defines no confirmed nulls")
    expect_equal(q$tpr, 1 / 2)
    # T-L4
    expect_match(scTruthScore(dq, qr, mode = "tl4")$fdp_status, "^not applicable")
    # all-null
    an <- scTruthScore(d[d$key %in% c("N1", "N2"), ], sch[sch$class == "null", ], mode = "all_null")
    expect_match(an$tpr_status, "^not applicable: no positives exist")
    expect_equal(an$null_call_rate, 1 / 2)
    expect_equal(an$n_null_calls, 1L)
    # qPCR and none
    expect_identical(scTruthScore(d, sch, mode = "qpcr")$qpcr$status, scNC("fewer than 3 genes with a qPCR value"))
    expect_match(scTruthScore(d, sch, mode = "none")$status, "^not applicable")
    expect_error(scTruthScore(d, sch, mode = "bogus"), "unknown truth mode")
    # the null class is complete only where every tested feature has a class
    expect_false(q$null_class_complete)
    expect_true(a$null_class_complete)
    ok <- scTruthAccuracy(data.frame(key = c("P", "N"), log2fc = 0, p = 0.1, called = FALSE, stringsAsFactors = FALSE),
                          data.frame(key = c("P", "N"), class = c("changed", "null"), expected = c(1, 0), truth_status = "scored",
                                     reason = NA, stringsAsFactors = FALSE))
    expect_true(ok$null_class_complete)
})

test_that("VAL-545: recall at a fixed precision, exact case, ties, not reached, empty truth", {
    n <- 60L; changed <- c(rep(TRUE, 50L), FALSE, FALSE, rep(TRUE, 8L))
    rows <- data.frame(key = sprintf("k%02d", seq_len(n)), p = seq(0.001, by = 0.001, length.out = n), log2fc = 1, changed = changed, stringsAsFactors = FALSE)
    a98 <- scRecallAtPrecision(rows, 0.98); a95 <- scRecallAtPrecision(rows, 0.95)
    expect_identical(a98$status, "computed"); expect_equal(a98$recall, 50 / 58); expect_equal(a98$n_called, 51); expect_equal(a98$p, 0.051)
    expect_equal(a95$recall, 1); expect_equal(a95$n_called, 60); expect_equal(a95$p, 0.06)
    # ties: equal p ranked by |log2FC| descending, then key; the order is independent of the input order
    t <- data.frame(key = c("b", "a", "c", "d"), p = c(0.01, 0.01, 0.01, 0.5), log2fc = c(1, 1, 3, 0.1), changed = c(TRUE, FALSE, TRUE, FALSE), stringsAsFactors = FALSE)
    r1 <- scRecallAtPrecision(t, 0.95); r2 <- scRecallAtPrecision(t[c(4, 3, 2, 1), ], 0.95)
    expect_equal(r1$recall, 0.5); expect_equal(r1$n_called, 1); expect_equal(r1[c("recall", "n_called", "p")], r2[c("recall", "n_called", "p")])
    # not reached: the top-ranked feature is unchanged and no later cut reaches the target
    nr <- data.frame(key = c("a", "b", "c"), p = c(0.001, 0.002, 0.003), log2fc = 1, changed = c(FALSE, TRUE, TRUE), stringsAsFactors = FALSE)
    expect_identical(scRecallAtPrecision(nr, 0.98)$status, "not reached")
    # empty truth: no changed feature, or no rows
    expect_match(scRecallAtPrecision(data.frame(key = "a", p = 0.1, log2fc = 1, changed = FALSE, stringsAsFactors = FALSE), 0.95)$status, "^not computed")
    expect_match(scRecallAtPrecision(rows[0, ], 0.95)$status, "^not computed")
})
