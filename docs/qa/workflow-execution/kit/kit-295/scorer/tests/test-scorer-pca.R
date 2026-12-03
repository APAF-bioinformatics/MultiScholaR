# KIT-295 scorer: known-answer tests of the PCA separation (6.2), hand computed. Needs K295_ROOT (the package root).
root <- Sys.getenv("K295_ROOT")
if (!nzchar(root)) root <- "."
source(file.path(root, "docs/qa/workflow-execution/kit/kit-295/scorer/scorer-lib.R"))

# 50 features (or n_extra + 1): feature 1 carries the values, the others are constant (centre to 0)
mk <- function(f1, n_extra = 49L) {
    X <- rbind(f1, matrix(0, n_extra, length(f1)))
    colnames(X) <- paste0("s", seq_along(f1))
    rownames(X) <- paste0("f", seq_len(nrow(X)))
    X
}

test_that("D_w, D_b, S and S_df of two groups of two match the hand computation", {
    X <- mk(c(0, 2, 10, 12))
    r <- scPcaSeparation(X, c("A", "A", "B", "B"), c("A", "B"), k = 0L)
    expect_identical(r$status, "computed")
    expect_equal(r$m, 3L)
    expect_equal(r$D_w, sqrt(2), tolerance = 1e-8)
    expect_equal(r$D_b_primary, 10, tolerance = 1e-8)
    expect_equal(r$D_b_mean, 10, tolerance = 1e-8)
    expect_equal(r$S, 10 / sqrt(2), tolerance = 1e-8)
    # k = 0: D_w,df = sqrt(4 / (4 - 2)) = sqrt(2), the same as D_w
    expect_equal(r$D_w_df, sqrt(2), tolerance = 1e-8)
    k1 <- scPcaSeparation(X, c("A", "A", "B", "B"), c("A", "B"), k = 1L)
    expect_equal(k1$D_w_df, 2, tolerance = 1e-8)
    expect_equal(k1$D_b_full, 10, tolerance = 1e-8)
    expect_equal(k1$S_df, 5, tolerance = 1e-8)
    expect_equal(k1$D_w, sqrt(2), tolerance = 1e-8)      # the m-PC values do not depend on k
})

test_that("n - G - k below 1 makes S_df not computable and leaves the m-PC values", {
    X <- mk(c(0, 2, 10, 12))
    k2 <- scPcaSeparation(X, c("A", "A", "B", "B"), c("A", "B"), k = 2L)
    expect_identical(k2$status, "computed")
    expect_match(k2$status_df, "^not computed: S_df not computable")
    expect_true(is.na(k2$S_df))
    expect_equal(k2$S, 10 / sqrt(2), tolerance = 1e-8)
})

test_that("three groups: the mean pairwise centroid distance differs from the primary one", {
    X <- mk(c(0, 2, 10, 12, 20, 22))
    r <- scPcaSeparation(X, c("A", "A", "B", "B", "C", "C"), c("A", "B"))
    expect_equal(r$D_w, sqrt(2), tolerance = 1e-8)
    expect_equal(r$D_b_primary, 10, tolerance = 1e-8)
    expect_equal(r$D_b_mean, 40 / 3, tolerance = 1e-8)
    expect_equal(r$S_mean, (40 / 3) / sqrt(2), tolerance = 1e-8)
})

test_that("fewer than 50 common features: not computed, with the count", {
    X <- mk(c(0, 2, 10, 12), n_extra = 48L)
    r <- scPcaSeparation(X, c("A", "A", "B", "B"), c("A", "B"))
    expect_identical(r$status, "not computed: too few common features (49)")
    expect_true(is.null(r$S))
    # a feature with a missing value is not common: 50 rows, one with an NA, gives 49
    X50 <- mk(c(0, 2, 10, 12))
    X50[2, 3] <- NA
    cm <- scCommon(X50)
    expect_equal(cm$n_features, 49L)
    expect_identical(scPcaSeparation(cm$a, c("A", "A", "B", "B"), c("A", "B"))$status,
                     "not computed: too few common features (49)")
})

test_that("one group, and a group with one sample: not computed", {
    X <- mk(c(0, 2, 10, 12))
    expect_identical(scPcaSeparation(X, rep("A", 4), c("A", "B"))$status, "not computed: one group")
    expect_identical(scPcaSeparation(X, c("A", "A", "A", "B"), c("A", "B"))$status,
                     "not computed: a group has one sample")
})

test_that("the baseline is recomputed on the samples the option retained and the ratios follow", {
    # an option that halves feature 1 against its baseline
    base <- mk(c(0, 2, 10, 12))
    opt <- mk(c(0, 1, 5, 6))
    g <- stats::setNames(c("A", "A", "B", "B"), colnames(base))
    r <- scPcaOptionVsBaseline(opt, base, g, c("A", "B"), k = 1L)
    expect_equal(r$ratios$D_w, 0.5, tolerance = 1e-8)
    expect_equal(r$ratios$D_b_primary, 0.5, tolerance = 1e-8)
    expect_equal(r$ratios$S, 1, tolerance = 1e-8)
    # option S_df = 5 / 1 = 5 (k = 1); baseline S_df (k = 0) = 10 / sqrt(2)
    expect_equal(r$ratios$S_df, 5 / (10 / sqrt(2)), tolerance = 1e-8)
    expect_identical(unname(r$ratios$words[["D_w"]]), "tighter")
    expect_identical(unname(r$ratios$words[["D_b"]]), "not further apart")
    # an option that retained 7 of 8 samples: the baseline is the 7-sample baseline, not the 8-sample one
    v <- c(0, 2, 4, 6, 10, 12, 14, 16)
    full <- mk(v)
    gg <- stats::setNames(rep(c("A", "B"), each = 4), colnames(full))
    kept <- full[, -4, drop = FALSE]
    r7 <- scPcaOptionVsBaseline(kept, full, gg, c("A", "B"))
    expect_equal(r7$baseline$n, 7L)
    expect_equal(r7$baseline$D_w, sqrt(28 / 5), tolerance = 1e-8)   # SSW 8 + 20, n - G = 5
    expect_equal(r7$ratios$D_w, 1, tolerance = 1e-8)
    expect_false(isTRUE(all.equal(r7$baseline$D_w, sqrt(40 / 6))))
})

test_that("sign rule and the shared half range", {
    sc <- matrix(c(-5, -4, 4, 5), ncol = 1L)
    flipped <- scFlipSigns(sc, c("A", "A", "B", "B"), c("A", "B"))
    expect_equal(as.vector(flipped), c(5, 4, -4, -5))
    expect_equal(scPcaHalfRange(list(a = matrix(c(1, -3, 2, 0.5), 2L), b = matrix(c(0.5, 0.1), 2L))), 1.05 * 3)
})
