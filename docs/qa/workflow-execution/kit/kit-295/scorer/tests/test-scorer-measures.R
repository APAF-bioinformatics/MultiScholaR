# KIT-295 scorer: known-answer tests of the companions (6.3) and the six further measures (6.4.2 to 6.4.6), plus the
# figure rules that are computations (9). Hand computed answers. Needs K295_ROOT.
root <- Sys.getenv("K295_ROOT")
if (!nzchar(root)) root <- "."
source(file.path(root, "docs/qa/workflow-execution/kit/kit-295/scorer/scorer-lib.R"))

test_that("Lin's concordance uses divisor n; Pearson and Spearman over the features both tested", {
    expect_equal(scLinCcc(c(1, 2, 3), c(1, 2, 3)), 1)
    expect_equal(scLinCcc(c(1, 2, 3), c(2, 3, 4)), 4 / 7, tolerance = 1e-12)
    expect_equal(scLinCcc(c(1, 2, 3), c(3, 2, 1)), -1, tolerance = 1e-12)
    a <- c(f1 = 1, f2 = 2, f3 = 3, f4 = 5)
    b <- c(f1 = 2, f2 = 3, f3 = 4, f9 = 7)
    r <- scConcordance(a, b)
    expect_equal(r$n, 3L)
    expect_equal(r$pearson, 1)
    expect_equal(r$spearman, 1)
    expect_equal(r$ccc, 4 / 7, tolerance = 1e-12)
    expect_match(scConcordance(c(f1 = 1, f2 = 2), c(f1 = 1, f2 = 2))$status, "^not computed")
})

test_that("pairs of units: the pair table says whether a pair shares nothing", {
    u <- list(a = c(f1 = 1, f2 = 2, f3 = 3), b = c(f1 = 1, f2 = 2, f3 = 3), c = c(f1 = 3, f2 = 2, f3 = 1))
    sh <- matrix(FALSE, 3, 3, dimnames = list(names(u), names(u)))
    sh["a", "b"] <- sh["b", "a"] <- TRUE
    p <- scPairConcordance(u, sh)
    expect_equal(nrow(p), 3L)
    expect_identical(p$shares_nothing[p$unit_a == "a" & p$unit_b == "b"], FALSE)
    expect_identical(p$shares_nothing[p$unit_a == "a" & p$unit_b == "c"], TRUE)
    expect_equal(p$pearson[p$unit_a == "a" & p$unit_b == "c"], -1)
})

test_that("leave-one-out RLE: the sample is not part of its own reference", {
    X <- matrix(rep(c(1, 2, 6), times = 3), nrow = 3, byrow = TRUE, dimnames = list(NULL, c("s1", "s2", "s3")))
    r <- scRle(X, c("A", "A", "A"))
    expect_equal(r$per_sample$median, c(-3, -1.5, 4.5))
    expect_equal(r$per_sample$iqr, c(0, 0, 0))
    expect_equal(r$abs_median, 3)
    expect_true(all(r$per_sample$median != 0))
    single <- scRle(X, c("A", "B", "C"))
    expect_match(single$status, "^not computed")
})

test_that("inverse Simpson index and the perfect-mixing value", {
    expect_equal(scInvSimpson(c(0.5, 0.5)), 2)
    expect_equal(scInvSimpson(c(0.9, 0.1)), 1 / 0.82)
    expect_equal(scInvSimpson(1), 1)
    expect_equal(scPerfectMixing(c("a", "a", "a", "b")), 1 / (0.75^2 + 0.25^2))
    expect_equal(scPerfectMixing(c("a", "b", "c", "a", "b", "c")), 3)
})

test_that("LISI weights have the requested perplexity", {
    p <- scLisiWeights(as.numeric(1:9), 3)
    expect_equal(sum(p), 1)
    expect_equal(exp(-sum(p * log(p))), 3, tolerance = 1e-4)
    expect_equal(scLisiWeights(c(0, 0, 0), 2), rep(1 / 3, 3))
})

test_that("LISI: separated labels give 1, a known tied neighbourhood gives 81/41, too few samples is not computed", {
    pos <- c(seq(0, 0.5, by = 0.1), 1000 + seq(0, 0.5, by = 0.1))
    far <- scLisi(matrix(pos, ncol = 1L), rep(c("a", "b"), each = 6L))
    expect_identical(far$status, "computed")
    expect_equal(far$perplexity, 3)
    expect_equal(far$k, 9)
    expect_equal(far$median, 1, tolerance = 1e-6)
    # all 12 samples at one point: uniform weights over the first 9 others (ties by index)
    tied <- scLisi(matrix(0, 12L, 2L), rep(c("a", "b"), 6L))
    expect_equal(tied$median, 81 / 41, tolerance = 1e-9)
    expect_equal(max(tied$per_sample), 81 / 41, tolerance = 1e-9)
    expect_equal(min(tied$per_sample), 81 / 41, tolerance = 1e-9)   # samples 10 to 12 also see samples 1 to 9
    expect_identical(scLisi(matrix(0, 11L, 2L), rep("a", 11L))$status, "not computed: too few samples")
})

test_that("silhouette width on points with a hand computed answer", {
    s <- scSilhouette(matrix(c(0, 1, 10, 11), ncol = 1L), c("a", "a", "b", "b"))
    expect_equal(s$per_sample, c(9.5 / 10.5, 8.5 / 9.5, 8.5 / 9.5, 9.5 / 10.5), tolerance = 1e-12)
    expect_equal(s$mean, (2 * 9.5 / 10.5 + 2 * 8.5 / 9.5) / 4, tolerance = 1e-12)
    expect_equal(scSilhouette(matrix(c(0, 1, 10), ncol = 1L), c("a", "b", "b"))$per_sample[[1L]], 0)
    expect_match(scSilhouette(matrix(1:4, ncol = 1L), rep("a", 4))$status, "^not computed")
})

test_that("batch eligibility: orders, aliasing and levels", {
    g <- c("A", "A", "B", "B")
    expect_identical(scBatchEligibility(g, c("1", "2", "1", "2")), "computed")
    expect_identical(scBatchEligibility(g, g), "not computable: batch aliased with group")
    expect_identical(scBatchEligibility(g, c(1, 2, 1, 2), type = "order"), "not computed: the nuisance is an order")
    expect_identical(scBatchEligibility(g, NULL, type = "none"), "no batch")
    expect_match(scBatchEligibility(g, c("1", "2", "3", "4")), "^not computed: a batch level has fewer")
})

# the 8-sample orthogonal design of the predictions: y = 3 g + 2 b + e, e = +1 -1 +1 -1 ...
g8 <- rep(c("A", "B"), each = 4L)
b8 <- c(1, 1, 2, 2, 1, 1, 2, 2)
y8 <- 3 * (g8 == "B") + 2 * (b8 == 2) + rep(c(1, -1), 4L)
Y8 <- matrix(rep(y8, each = 60L), nrow = 60L)
colnames(Y8) <- paste0("s", 1:8)

test_that("median partial R^2: nuisance 0.5, group 18/34; a W equal to the batch gives 0", {
    r <- scPartialR2(Y8, g8, nuisance = b8)
    expect_identical(r$status, "computed")
    expect_equal(r$nuisance_median, 0.5, tolerance = 1e-10)
    expect_equal(r$group_median, 18 / 34, tolerance = 1e-10)
    expect_equal(r$df_resid, 5)
    expect_equal(r$q, 1)
    expect_equal(r$chance, stats::qbeta(0.5, 0.5, 2.5))
    w <- scPartialR2(Y8, g8, nuisance = b8, W = matrix(as.numeric(b8 == 2), ncol = 1L))
    expect_equal(w$nuisance_median, 0, tolerance = 1e-10)
    none <- scPartialR2(Y8, g8, nuisance = NULL)
    expect_identical(none$nuisance_status, "no recorded nuisance factor")
    expect_equal(none$group_median, 18 / 34, tolerance = 1e-10)
})

test_that("no residual degrees of freedom is reported with the df", {
    Y <- matrix(rnorm(40), nrow = 10L)
    r <- scPartialR2(Y, c("A", "A", "B", "B"), nuisance = c("1", "2", "1", "2"))
    expect_identical(r$nuisance_status, "not computable: no residual degrees of freedom")
    expect_equal(r$df_resid, 1)
})

test_that("the chance level is the median of the Beta, the ticket's values", {
    # the ticket's values are rounded ("about"); the function is qbeta(0.5, q / 2, nu / 2) itself
    expect_equal(scChanceLevel(1, 11), stats::qbeta(0.5, 0.5, 5.5))
    expect_lt(abs(scChanceLevel(1, 11) - 0.041), 0.002)
    expect_lt(abs(scChanceLevel(1, 61) - 0.0075), 0.0005)
    expect_lt(abs(scChanceLevel(4, 41) - 0.076), 0.002)
    expect_lt(abs(scChanceLevel(20, 104) - 0.157), 0.002)
})

test_that("the sensitivity representation removes the fitted W and keeps the group term", {
    w <- c(-1.5, -0.5, 0.5, 1.5, 1.5, 0.5, -0.5, -1.5)
    a <- c(1, 2, 3)
    Y <- outer(a, as.numeric(g8 == "B")) + 3 * matrix(w, nrow = 3L, ncol = 8L, byrow = TRUE)
    colnames(Y) <- paste0("s", 1:8)
    s <- scSensitivity(Y, g8, matrix(w, ncol = 1L))
    expect_equal(unname(s), unname(outer(a, as.numeric(g8 == "B"))), tolerance = 1e-10)
    ruv <- data.frame(assay = "all", sample = rep(c("s1", "s2"), 2L), factor = rep(c("W1", "W2"), each = 2L),
                      w = c(1, 2, 3, 4), stringsAsFactors = FALSE)
    W <- scWFromRuv(ruv, "all", c("s2", "s1"))
    expect_equal(unname(W), matrix(c(2, 1, 4, 3), 2L, 2L))
})

test_that("p-value calibration: histogram, pi0 at its defaults, KS distance, null rates, control calls", {
    h <- scPHist(c(0, 0.049, 0.05, 0.5, 1, NA))
    expect_equal(sum(h), 5L)
    expect_equal(h[c(1, 2, 11, 20)], c(2L, 1L, 1L, 1L))
    p <- (seq_len(1000L) - 0.5) / 1000
    expect_true(requireNamespace("qvalue", quietly = TRUE))
    r <- scPi0(p)
    expect_identical(r$status, "computed")
    expect_equal(r$pi0, qvalue::pi0est(p)$pi0)
    expect_lte(r$pi0, 1)
    expect_equal(scPi0(c(p, NA, NA))$n, 1000L)
    expect_match(scPi0(stats::runif(50))$status, "^not computed: fewer than 100")
    expect_equal(scKs((1:10 - 0.5) / 10), 0.05, tolerance = 1e-12)
    expect_equal(scKs(rep(0.5, 10)), 0.5)
    expect_equal(scKsMean(list(c(0.1, 0.3, 0.5, 0.7, 0.9), c(0.2, 0.4, 0.6, 0.8, 1))), 0.1, tolerance = 1e-12)
    expect_equal(scNullRate(c(0.001, 0.02, 0.04, 0.2, 0.9, NA), 0.05), 3 / 5)
    expect_equal(scNullRate(c(0.001, 0.02, 0.04, 0.2, 0.9, NA), 0.01), 1 / 5)
    tested <- data.frame(key = c("a", "b", "c"), called = c(TRUE, FALSE, TRUE))
    cc <- scControlCalls(tested, c("a", "b"))
    expect_equal(c(cc$n_controls_tested, cc$n_calls, cc$share), c(2, 1, 0.5))
    expect_match(scControlCalls(tested, character())$status, "no control features")
    expect_match(scControlCalls(tested, "a", untested_by_design = TRUE)$status, "^not tested")
})

test_that("technical-replicate agreement: SD of replicates and the feature-centred correlation", {
    set.seed(11)
    rep_vals <- stats::rnorm(50)
    X <- cbind(r1 = rep_vals, r2 = rep_vals, r3 = rep_vals, x = stats::rnorm(50), y = stats::rnorm(50), z = stats::rnorm(50))
    tr <- scTechRep(X, c("r", "r", "r", "x", "y", "z"))
    expect_equal(tr$n_groups, 1L)
    expect_equal(tr$median_sd, 0)
    expect_equal(tr$median_pairwise_pearson, 1, tolerance = 1e-12)
    X2 <- cbind(a = 1:5, b = 2:6, c = 3:7)
    expect_equal(suppressWarnings(scTechRep(X2, c("g", "g", "g")))$median_sd, 1)
    expect_match(scTechRep(X2, c("a", "b", "c"))$status, "^not computed")
})

test_that("PVCA gating and the weighted mean", {
    X <- matrix(stats::rnorm(40 * 20), 40L)
    expect_match(scPvca(X, rep(c("A", "B"), 10), rep(1:4, 5))$status, "^not computed: n = 20 is below 24")
    X24 <- matrix(stats::rnorm(40 * 24), 40L)
    expect_match(scPvca(X24, rep(c("A", "B"), 12), rep(1:2, 12))$status, "fewer than three levels")
    expect_identical(scPvca(X24, rep(c("A", "B"), each = 12), c(rep(1:2, each = 6), rep(3L, 12)))$status,
                     "not computable: batch aliased with group")
    expect_equal(scPvcaCombine(rbind(c(1, 0, 0), c(0, 1, 0)), c(3, 1)), c(0.75, 0.25, 0))
    expect_true(requireNamespace("lme4", quietly = TRUE))
    set.seed(2)
    n <- 48L
    grp <- rep(c("A", "B"), each = 24L)
    bat <- rep(1:4, 12L)
    bat_eff <- c(0, 3, -3, 6)[bat]
    Xp <- t(vapply(1:200, function(i) bat_eff * stats::rnorm(1, 1, 0.1) + stats::rnorm(n, 0, 0.5), numeric(n)))
    colnames(Xp) <- paste0("s", 1:n)
    pv <- scPvca(Xp, grp, bat)
    expect_identical(pv$status, "computed")
    expect_equal(sum(pv$fractions), 1, tolerance = 1e-8)
    expect_gt(pv$fractions[["batch"]], 0.5)
})

test_that("agreement of two options and the call counts", {
    a <- data.frame(key = c("f1", "f2", "f3", "f4"), log2fc = c(1, -1, 2, 0.1), p = c(0.001, 0.001, 0.2, NA),
                    called = c(TRUE, TRUE, FALSE, FALSE), stringsAsFactors = FALSE)
    b <- data.frame(key = c("f1", "f2", "f3", "f5"), log2fc = c(1, 1, 2.5, 3), p = c(0.001, 0.001, 0.2, 0.001),
                    called = c(TRUE, TRUE, FALSE, TRUE), stringsAsFactors = FALSE)
    cl <- scCalls(a)
    expect_equal(c(cl$tested, cl$calls, cl$up, cl$down), c(3, 2, 1, 1))
    ag <- scAgreement(a, b)
    expect_equal(ag$n_both_tested, 3L)
    # signed calls a: f1+, f2-; b: f1+, f2+, f5+; shared f1+ -> 1 / 4
    expect_equal(ag$jaccard, 1 / 4)
})

test_that("subsample reproducibility, empty-draw conventions and the interval rule", {
    s <- scSubsample(c("a+", "b+", "c-"), c("a+", "b-", "d+"))
    expect_equal(c(s$jaccard, s$precision, s$recall), c(1 / 5, 1 / 3, 1 / 3))
    e <- scSubsample(character(), c("a+"))
    expect_equal(e$jaccard, 0)
    expect_true(is.na(e$precision))
    expect_equal(e$recall, 0)
    expect_true(e$precision_undefined)
    expect_equal(scSignedCalls(c("a", "b", "c"), c(1, -1, 2), c(TRUE, TRUE, FALSE)), c("a+", "b-"))
    ten <- scAcrossUnits(1:10)
    expect_identical(ten$basis, "p2.5-p97.5")
    expect_equal(c(ten$lower, ten$upper), c(1 + 0.025 * 9, 1 + 0.975 * 9))
    four <- scAcrossUnits(c(4, 1, 3, 2))
    expect_identical(four$basis, "min-max")
    expect_equal(c(four$lower, four$upper), c(1, 4))
    expect_match(scAcrossUnits(5)$status, "single run")
})

test_that("figure rules: exemplar, axis limits, 1-2-5 counts, pinning", {
    sets <- data.frame(set = c("A", "B", "C", "D"), n_samples = c(10, 20, 20, 20), stringsAsFactors = FALSE)
    sets$options <- I(list(c("x", "y", "z"), c("x", "y"), c("x", "y", "z"), c("x", "y", "z")))
    expect_identical(scExemplar(sets, c("x", "y", "z"))$set, "C")
    expect_identical(scExemplar(sets, c("x", "y", "z", "w"))$set, "C")
    expect_identical(scExemplar(sets, c("x", "y", "z", "w"))$rule, "fallback: most options")
    expect_identical(scExemplar(sets, c("x", "y", "z"), candidates = c("A", "B"))$set, "A")
    expect_equal(scAxisLimit(c(-1.3, 0.5), scAxisLadders$c), 2)
    expect_equal(scAxisLimit(c(0.02, 0.07), scAxisLadders$d), 0.1)
    expect_equal(scAxisLimit(0.3, scAxisLadders$d), 0.5)
    expect_true(is.na(scAxisLimit(5, scAxisLadders$c)))
    expect_equal(c(scNextOneTwoFive(7), scNextOneTwoFive(11), scNextOneTwoFive(26), scNextOneTwoFive(100),
                   scNextOneTwoFive(101), scNextOneTwoFive(0.4)), c(10, 20, 50, 100, 200, 1))
    expect_equal(scPin(5.2, 4), list(value = 4, off_scale = TRUE))
    expect_equal(scPin(-5, 4), list(value = -4, off_scale = TRUE))
    expect_equal(scPin(1, 4), list(value = 1, off_scale = FALSE))
})
