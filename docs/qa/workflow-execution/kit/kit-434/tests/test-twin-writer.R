# KIT-434 twin writer checks (run by tmt-twin-checks.R on the runner). Declared parameters here are test values, not the real unit's.
P <- list(n_hela = 300, n_ups = 20, mu_hela_mean = 20, mu_hela_sd = 2, mu_ups_mean = 19, mu_ups_sd = 1.5,
          sd_e = 0.15, sd_r = 0.8, sd_u = 0.10, sd_mix = 0.4, sd_sample = 0.15, p_pair_missing = 0.05, p_cell_missing = 0,
          loading_sd = 0.3, share_loaded = 0.5)
env <- twinPrepEnv(file.path(Sys.getenv("TWIN_ROOT"), "docs/qa/workflow-execution/kit/kit-162/prepare.R"))   # test_file changes the working directory
layout <- twinDefaultLayout()
hashes <- function(seed, p = P) {
    d <- tempfile("twin"); on.exit(unlink(d, recursive = TRUE))
    w <- twinWrite(twinSimulate(seed, p, layout), d, env, p)
    r <- w$record$sha256
    r[setdiff(names(r), "draw-record.json")]
}
test_that("two seeds give different data", {
    a <- hashes(20262001L); b <- hashes(20262002L)
    expect_false(identical(a[grepl("^mixture", names(a))], b[grepl("^mixture", names(b))]))
})
test_that("the same seed gives identical bytes", {
    a <- hashes(20262001L); b <- hashes(20262001L)
    expect_identical(a, b)
})
test_that("the layout is exactly 5 mixtures x 3 injections x 10 channels", {
    d <- tempfile("twin"); on.exit(unlink(d, recursive = TRUE))
    w <- twinWrite(twinSimulate(20262001L, P, layout), d, env, P)
    z <- utils::unzip(w$unit$files$search_results, list = TRUE)$Name
    expect_setequal(z, sprintf("mixture%d_run%d.tsv", rep(1:5, each = 3), rep(1:3, 5)))
    expect_length(z, 15L)
    tab <- utils::read.delim(file.path(dirname(w$unit$files$search_results), "rollup", "mixture3_run2.tsv"), check.names = FALSE)
    expect_equal(ncol(tab) - 1L, 10L)
    des <- w$unit$design
    expect_equal(nrow(des), 150L)
    expect_equal(dim(table(des$mixture, des$injection, des$channel)), c(5L, 3L, 10L))
    expect_true(all(table(des$mixture, des$injection, des$channel) == 1L))
    expect_equal(sort(unique(des$batch)), 1:15)
    expect_equal(length(unique(des$tech_rep_group)), 50L)
    expect_equal(sort(unique(des$group)), sort(c("L0125", "L05", "L0667", "L1", "Norm")))
    expect_true(all(des$group[des$channel %in% c("126", "131")] == "Norm"))
})
test_that("the truth tables match the declared null share", {
    d <- tempfile("twin"); on.exit(unlink(d, recursive = TRUE))
    w <- twinWrite(twinSimulate(20262001L, P, layout), d, env, P)
    expect_setequal(names(w$truth), c("L1-L05", "L0667-L05", "L1-L0667", "L05-L0125", "L0667-L0125", "L1-L0125"))
    for (tt in w$truth) {
        expect_equal(nrow(tt), P$n_hela + P$n_ups)
        expect_equal(mean(tt$class == "null"), P$n_hela / (P$n_hela + P$n_ups))
        expect_equal(sum(tt$class == "changed"), P$n_ups)
    }
    expect_equal(w$truth[["L1-L0125"]]$expected[w$truth[["L1-L0125"]]$ups][[1L]], log2(500 / 62.5))
})
ABS_HIST <- c(60, 5, 4, 3, 3, 2, 2, 2, 2, 2, 2, 2, 3, 3, 4, 5)   # absent injections per feature, k = 0..15
test_that("the two-moment estimator recovers the components from one large draw, and the old estimator misses sd_u", {
    # share_loaded = 0.01: the loaded (shared) part of the mixture effect has only five draws per data set, so sd_mix is checked on the idiosyncratic part
    big <- modifyList(P, list(n_hela = 20000, n_ups = 0, p_pair_missing = 0, share_loaded = 0.01))
    s <- twinSimulate(20262003L, big, layout)
    est <- twinEstimate(s$y, s$cols, rep(TRUE, nrow(s$y)))
    expect_lt(abs(est$sd_r - big$sd_r), 0.03)
    expect_lt(abs(est$sd_e - big$sd_e), 0.02)
    expect_lt(abs(est$sd_u - big$sd_u), 0.04)
    expect_lt(abs(est$sd_sample - big$sd_sample), 0.03)
    expect_lt(abs(est$sd_mix - big$sd_mix), 0.08)
    old <- twinEstimateOld(s$y, s$cols, rep(TRUE, nrow(s$y)))
    expect_lt(old$sd_u2_unfloored, 0)                       # sd_u^2 - sd_r^2/3 < 0: the shared run term hides the channel effect
    expect_gt(abs(old$sd_u - big$sd_u), 0.05)               # the repair is falsifiable: the old estimator misses
    declared_within <- (big$sd_u^2 - big$sd_r^2 / 3) / (big$sd_u^2 + 2 * big$sd_r^2 / 3 + big$sd_e^2)
    expect_lt(abs(est$rho_within_unit_implied - declared_within), 0.05)
})
test_that("the negative control: no channel and no run effect gives no correlation", {
    big <- modifyList(P, list(n_hela = 20000, n_ups = 0, p_pair_missing = 0, sd_u = 0, sd_r = 0, sd_e = 0.3))
    s <- twinSimulate(20262004L, big, layout)
    est <- twinEstimate(s$y, s$cols, rep(TRUE, nrow(s$y)))
    expect_lt(abs(est$rho_within_unit_implied), 0.05)
    expect_lt(est$sd_r, 0.05)
    expect_lt(est$sd_u, 0.05)
})
test_that("the estimator also recovers the components with whole-injection missingness", {
    big <- modifyList(P, list(n_hela = 20000, n_ups = 0, absent_hist = ABS_HIST))
    s <- twinSimulate(20262005L, big, layout)
    est <- twinEstimate(s$y, s$cols, rep(TRUE, nrow(s$y)))
    expect_lt(abs(est$sd_r - big$sd_r), 0.05)
    expect_lt(abs(est$sd_e - big$sd_e), 0.03)
    expect_lt(abs(est$sd_u - big$sd_u), 0.06)
})
test_that("the missingness histogram round-trips and absences are spread over the injections", {
    big <- modifyList(P, list(n_hela = 20000, n_ups = 0, absent_hist = ABS_HIST))
    s <- twinSimulate(20262006L, big, layout)
    h <- twinAbsentHist(s$y, s$cols)
    expect_lt(max(abs(h / sum(h) - ABS_HIST / sum(ABS_HIST))), 0.02)
    pairs <- vapply(split(seq_len(nrow(s$cols)), paste(s$cols$mixture, s$cols$injection)),
                    \(ix) rowSums(!is.na(s$y[, ix, drop = FALSE])) == 0L, logical(nrow(s$y)))
    expect_lt(max(abs(colMeans(pairs) - sum(0:15 * ABS_HIST) / sum(ABS_HIST) / 15)), 0.02)   # no injection is favoured
    expect_true(is.finite(twinPairAllAbsentShare(s$y, s$cols)))
})
