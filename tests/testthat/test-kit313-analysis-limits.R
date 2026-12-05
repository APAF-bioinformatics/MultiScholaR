# KIT-313 5.3 analysis script (docs/qa/workflow-execution/kit/kit-313/analysis/k313_limits.R): fixtures with answers known by
# construction. No package function is called; the script is sourced into its own environment.

kitScript <- function() testthat::test_path("../../docs/qa/workflow-execution/kit/kit-313/analysis/k313_limits.R")

kitEnv <- function() {
    testthat::skip_if_not(file.exists(kitScript()), "analysis script not in this tree")
    env <- new.env(parent = globalenv())
    sys.source(kitScript(), envir = env, keep.source = FALSE)
    env
}

kitCells <- c("C0", "C1", "C2", "C3", "C4", "C5", "C6", "C7", "S1", "S2", "S3", "S4", "S5", "G4", "G6", "H65", "X9")

# rows in the form of k313ReadRuns' result; one block of runs of one arm of one cell
kitArm <- function(sim, cell, run, arm, joint = NA_real_, power = 0.8, k = 2L, status = "ok", fdp = 0.05, n_calls = 10,
                   null_p05 = 0.05, null_p01 = 0.01, n_controls = 100, check_bound = 0.9, subset = "full") {
    data.frame(sim = sim, cell = cell, run = run, seed = 100000L + 10000L * match(cell, kitCells) + run, arm = arm,
        subset = subset, status = status, k = k, n_calls = n_calls, null_p05 = null_p05, null_p01 = null_p01, fdp = fdp,
        power = power, n_controls = n_controls, joint_corr = joint, check_bound = check_bound, stringsAsFactors = FALSE)
}

SHARE_ARMS <- c("31", "32", "33", "34")

# Stratum A (S3, 6 per group, 2 groups, k = 2). Null seeds C0 runs 1..n_null, value i / 2000 in all four shares. Failing
# seeds C5 runs 1..n_fail, value (800 + 10 j) / 2000; arm 31 fails every seed, arms 32 to 34 fail seeds j <= 50 only.
# Answers: warn_above = 900 / 2000 (false alarm 100 / 1000, detection 210 / 250, a tie with failing seed j = 10);
# refuse_above = 975 / 2000 (false refusals 25 / 1000).
kitStratumA <- function(n_null = 1000L, n_fail = 100L, noise = TRUE) {
    i <- seq_len(n_null)
    j <- seq_len(n_fail)
    parts <- c(
        lapply(SHARE_ARMS, \(a) kitArm("S3", "C0", i, a, joint = i / 2000)),
        lapply(SHARE_ARMS, \(a) kitArm("S3", "C5", j, a, joint = (800 + 10 * j) / 2000,
            power = if (a == "31") 0.1 else ifelse(j <= 50, 0.1, 0.7))),
        list(kitArm("S3", "C5", j, "2", power = 0.8), kitArm("S3", "C0", i, "2", power = 0.8)))
    if (noise) {
        parts <- c(parts, list(
            kitArm("S3", "C0", 1:5, "31", joint = 0.99, status = "refused"),
            kitArm("S3", "C0", 1:5, "32", joint = 0.99, k = 0L),
            kitArm("S3", "C0", 1:5, "33", joint = NA_real_),
            kitArm("S3", "C0", 1:5, "34", joint = 0.99, subset = "complete"),
            kitArm("S3", "C6", 1:5, "31", joint = 0.99),
            kitArm("S3", "C5", 1:5, "23", joint = 0.99, power = 0.1)))
    }
    do.call(rbind, parts)
}

kitPrepare <- function(k, rows) k$k313Prepare(rows)

test_that("warning and refusal bounds of the planted stratum equal the construction (T-A)", {
    k <- kitEnv()
    strata <- k$k313Strata(k$k313ShareRuns(kitPrepare(k, kitStratumA())))
    expect_equal(nrow(strata), 1L)
    expect_identical(strata$warn_above, 900 / 2000)
    expect_equal(strata$warn_false_alarm, 0.1)
    expect_equal(strata$warn_detection, 210 / 250)
    expect_identical(strata$refuse_above, 975 / 2000)
    expect_equal(strata$refuse_false_refusal, 0.025)
    expect_equal(strata$refuse_detection, 182 / 250)
    expect_equal(c(strata$null_seeds, strata$failing_seeds, strata$failing_runs, strata$nonfailing_failing_eligible_runs),
        c(1000L, 100L, 250L, 150L))
    expect_identical(strata$domain, "warning_and_refusal")
    expect_equal(c(strata$samples_per_group, strata$groups, strata$k), c(6L, 2L, 2L))
})

test_that("minimums count distinct seeds: 100 failing seeds and 1,000 null seeds are enough, one fewer is not", {
    k <- kitEnv()
    strata <- \(...) k$k313Strata(k$k313ShareRuns(kitPrepare(k, kitStratumA(...))))
    few_failing <- strata(n_fail = 99L)
    expect_true(is.na(few_failing$warn_above))
    expect_match(few_failing$warn_reason, "failing seeds")
    expect_identical(few_failing$refuse_above, 975 / 2000)
    few_null <- strata(n_null = 999L)
    expect_true(is.na(few_null$refuse_above))
    expect_match(few_null$refuse_reason, "assumption-holding seeds")
    expect_equal(few_null$null_seeds, 999L)
    expect_equal(few_null$null_runs, 999L * 4L)   # runs are share-runs, seeds are data sets
})

test_that("a bound that fits the false-alarm mark but not the detection mark gives no warning domain", {
    k <- kitEnv()
    rows <- kitStratumA()
    low <- rows$cell == "C5" & rows$arm %in% SHARE_ARMS
    rows$joint_corr[low] <- 0.2            # failing runs sit below every null quantile
    strata <- k$k313Strata(k$k313ShareRuns(kitPrepare(k, rows)))
    expect_true(is.na(strata$warn_above))
    expect_match(strata$warn_reason, "no value meets both")
    expect_identical(strata$domain, "refusal_only")
    expect_identical(strata$refuse_above, 975 / 2000)
})

test_that("a seed counts as failing when one share-run fails; the 80 percent is over failing share-runs (U-06)", {
    k <- kitEnv()
    runs <- k$k313ShareRuns(kitPrepare(k, kitStratumA()))
    expect_equal(sum(runs$failing & runs$arm == "31"), 100L)
    expect_equal(sum(runs$failing & runs$arm == "34"), 50L)
    expect_equal(length(unique(runs$seed[runs$failing])), 100L)
    expect_false(any(runs$failing[runs$class == "assumption_holding"]))
})

test_that("noise rows (not ok, k = 0, NA statistic, complete subset, arm 23, not-used cell) change nothing", {
    k <- kitEnv()
    with_noise <- k$k313Strata(k$k313ShareRuns(kitPrepare(k, kitStratumA(noise = TRUE))))
    without <- k$k313Strata(k$k313ShareRuns(kitPrepare(k, kitStratumA(noise = FALSE))))
    expect_identical(with_noise, without)
})

test_that("a refusal-only stratum (4 groups, 3 per group, k = 3) has refuse_above and no warn_above", {
    k <- kitEnv()
    i <- 1:1500
    rows <- do.call(rbind, lapply(SHARE_ARMS, \(a) kitArm("S1", "G4", i, a, joint = i / 3000, k = 3L)))
    strata <- k$k313Strata(k$k313ShareRuns(kitPrepare(k, rows)))
    expect_equal(c(strata$samples_per_group, strata$groups, strata$k), c(3L, 4L, 3L))
    expect_true(is.na(strata$warn_above))
    expect_identical(strata$refuse_above, 1463 / 3000)     # 37 / 1500 = 2.47 percent; 38 / 1500 = 2.53 percent
    expect_identical(strata$domain, "refusal_only")
    expect_equal(strata$refuse_false_refusal, 37 / 1500)
})

test_that("tied values: a bound is an observed value and a run equal to the bound does not fire", {
    k <- kitEnv()
    rows <- do.call(rbind, lapply(SHARE_ARMS, \(a) kitArm("S2", "C2", 1:1000, a, joint = 0.3, k = 1L)))
    strata <- k$k313Strata(k$k313ShareRuns(kitPrepare(k, rows)))
    expect_identical(strata$refuse_above, 0.3)
    expect_equal(strata$refuse_false_refusal, 0)
    expect_true(is.na(strata$warn_above))
})

test_that("a stratum below the minimum has neither bound and no row in the limits table; empty input gives the schema", {
    k <- kitEnv()
    rows <- do.call(rbind, lapply(SHARE_ARMS, \(a) kitArm("S1", "C1", 1:500, a, joint = (1:500) / 1000, k = 1L)))
    strata <- k$k313Strata(k$k313ShareRuns(kitPrepare(k, rows)))
    expect_identical(strata$domain, "none")
    limits <- k$k313LimitsTable(strata, "RUN")
    expect_equal(nrow(limits), 0L)
    expect_identical(names(limits), k$K313_LIMITS_COLUMNS)
    expect_null(k$k313Strata(k$k313ShareRuns(kitPrepare(k, kitArm("S1", "C1", 1:3, "1")))))
    expect_identical(names(k$k313LimitsTable(NULL, "RUN")), k$K313_LIMITS_COLUMNS)
})

test_that("the limits table carries omic, estimator, one row per stratum and both outcomes pending", {
    k <- kitEnv()
    i <- 1:1500
    rows <- rbind(kitStratumA(),
        do.call(rbind, lapply(SHARE_ARMS, \(a) kitArm("S1", "G4", i, a, joint = i / 3000, k = 3L))),
        do.call(rbind, lapply(SHARE_ARMS, \(a) kitArm("S4", "C0", 1:1000, a, joint = (1:1000) / 1000, k = 1L))))
    strata <- k$k313Strata(k$k313ShareRuns(kitPrepare(k, rows)))
    limits <- k$k313LimitsTable(strata, "RUN-1")
    expect_equal(nrow(limits), 4L)                      # S1 G4, S3 A, S4 for lipidomics and metabolomics
    expect_setequal(limits$omic, c("proteomics", "transcriptomics", "lipidomics", "metabolomics"))
    expect_identical(limits$estimator[limits$omic == "transcriptomics"], "RUVs")
    expect_identical(limits$estimator[limits$omic == "proteomics"], "RUV-III")
    a <- limits[limits$omic == "transcriptomics", ]
    expect_identical(c(a$warn_above, a$refuse_above), c(900 / 2000, 975 / 2000))
    expect_identical(a$warn_acceptance_outcome, "pending")
    expect_identical(a$setting_run, "RUN-1")
    expect_true(is.na(a$acceptance_run))
    g4 <- limits[limits$omic == "proteomics", ]
    expect_true(is.na(g4$warn_above) && is.na(g4$warn_acceptance_outcome))
    expect_true(all(limits$refuse_above >= limits$warn_above | is.na(limits$warn_above)))
})

test_that("brute force agrees with the bounds on random strata with ties, and warn <= refuse", {
    k <- kitEnv()
    set.seed(20261205)
    for (rep in 1:20) {
        null <- round(stats::runif(1200), 3)
        failing <- round(stats::rbeta(150, if (rep %% 2L) 25 else 5, if (rep %% 2L) 1 else 2), 3)
        warn <- k$k313WarnBound(null, failing, failing_seeds = 120L)
        candidates <- sort(unique(c(null, failing)))
        ok <- vapply(candidates, \(b) mean(null > b) <= 0.10 + 1e-9 && mean(failing > b) >= 0.80 - 1e-9, logical(1L))
        expect_identical(warn$bound, if (any(ok)) candidates[which(ok)[1L]] else NA_real_)
        refuse <- k$k313RefuseBound(null, 1200L, warn$bound)
        observed <- sort(unique(null))
        ok_refuse <- vapply(observed, \(b) mean(null > b) <= 0.025 + 1e-9, logical(1L))
        expected <- observed[which(ok_refuse)[1L]]
        if (!is.na(warn$bound)) expected <- max(expected, warn$bound)
        expect_identical(refuse$bound, expected)
        if (!is.na(warn$bound)) expect_gte(refuse$bound, warn$bound)
    }
})

test_that("unknown cells stop the analysis, the not-used cell is dropped, the held-out cell is classed assumption-holding", {
    k <- kitEnv()
    expect_error(k$k313Prepare(kitArm("S3", "X9", 1:3, "31", joint = 0.5)), class = "k313_unknown_cell")
    prepared <- k$k313Prepare(rbind(kitArm("S3", "C6", 1:3, "31", joint = 0.5), kitArm("S3", "S5", 1:3, "31", joint = 0.5)))
    expect_identical(unique(prepared$cell), "S5")
    expect_identical(unique(prepared$class), "assumption_holding")
    expect_equal(c(unique(prepared$samples_per_group), unique(prepared$groups)), c(6L, 2L))
    g <- k$k313Prepare(kitArm("S3", "G6", 1:2, "31", joint = 0.5))
    expect_equal(c(g$samples_per_group[1L], g$groups[1L]), c(3L, 6L))
})

test_that("seed ranges: setting 1-1,000, acceptance 1,001-1,500, held-out 1-500, single-cell strata 1..S and S+1..S+A", {
    k <- kitEnv()
    prep <- \(cell, run) k$k313Prepare(kitArm("S3", cell, run, "31", joint = 0.5))
    expect_silent(k$k313CheckSeedRanges(prep("C0", c(1L, 1000L)), "setting"))
    expect_error(k$k313CheckSeedRanges(prep("C0", 1001L), "setting"), class = "k313_seed_range")
    expect_silent(k$k313CheckSeedRanges(prep("C0", c(1001L, 1500L)), "acceptance"))
    expect_error(k$k313CheckSeedRanges(prep("C0", 1000L), "acceptance"), class = "k313_seed_range")
    expect_error(k$k313CheckSeedRanges(prep("C0", 9001L), "setting"), class = "k313_seed_range")
    expect_error(k$k313CheckSeedRanges(prep("S5", 1L), "setting"), class = "k313_seed_range")
    expect_silent(k$k313CheckSeedRanges(prep("S5", c(1L, 500L)), "acceptance"))
    expect_error(k$k313CheckSeedRanges(prep("S5", 501L), "acceptance"), class = "k313_seed_range")
    expect_error(k$k313CheckSeedRanges(prep("G4", 1L), "setting"), class = "k313_seed_range")
    expect_silent(k$k313CheckSeedRanges(prep("G4", c(1L, 1500L)), "setting", 1500L, 500L))
    expect_error(k$k313CheckSeedRanges(prep("G4", 1501L), "setting", 1500L, 500L), class = "k313_seed_range")
    expect_silent(k$k313CheckSeedRanges(prep("G4", c(1501L, 2000L)), "acceptance", 1500L, 500L))
})

test_that("the null quantile by samples per group is reported with the rise flag, two-group strata only", {
    k <- kitEnv()
    mk <- \(spg_cell, scale) kitArm("S3", spg_cell, 1:100, "31", joint = (1:100) * scale, k = 2L)
    falling <- k$k313NullQuantiles(k$k313ShareRuns(k$k313Prepare(rbind(mk("S1", 0.01), mk("C0", 0.005)))))   # 3 and 6 per group
    expect_equal(falling$samples_per_group, c(3L, 6L))
    expect_equal(falling$quantile_975, c(0.98, 0.49))
    expect_false(any(falling$rises))
    rising <- k$k313NullQuantiles(k$k313ShareRuns(k$k313Prepare(rbind(mk("S1", 0.005), mk("C0", 0.01)))))
    expect_true(all(rising$rises))
    four <- k$k313NullQuantiles(k$k313ShareRuns(k$k313Prepare(mk("G4", 0.01))))
    expect_null(four)
})

# --- share selection --------------------------------------------------------------------------------------------------

kitMeasure <- function(cell, arm, fdp = 0.05, power = 0.8, any_call = 0, n = 20L) {
    kitArm("S3", cell, seq_len(n), arm, fdp = fdp, power = power, n_calls = ifelse(seq_len(n) <= any_call * n, 10, 0))
}
kitShareRows <- function(fdp, power3 = rep(0.8, 5L), any4 = rep(0, 5L)) {
    arms <- c("7", "31", "32", "33", "34")
    do.call(rbind, lapply(seq_along(arms), \(a) rbind(
        kitMeasure("C0", arms[a], fdp = fdp[a]),
        kitMeasure("C3", arms[a], fdp = fdp[a], power = power3[a]),
        kitMeasure("C4", arms[a], fdp = fdp[a], any_call = any4[a]))))
}

test_that("share selection takes the largest share not worse than arm 7 and the 0.75 arm by more than the margin", {
    k <- kitEnv()
    select <- \(rows) k$k313SelectShare(k$k313Prepare(rows), "S3")
    lower <- select(kitShareRows(fdp = c(0.05, 0.10, 0.06, 0.06, 0.06), power3 = c(0.8, 0.8, 0.78, 0.70, 0.78)))
    expect_equal(lower$selected, 0.5)
    expect_true(lower$summary$cap_shipped)
    # 0.25 fails by value: power loss in C3 of 0.10 against the 0.75 arm (margin 0.05)
    third <- lower$table[lower$table$share == 0.25 & lower$table$worse, ]
    expect_identical(unique(third$rule), "5")
    expect_equal(unique(third$diff), 0.8 - 0.7, tolerance = 1e-9)
    none <- select(kitShareRows(fdp = c(0.05, 0.10, 0.10, 0.10, 0.10)))
    expect_true(is.na(none$selected))
    expect_match(none$outcome, "ship 0.75")
    kept <- select(kitShareRows(fdp = rep(0.05, 5L)))
    expect_equal(kept$selected, 0.75)
    expect_false(kept$summary$cap_shipped)
    # a difference of exactly the margin (0.07 against 0.05 at margin 0.02) is not worse
    edge <- select(kitShareRows(fdp = c(0.05, 0.07, 0.07, 0.07, 0.07)))
    expect_equal(edge$selected, 0.75)
})

test_that("rule 7 (C4 any-call share) and the stress cells (S2, C5, H65) against arm 7 count", {
    k <- kitEnv()
    # arm 31 gives a call in 5 percent of the C4 runs: 0.05 - 0 > 0.02 against arm 7, so 0.75 fails by rule 7
    rule7 <- k$k313SelectShare(k$k313Prepare(kitShareRows(fdp = rep(0.05, 5L), any4 = c(0, 0.05, 0, 0, 0))), "S3")
    expect_equal(rule7$selected, 0.5)
    expect_identical(unique(rule7$table$rule[rule7$table$share == 0.75 & rule7$table$worse]), "7")
    # a mean FDP of 0.10 against arm 7's 0.05 in S2 fails 0.75 by the stress rule alone
    stress <- rbind(kitShareRows(fdp = rep(0.05, 5L)), kitMeasure("S2", "7"), kitMeasure("S2", "31", fdp = 0.10),
        kitMeasure("S2", "32"), kitMeasure("S2", "33"), kitMeasure("S2", "34"))
    selected <- k$k313SelectShare(k$k313Prepare(stress), "S3")
    expect_equal(selected$selected, 0.5)
    expect_identical(unique(selected$table$rule[selected$table$share == 0.75 & selected$table$worse]), "S-fdp")
})

test_that("a share the rules cannot evaluate does not qualify", {
    k <- kitEnv()
    only <- k$k313SelectShare(k$k313Prepare(kitMeasure("C0", "31")), "S3")
    expect_true(is.na(only$selected))
})

# --- floor ------------------------------------------------------------------------------------------------------------

kitFloorRows <- function(sim = "S4", bad41 = 2L, bad42 = 1L, bad43 = 0L, call42 = 0, kmax = 2L, narrow_controls = 15) {
    joint <- \(bad) c(rep(0.9, bad), rep(0.1, 40L - bad))
    arm <- \(a, cell, bad, n_controls, call = 0) kitArm(sim, cell, 1:40, a, joint = joint(bad), n_controls = n_controls,
        n_calls = ifelse(1:40 <= call * 40, 10, 0))
    cells <- c("C0", "C4", "S1")
    parts <- unlist(lapply(cells, \(cell) list(
        arm("34", cell, 0L, narrow_controls), arm("41", cell, bad41, 20), arm("42", cell, bad42, 50, if (cell == "C4") call42 else 0),
        arm("43", cell, bad43, 100), arm("7", cell, 0L, 100), arm("31", cell, 0L, 100))), recursive = FALSE)
    parts <- c(parts, list(kitArm(sim, "C0", 41L, "31", joint = 0.1, k = kmax)))
    do.call(rbind, parts)
}
kitFloorStrata <- function(sim = "S4") data.frame(sim = sim, samples_per_group = 6L, groups = 2L, k = 2L, refuse_above = 0.5)

test_that("floor: smallest floor with false refusals at most 2.5 percent (2 / 80 passes, 4 / 80 fails) and rule 7 met", {
    k <- kitEnv()
    floor <- \(...) k$k313SelectFloor(k$k313Prepare(kitFloorRows(...)), "S4", kitFloorStrata())
    expect_equal(floor()$floor, 50L)
    expect_equal(floor()$table$false_refusal, c(4 / 80, 2 / 80, 0))
    expect_equal(floor(call42 = 0.2)$floor, 100L)       # arm 42's any-call share in C4 is 0.2 above arm 7's
    expect_equal(floor(kmax = 60L)$floor, 100L)         # never below the largest k + 1 seen (61)
    expect_equal(floor(bad43 = 5L)$floor, 50L)
    expect_true(is.na(floor(bad43 = 5L, bad42 = 5L)$floor))
})

test_that("floor: S1 only for floors that bind, other simulators not evaluated", {
    k <- kitEnv()
    bind <- k$k313SelectFloor(k$k313Prepare(kitFloorRows(sim = "S1")), "S1", kitFloorStrata("S1"))
    expect_equal(bind$floor, 50L)
    nobind <- k$k313SelectFloor(k$k313Prepare(kitFloorRows(sim = "S1", narrow_controls = 100)), "S1", kitFloorStrata("S1"))
    expect_true(is.na(nobind$floor))
    other <- k$k313SelectFloor(k$k313Prepare(kitFloorRows(sim = "S2")), "S2", kitFloorStrata("S2"))
    expect_true(is.na(other$floor))
    expect_match(other$outcome, "not evaluated")
})

# --- acceptance -------------------------------------------------------------------------------------------------------

kitAcceptRows <- function(high = 25L, n_null = 500L, fail_high = 80L) {
    null <- c(rep(0.9, high), rep(0.1, n_null - high))
    runs <- 1000L + seq_len(n_null)
    failing_runs <- 1000L + 1:100
    rbind(kitArm("S3", "C0", runs, "31", joint = null), kitArm("S3", "C0", runs, "32", joint = 0.9),
        kitArm("S3", "C5", failing_runs, "31", joint = c(rep(0.9, fail_high), rep(0.1, 100L - fail_high)), power = 0.1),
        kitArm("S3", "C5", failing_runs, "2", power = 0.8))
}
kitLimit <- data.frame(omic = "transcriptomics", samples_per_group = 6L, groups = 2L, k = 2L, warn_above = 0.45,
    refuse_above = 0.4875, stringsAsFactors = FALSE)

test_that("acceptance: the point estimate decides at the marks (5 percent refusal, 80 percent detection, 500 seeds)", {
    k <- kitEnv()
    judge <- \(final = 0.75, ...) {
        runs <- k$k313ShareRuns(k$k313Prepare(kitAcceptRows(...)))
        k$k313AcceptRow(kitLimit, runs, "S3", final)
    }
    pass <- judge()
    expect_identical(pass$outcomes$refuse, "accepted")                  # 25 / 500 = 0.05 exactly
    expect_identical(pass$outcomes$warn, "accepted")                    # 80 / 100 = 0.8 exactly, false alarm 0.05
    expect_equal(pass$detail$false_refusal, 0.05)
    expect_equal(pass$detail$warn_detection, 0.8)
    expect_equal(pass$detail$false_refusal_pooled_shares, 525 / 1000)    # arm 32 (all above) is reported, not judged
    expect_match(pass$detail$false_refusal_ci, "^[0-9.e-]+ [0-9.e-]+$")
    expect_identical(judge(high = 26L)$outcomes$refuse, "rejected")      # 26 / 500 = 0.052
    expect_identical(judge(n_null = 499L)$outcomes$refuse, "not_assessed")
    expect_identical(judge(fail_high = 79L)$outcomes$warn, "rejected")
    expect_identical(judge(final = 0.5)$outcomes$refuse, "rejected")     # judged on the selected share's runs (arm 32)
    expect_identical(judge(final = 0.5)$outcomes$warn, "not_assessed")   # no failing runs of that arm
})

test_that("held-out and setting-cell acceptance runs both feed the assumption-holding pool", {
    k <- kitEnv()
    rows <- rbind(kitAcceptRows(high = 0L, n_null = 250L, fail_high = 100L),
        kitArm("S3", "S5", 1:250, "31", joint = 0.1))
    runs <- k$k313ShareRuns(k$k313Prepare(rows))
    judged <- k$k313AcceptRow(kitLimit, runs, "S3", 0.75)
    expect_equal(judged$detail$null_seeds, 500L)
    expect_identical(judged$outcomes$refuse, "accepted")
})

# --- the limits file, its sha256 and the command line ----------------------------------------------------------------

kitWriteRuns <- function(dir, rows) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    names(rows)[names(rows) == "sim"] <- "simulator"
    utils::write.table(rows, file.path(dir, "s3-runs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

test_that("set and accept run from the command line; the limits file is frozen by its sha256", {
    k <- kitEnv()
    work <- tempfile("k313-")
    dir.create(work)
    rscript <- file.path(R.home("bin"), "Rscript")
    kitWriteRuns(file.path(work, "setting"), kitStratumA())
    kitWriteRuns(file.path(work, "acceptance"), kitAcceptRows())
    out <- system2(rscript, c(shQuote(kitScript()), "set", shQuote(file.path(work, "out-set")), "RUN-SET",
        shQuote(file.path(work, "setting"))), stdout = TRUE, stderr = TRUE)
    expect_null(attr(out, "status"), info = paste(out, collapse = "\n"))
    limits_file <- file.path(work, "out-set", "k313-limits.tsv")
    expect_true(all(file.exists(limits_file, paste0(limits_file, ".sha256"), file.path(work, "out-set", "k313-selection.tsv"),
        file.path(work, "out-set", "k313-strata.tsv"))))
    limits <- utils::read.delim(limits_file, stringsAsFactors = FALSE)
    expect_identical(names(limits), k$K313_LIMITS_COLUMNS)
    expect_equal(nrow(limits), 1L)
    expect_identical(c(limits$warn_above, limits$refuse_above), c(900 / 2000, 975 / 2000))
    expect_identical(sub(" .*$", "", readLines(paste0(limits_file, ".sha256"))), digest::digest(file = limits_file, algo = "sha256", serialize = FALSE))
    # a limits file changed after the commit is refused at acceptance
    tampered <- file.path(work, "tampered")
    dir.create(tampered)
    file.copy(c(limits_file, paste0(limits_file, ".sha256")), tampered)
    lines <- readLines(file.path(tampered, "k313-limits.tsv"))
    writeLines(sub("0.4875", "0.9", lines, fixed = TRUE), file.path(tampered, "k313-limits.tsv"))
    expect_error(k$k313AcceptLimits(file.path(tampered, "k313-limits.tsv"), file.path(work, "out-set", "k313-selection.tsv"),
        file.path(work, "acceptance"), file.path(work, "out-bad"), "RUN-ACC"), class = "k313_limits_changed")
    out <- system2(rscript, c(shQuote(kitScript()), "accept", shQuote(file.path(work, "out-acc")), "RUN-ACC", shQuote(limits_file),
        shQuote(file.path(work, "out-set", "k313-selection.tsv")), shQuote(file.path(work, "acceptance"))), stdout = TRUE, stderr = TRUE)
    expect_null(attr(out, "status"), info = paste(out, collapse = "\n"))
    accepted <- utils::read.delim(file.path(work, "out-acc", "k313-limits-accepted.tsv"), stringsAsFactors = FALSE)
    expect_identical(accepted$warn_acceptance_outcome, "accepted")
    expect_identical(accepted$refuse_acceptance_outcome, "accepted")
    expect_identical(accepted$acceptance_run, "RUN-ACC")
    expect_identical(c(accepted$warn_above, accepted$refuse_above), c(limits$warn_above, limits$refuse_above))
    expect_true(file.exists(file.path(work, "out-acc", "k313-limits-accepted.tsv.sha256")))
})
