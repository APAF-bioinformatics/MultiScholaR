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
                   null_p05 = 0.05, null_p01 = 0.01, n_controls = 100, check_bound = 0.9, subset = "full",
                   k_pos = k, k_neg = k, joint_pos = joint, joint_neg = joint) {
    data.frame(sim = sim, cell = cell, run = run, seed = 100000L + 10000L * match(cell, kitCells) + run, arm = arm,
        subset = subset, status = status, k = k, n_calls = n_calls, null_p05 = null_p05, null_p01 = null_p01, fdp = fdp,
        power = power, n_controls = n_controls, joint_corr = joint, check_bound = check_bound, k_pos = k_pos, k_neg = k_neg,
        joint_corr_pos = joint_pos, joint_corr_neg = joint_neg, check_bound_pos = check_bound, check_bound_neg = check_bound,
        stringsAsFactors = FALSE)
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

test_that("a warning bound without a refusal domain is not shipped (A5): 999 null seeds and 100 failing seeds", {
    k <- kitEnv()
    one <- k$k313Strata(k$k313ShareRuns(kitPrepare(k, kitStratumA(n_null = 999L))))
    expect_true(is.na(one$warn_above))
    expect_true(is.na(one$refuse_above))
    expect_identical(one$warn_would_be, 900 / 2000)       # the bound the marks would give, reported
    expect_true(one$warn_outside_refusal_domain)
    expect_identical(one$domain, "none")
    expect_equal(nrow(k$k313LimitsTable(one, "RUN")), 0L)
    both <- k$k313Strata(k$k313ShareRuns(kitPrepare(k, kitStratumA())))
    expect_false(both$warn_outside_refusal_domain)
    expect_equal(both$nonfailing_above_warn, 1)           # V-04: the 150 non-failing failing-eligible runs all sit above 0.45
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

test_that("floor arms 41-43 do not enter the pool; failing needs a failing-eligible cell, arm 2 power above 0 and power below half of arm 2's", {
    k <- kitEnv()
    base <- k$k313Strata(k$k313ShareRuns(kitPrepare(k, kitStratumA(noise = FALSE))))
    floors <- do.call(rbind, lapply(c("41", "42", "43"), \(a) kitArm("S3", "C0", 1:1000, a, joint = 0.99)))
    expect_identical(k$k313Strata(k$k313ShareRuns(kitPrepare(k, rbind(kitStratumA(noise = FALSE), floors)))), base)
    low_null <- kitStratumA(noise = FALSE)
    low_null$power[low_null$cell == "C0" & low_null$arm %in% SHARE_ARMS] <- 0.1   # arm 2 power 0.8 in C0
    runs <- k$k313ShareRuns(kitPrepare(k, low_null))
    expect_false(any(runs$failing[runs$cell == "C0"]))
    zero <- kitStratumA(noise = FALSE)
    zero$power[zero$cell == "C5" & zero$arm == "2"] <- 0
    expect_false(any(k$k313ShareRuns(kitPrepare(k, zero))$failing))
    # arm 2 power 0.8: a share-run at exactly half (0.4) does not fail, a hair below does
    edge <- \(power) rbind(kitArm("S3", "C5", 1:3, "31", joint = 0.5, power = power), kitArm("S3", "C5", 1:3, "2", power = 0.8))
    expect_false(any(k$k313ShareRuns(kitPrepare(k, edge(0.4)))$failing))
    expect_true(all(k$k313ShareRuns(kitPrepare(k, edge(0.3999)))$failing))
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

kitSeeds <- data.frame(simulator = c("S3", "S3"), cell = c("G4", "G6"), S = c(1500L, 2100L), A = c(500L, 600L), stringsAsFactors = FALSE)

test_that("seed ranges: setting 1-1,000, acceptance 1,001-1,500, held-out 1-500, single-cell strata 1..S and S+1..S+A of their own row", {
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
    expect_error(k$k313CheckSeedRanges(prep("G4", 1L), "setting"), class = "k313_seed_range")      # no seed table row
    expect_silent(k$k313CheckSeedRanges(prep("G4", c(1L, 1500L)), "setting", kitSeeds))
    expect_error(k$k313CheckSeedRanges(prep("G4", 1501L), "setting", kitSeeds), class = "k313_seed_range")
    expect_silent(k$k313CheckSeedRanges(prep("G4", c(1501L, 2000L)), "acceptance", kitSeeds))
})

test_that("two single-cell strata with different S in one setting input pass; each is held to its own row (A1)", {
    k <- kitEnv()
    both <- k$k313Prepare(rbind(kitArm("S3", "G4", c(1L, 1500L), "31", joint = 0.5), kitArm("S3", "G6", c(1L, 2100L), "31", joint = 0.5)))
    expect_silent(k$k313CheckSeedRanges(both, "setting", kitSeeds))
    expect_error(k$k313CheckSeedRanges(k$k313Prepare(kitArm("S3", "G4", 1501L, "31", joint = 0.5)), "setting", kitSeeds), class = "k313_seed_range")
    expect_silent(k$k313CheckSeedRanges(k$k313Prepare(kitArm("S3", "G6", c(2101L, 2700L), "31", joint = 0.5)), "acceptance", kitSeeds))
    expect_error(k$k313CheckSeedRanges(k$k313Prepare(kitArm("S3", "G6", 1501L, "31", joint = 0.5)), "acceptance", kitSeeds), class = "k313_seed_range")
    # the same cell of another simulator has no row
    expect_error(k$k313CheckSeedRanges(k$k313Prepare(kitArm("S1", "G4", 1L, "31", joint = 0.5)), "setting", kitSeeds), class = "k313_seed_range")
})

test_that("the seed table is validated and its sha256 is the file's (A1)", {
    k <- kitEnv()
    write <- \(rows) { f <- tempfile(fileext = ".tsv"); writeLines(c("simulator\tcell\tS\tA", rows), f); f }
    good <- write(c("S3\tG4\t1500\t500", "S3\tG6\t2100\t600"))
    read <- k$k313ReadSeedTable(good)
    expect_equal(read$table$S, c(1500L, 2100L))
    expect_identical(read$sha256, digest::digest(file = good, algo = "sha256", serialize = FALSE))
    expect_error(k$k313ReadSeedTable(write("S3\tG4\t1550\t500")), class = "k313_seed_table")            # not in steps of 100
    expect_error(k$k313ReadSeedTable(write("S3\tG4\t1400\t500")), class = "k313_seed_table")            # below 1,500
    expect_error(k$k313ReadSeedTable(write("S3\tG4\t1500\t400")), class = "k313_seed_table")            # A below 500
    expect_error(k$k313ReadSeedTable(write("S3\tG4\t8600\t500")), class = "k313_seed_table")            # S + A above 9,000
    expect_error(k$k313ReadSeedTable(write("S3\tC0\t1500\t500")), class = "k313_seed_table")            # not a single-cell stratum
    expect_error(k$k313ReadSeedTable(write(c("S3\tG4\t1500\t500", "S3\tG4\t1600\t500"))), class = "k313_seed_table")   # duplicate
    expect_error(k$k313ReadSeedTable(NULL), class = "k313_no_seed_table")
})

test_that("the null quantile by samples per group is reported with the rise flag, two-group strata only", {
    k <- kitEnv()
    mk <- \(spg_cell, scale) kitArm("S3", spg_cell, 1:100, "31", joint = (1:100) * scale, k = 2L)
    falling <- k$k313NullQuantiles(k$k313ShareRuns(k$k313Prepare(rbind(mk("S1", 0.01), mk("C0", 0.005)))))   # 3 and 6 per group
    expect_equal(falling$samples_per_group, c(3L, 6L))
    expect_equal(falling$quantile_975, c(0.98, 0.49))
    expect_false(any(falling$rises))
    rising <- k$k313NullQuantiles(k$k313ShareRuns(k$k313Prepare(rbind(mk("S1", 0.005), mk("C0", 0.01)))))
    expect_false(any(rising$rises))                                # 100 seeds per size: below 1,000, not compared (VAL-614)
    expect_equal(rising$seeds, c(100L, 100L))
    expect_false(any(rising$compared))
    four <- k$k313NullQuantiles(k$k313ShareRuns(k$k313Prepare(mk("G4", 0.01))))
    expect_null(four)
})

# --- share selection --------------------------------------------------------------------------------------------------

kitMeasure <- function(cell, arm, fdp = 0.05, power = 0.8, any_call = 0, n = 20L) {
    kitArm("S3", cell, seq_len(n), arm, fdp = fdp, power = power, n_calls = ifelse(seq_len(n) <= any_call * n, 10, 0))
}
# every cell a share needs (A7): the core cells C0-C5 and C7, and the stress cells S2 and H65 (C5 is both)
kitShareCells <- c("C0", "C1", "C2", "C3", "C4", "C5", "C7", "S2", "H65")
kitShareRows <- function(fdp, power3 = rep(0.8, 5L), any4 = rep(0, 5L), s2_fdp = fdp, cells = kitShareCells) {
    arms <- c("7", "31", "32", "33", "34")
    do.call(rbind, lapply(seq_along(arms), \(a) do.call(rbind, lapply(cells, \(cell) kitMeasure(cell, arms[a],
        fdp = if (cell == "S2") s2_fdp[a] else fdp[a], power = if (cell == "C3") power3[a] else 0.8,
        any_call = if (cell == "C4") any4[a] else 0)))))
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
    stress <- kitShareRows(fdp = rep(0.05, 5L), s2_fdp = c(0.05, 0.10, 0.05, 0.05, 0.05))
    selected <- k$k313SelectShare(k$k313Prepare(stress), "S3")
    expect_equal(selected$selected, 0.5)
    expect_identical(unique(selected$table$rule[selected$table$share == 0.75 & selected$table$worse]), "S-fdp")
})

test_that("a share the rules cannot evaluate does not qualify", {
    k <- kitEnv()
    only <- k$k313SelectShare(k$k313Prepare(kitMeasure("C0", "31")), "S3")
    expect_true(is.na(only$selected))
})

test_that("a share qualifies only with every (rule, core cell) pair and both stress terms; the missing pairs are reported (A7)", {
    k <- kitEnv()
    select <- \(cells) k$k313SelectShare(k$k313Prepare(kitShareRows(fdp = rep(0.05, 5L), cells = cells)), "S3")
    expect_equal(select(kitShareCells)$selected, 0.75)
    no_c4 <- select(setdiff(kitShareCells, "C4"))                  # rule 7 is never evaluated
    expect_true(is.na(no_c4$selected))
    expect_true(all(no_c4$qualification$missing_pairs > 0))
    expect_match(no_c4$qualification$missing_first[1L], "C4 arm7$")
    expect_true(is.na(select(setdiff(kitShareCells, "C3"))$selected))   # rule 5
    expect_true(is.na(select(setdiff(kitShareCells, "C7"))$selected))   # a core cell of the other rules
    expect_true(is.na(select(setdiff(kitShareCells, "H65"))$selected))  # a stress term
    expect_true(is.na(select(setdiff(kitShareCells, "S2"))$selected))
    expect_equal(select(kitShareCells)$qualification$missing_pairs, rep(0L, 4L))
    # a lower share is also compared with the 0.75 arm: without arm 31's C1 rows the 0.50 share has pairs missing
    rows <- k$k313Prepare(kitShareRows(fdp = rep(0.05, 5L)))
    rows <- rows[!(rows$arm == "31" & rows$cell == "C1"), ]
    expect_gt(k$k313SelectShare(rows, "S3")$qualification$missing_pairs[2L], 0L)
})

test_that("arm 23 is reported beside each share and does not decide; the arm table carries rule 4's gains (A10)", {
    k <- kitEnv()
    rows <- rbind(kitShareRows(fdp = rep(0.05, 5L)),
        do.call(rbind, lapply(kitShareCells, \(cell) kitMeasure(cell, "23", fdp = 0, power = 0.9))),
        do.call(rbind, lapply(kitShareCells, \(cell) kitMeasure(cell, "1", fdp = 0.2, power = 0.5))))
    rows <- k$k313Prepare(rows)
    selected <- k$k313SelectShare(rows, "S3")
    expect_equal(selected$selected, 0.75)                          # arm 23 is better everywhere, which does not matter
    expect_true(all(c("arm7", "arm23") %in% selected$table$ref[selected$table$share == 0.75]))
    expect_true(any(selected$table$worse[selected$table$ref == "arm23"]))
    arms <- k$k313ArmMeasuresTable(rows)
    expect_true(all(c("1", "7", "23", "31", "34") %in% arms$arm))
    expect_equal(unique(arms$power_gain_vs_arm1[arms$arm == "31"]), 0.3)
    expect_equal(unique(arms$power_gain_vs_arm1[arms$arm == "23"]), 0.4)
})

test_that("each margin of rules 1a, 1b, 2, 3, 5, 6, 7 and the stress power term: exactly the margin is not worse, a hair over is", {
    k <- kitEnv()
    measure <- \(cell, ...) utils::modifyList(list(cell = cell, runs = 20L, null_p05 = 0.05, null_p01 = 0.01, fdp = 0.05, fdp_gt10 = 0,
        power = 0.8, crash = 0, any_call = 0), list(...))
    frame <- \(x) as.data.frame(x, stringsAsFactors = FALSE)
    worse <- \(comparison, rule) comparison$worse[comparison$rule == rule]
    cases <- list(list("1a", "C0", "null_p05", 0.01, 1), list("1b", "C0", "null_p01", 0.002, 1), list("2", "C0", "fdp", 0.02, 1),
        list("3", "C0", "fdp_gt10", 0.05, 1), list("6", "C0", "crash", 0.01, 1), list("7", "C4", "any_call", 0.02, 1),
        list("5", "C3", "power", 0.05, -1))
    for (case in cases) {
        reference <- frame(measure(case[[2L]]))
        shifted <- \(delta) { a <- reference; a[[case[[3L]]]] <- reference[[case[[3L]]]] + case[[5L]] * delta; a }
        expect_false(worse(k$k313CompareArms(shifted(case[[4L]]), reference, "arm7"), case[[1L]]), info = case[[1L]])
        expect_true(worse(k$k313CompareArms(shifted(case[[4L]] + 0.001), reference, "arm7"), case[[1L]]), info = case[[1L]])
    }
    seven <- frame(measure("S2"))
    a <- \(power) frame(measure("S2", power = power))
    expect_false(worse(k$k313StressVersusSeven(a(0.75), seven), "S-power"))
    expect_true(worse(k$k313StressVersusSeven(a(0.749), seven), "S-power"))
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

test_that("floor: an S1 floor that binds nowhere takes arm 34's evidence (A6); S2 and S3 ship floor 0", {
    k <- kitEnv()
    bind <- k$k313SelectFloor(k$k313Prepare(kitFloorRows(sim = "S1")), "S1", kitFloorStrata("S1"))
    expect_equal(bind$floor, 50L)
    nobind <- k$k313SelectFloor(k$k313Prepare(kitFloorRows(sim = "S1", narrow_controls = 100)), "S1", kitFloorStrata("S1"))
    expect_equal(nobind$floor, 20L)                       # no floor binds: the smallest eligible floor, arm 34 has no false refusal
    expect_false(any(nobind$table$binds))
    expect_true(all(nobind$table$evidence_arm == "34"))
    expect_equal(nobind$table$false_refusal, c(0, 0, 0))   # not the floor arms' 4 / 80, 2 / 80
    for (sim in c("S2", "S3")) {
        other <- k$k313SelectFloor(k$k313Prepare(kitFloorRows(sim = sim)), sim, kitFloorStrata(sim))
        expect_identical(other$floor, 0L)
        expect_match(other$outcome, "not evaluated")
    }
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
    # A5: the warning's own marks are met (26 / 500 false alarms, 80 / 100 detection) but its refusal is not accepted: withheld
    withheld <- judge(high = 26L)
    expect_identical(withheld$outcomes$warn, "withheld")
    expect_identical(withheld$detail$warn_marks_outcome, "accepted")
    expect_identical(pass$detail$warn_marks_outcome, "accepted")
    expect_identical(judge(n_null = 499L)$outcomes$refuse, "not_assessed")
    expect_identical(judge(fail_high = 79L)$outcomes$warn, "rejected")
    expect_identical(judge(final = 0.5)$outcomes$refuse, "rejected")     # judged on the selected share's runs (arm 32)
    expect_identical(judge(final = 0.5)$outcomes$warn, "not_assessed")   # no failing runs of that arm
})

test_that("acceptance reports the reference's false alarms and arm 23's share above the refusal bound (A10)", {
    k <- kitEnv()
    rows <- k$k313Prepare(rbind(kitAcceptRows(), kitArm("S3", "C0", 1000L + 1:500, "23", joint = c(rep(0.9, 100), rep(0.1, 400)))))
    detail <- k$k313AcceptRow(kitLimit, k$k313ShareRuns(rows), "S3", 0.75, k$k313ArmRuns(rows, "23", check_arm2 = FALSE))$detail
    expect_equal(detail$arm23_above_refuse, 100 / 500)
    expect_equal(detail$arm23_runs, 500L)
    expect_equal(detail$reference_false_alarm, 0)        # the check bound 0.9 is not exceeded (value > bound)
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

kitWriteRuns <- function(dir, rows) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    names(rows)[names(rows) == "sim"] <- "simulator"
    utils::write.table(rows, file.path(dir, "s3-runs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

# --- S4: the k of each assay (A2) ---------------------------------------------------------------------------------------

# S4 rows (6 per group, 2 groups; C0). Runs 1..1000 have the same k in both assays; runs 1001..1100 have k 1 and 2 (the mean
# k is 1.5), runs 1101..1150 have k 1 and 0 (the mean 0.5).
kitS4Rows <- function() {
    shared <- \(a) kitArm("S4", "C0", 1:1000, a, joint = (1:1000) / 1000, k = 1L)
    mixed <- \(a) kitArm("S4", "C0", 1001:1100, a, joint = 0.95, k = 1.5, k_pos = 1L, k_neg = 2L)
    one_assay <- \(a) kitArm("S4", "C0", 1101:1150, a, joint = 0.97, k = 0.5, k_pos = 1L, k_neg = 0L)
    do.call(rbind, lapply(SHARE_ARMS, \(a) rbind(shared(a), mixed(a), one_assay(a))))
}

test_that("S4 is filed under the k its two assays share; runs with different k are counted, not pooled, and no stratum has a fractional k", {
    k <- kitEnv()
    rows <- kitPrepare(k, kitS4Rows())
    strata <- k$k313Strata(k$k313ShareRuns(rows))
    expect_equal(nrow(strata), 1L)
    expect_equal(strata$k, 1)
    expect_equal(strata$null_seeds, 1000L)                  # the 150 mixed seeds are not in it
    expect_equal(strata$refuse_above, 0.975)               # from the shared runs only (25 / 1000 above)
    limits <- k$k313LimitsTable(strata, "RUN")
    expect_equal(limits$k, c(1L, 1L))
    expect_equal(nrow(limits), 2L)                          # lipidomics and metabolomics, once each
    expect_false(anyDuplicated(limits[, c("omic", "estimator", "samples_per_group", "groups", "k")]) > 0L)
    mixed <- k$k313MixedK(rows)
    expect_equal(sum(mixed$runs), 150L * 4L)                # k 1 and 2, and k 1 and 0: both counted
    expect_equal(sum(mixed$seeds), 150L * 4L)
    expect_identical(unique(mixed$sim), "S4")
})

test_that("a k that is not a whole number stops the analysis; it is never truncated (A2)", {
    k <- kitEnv()
    fractional <- kitPrepare(k, kitArm("S1", "C0", 1:5, "31", joint = 0.5, k = 1.5))
    expect_error(k$k313ShareRuns(fractional), class = "k313_bad_k")
    both <- kitPrepare(k, kitArm("S4", "C0", 1:5, "31", joint = 0.5, k = 1.5, k_pos = 1.5, k_neg = 1.5))
    expect_error(k$k313ShareRuns(both), class = "k313_bad_k")
    strata <- k$k313Strata(k$k313ShareRuns(kitPrepare(k, kitStratumA())))
    fractional_strata <- strata
    fractional_strata$k <- 1.5
    expect_error(k$k313LimitsTable(fractional_strata, "RUN"), class = "k313_bad_k")
    expect_error(k$k313LimitsTable(rbind(strata, strata), "RUN"), class = "k313_duplicate_stratum")
})

# --- input integrity (A8) --------------------------------------------------------------------------------------------------

test_that("duplicate rows across request directories stop the analysis; separate cells and runs combine", {
    k <- kitEnv()
    work <- tempfile("k313-in-")
    first <- file.path(work, "a")
    second <- file.path(work, "b")
    third <- file.path(work, "c")
    kitWriteRuns(first, kitArm("S3", "C0", 1:5, "31", joint = 0.1))
    kitWriteRuns(second, kitArm("S3", "C0", 6:10, "31", joint = 0.1))
    kitWriteRuns(third, kitArm("S3", "C0", 5:7, "31", joint = 0.1))
    combined <- k$k313ReadRuns(paste(first, second, sep = ","))
    expect_equal(nrow(combined), 10L)
    expect_error(k$k313ReadRuns(paste(first, third, sep = ",")), class = "k313_duplicate_rows")
    expect_error(k$k313ReadRuns(file.path(work, "missing")), class = "k313_no_input")
    counts <- k$k313InputCounts(combined)
    expect_equal(counts$rows, 10L)
    expect_identical(c(counts$sim, counts$cell, counts$arm, counts$subset, counts$status), c("S3", "C0", "31", "full", "ok"))
})

test_that("a failing-eligible share-run without an arm 2 row stops the analysis instead of counting as not failing", {
    k <- kitEnv()
    rows <- kitPrepare(k, kitArm("S3", "C5", 1:5, "31", joint = 0.5, power = 0.1))
    expect_error(k$k313ShareRuns(rows), class = "k313_missing_arm2")
    expect_silent(k$k313ShareRuns(kitPrepare(k, rbind(kitArm("S3", "C5", 1:5, "31", joint = 0.5, power = 0.1), kitArm("S3", "C5", 1:5, "2")))))
    expect_silent(k$k313ShareRuns(kitPrepare(k, kitArm("S3", "C0", 1:5, "31", joint = 0.5))))   # an assumption-holding run needs none
})

test_that("an S4 file without the per-assay columns is refused", {
    k <- kitEnv()
    dir <- tempfile("k313-s4-")
    dir.create(dir)
    rows <- kitArm("S4", "C0", 1:3, "31", joint = 0.5)
    names(rows)[names(rows) == "sim"] <- "simulator"
    rows <- rows[, setdiff(names(rows), c("k_pos", "k_neg", "joint_corr_pos", "joint_corr_neg", "check_bound_pos", "check_bound_neg"))]
    utils::write.table(rows, file.path(dir, "s4-runs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    expect_error(k$k313ReadRuns(dir), class = "k313_bad_input")
})

# --- the adjacent-stratum rule (A11) -----------------------------------------------------------------------------------------

test_that("no limits row is written where the null quantile rises with samples per group", {
    k <- kitEnv()
    two_sizes <- \(small, large) k$k313Strata(k$k313ShareRuns(kitPrepare(k, rbind(
        do.call(rbind, lapply(SHARE_ARMS, \(a) kitArm("S3", "S1", 1:1000, a, joint = (1:1000) * small))),     # 3 per group
        do.call(rbind, lapply(SHARE_ARMS, \(a) kitArm("S3", "C0", 1:1000, a, joint = (1:1000) * large)))))))  # 6 per group
    rising <- two_sizes(0.0005, 0.001)
    expect_equal(nrow(rising), 2L)
    expect_true(all(rising$adjacent_rule_withheld))
    expect_false(anyNA(rising$refuse_above))               # the bounds are computed and reported
    expect_equal(nrow(k$k313LimitsTable(rising, "RUN")), 0L)
    falling <- two_sizes(0.001, 0.0005)
    expect_false(any(falling$adjacent_rule_withheld))
    expect_equal(nrow(k$k313LimitsTable(falling, "RUN")), 2L)
})

test_that("the null quantile compares only sizes with at least 1,000 seeds; a rise at a smaller size is ignored (B2, VAL-614)", {
    k <- kitEnv()
    quantiles <- \(parts) k$k313NullQuantiles(k$k313ShareRuns(kitPrepare(k, do.call(rbind, lapply(parts, \(p)
        do.call(rbind, lapply(SHARE_ARMS, \(a) kitArm("S3", p$cell, seq_len(p$n), a, joint = seq_len(p$n) * p$scale))))))))
    # 3 per group: 1,000 seeds, low; 6 per group: 100 seeds, high (a rise to it, then a fall); 12 per group: 1,000 seeds, lower than 3
    noisy <- quantiles(list(list(cell = "S1", n = 1000L, scale = 0.001), list(cell = "C0", n = 100L, scale = 0.01),
        list(cell = "C1", n = 1000L, scale = 0.0005)))
    expect_equal(noisy$samples_per_group, c(3L, 6L, 12L))
    expect_equal(noisy$seeds, c(1000L, 100L, 1000L))
    expect_equal(noisy$compared, c(TRUE, FALSE, TRUE))
    expect_false(any(noisy$rises))
    # fewer than two qualifying sizes: nothing is withheld, whatever the estimates do
    one <- quantiles(list(list(cell = "S1", n = 100L, scale = 0.0005), list(cell = "C0", n = 1000L, scale = 0.001)))
    expect_false(any(one$rises))
    expect_equal(one$seeds, c(100L, 1000L))
    # a rise between two qualifying sizes withholds, even with a size between them that is ignored
    rise <- quantiles(list(list(cell = "S1", n = 1000L, scale = 0.0005), list(cell = "C0", n = 100L, scale = 0.0001),
        list(cell = "C1", n = 1000L, scale = 0.001)))
    expect_true(all(rise$rises))
    expect_equal(rise$compared, c(TRUE, FALSE, TRUE))
})

test_that("S4 floor rows are filed under the k their two assays share; a mixed-k floor row is counted and never pooled (B3)", {
    k <- kitEnv()
    strata <- rbind(kitFloorStrata(), data.frame(sim = "S4", samples_per_group = 6L, groups = 2L, k = 1L, refuse_above = 0.5))
    # assay k (0, 2): the recorded k is 1, but the statistic (0.9, above the k = 1 bound 0.5) has no k = 1 stratum
    mixed <- kitArm("S4", "C0", 101:140, "41", joint = 0.9, k = 1, k_pos = 0L, k_neg = 2L, n_controls = 20)
    rows <- k$k313Prepare(rbind(kitFloorRows(bad41 = 0L, bad42 = 0L, bad43 = 0L), mixed))
    floor <- k$k313SelectFloor(rows, "S4", strata)
    expect_equal(floor$floor, 20L)
    expect_equal(floor$table$false_refusal[1L], 0)
    expect_equal(floor$table$mixed_k_rows, c(40L, 0L, 0L))
})

# --- AN3 (VAL-631 (2)): bounds on the shipped share only, the pooled rule stays available ---------------------------------

# kitStratumA with the null of arms 32 to 34 lowered to i / 4000: arm 31 (the shipped share, 0.75) has the heavy null tail.
# Shipped: warn 900 / 2000, refuse 975 / 2000 (as kitStratumA, arm 31 alone). Pooled over the four shares (4,000 null runs, 3,000
# of them at most 0.25): refuse 900 / 2000 (100 of 4,000 above), warn 600 / 2000 (400 of 4,000 above).
kitHeavyShipped <- function() {
    rows <- kitStratumA(noise = FALSE)
    low <- rows$cell == "C0" & rows$arm %in% c("32", "33", "34")
    rows$joint_corr[low] <- rows$run[low] / 4000
    rows
}

test_that("the bounds are set on the shipped share's runs by default and on the four shares pooled when asked (AN3)", {
    k <- kitEnv()
    work <- tempfile("k313-an3-")
    kitWriteRuns(file.path(work, "setting"), kitHeavyShipped())
    seeds <- file.path(work, "seeds.tsv")
    writeLines(c("simulator\tcell\tS\tA", "S3\tG4\t1500\t500", "S3\tG6\t2100\t600"), seeds)
    set <- \(...) suppressWarnings(k$k313SetLimits(file.path(work, "setting"), tempfile("out-"), "RUN", seeds, kitScript(), ...))
    shipped <- set()
    expect_identical(c(shipped$limits$warn_above, shipped$limits$refuse_above), c(900 / 2000, 975 / 2000))
    expect_identical(c(shipped$strata$null_seeds, shipped$strata$null_runs), c(1000L, 1000L))
    pooled <- set(bound = "pooled")
    expect_identical(c(pooled$limits$warn_above, pooled$limits$refuse_above), c(600 / 2000, 900 / 2000))
    expect_identical(pooled$strata$null_runs, 4000L)
    expect_identical(set(bound = "shipped")$limits, shipped$limits)
    expect_error(set(bound = "arm31"), class = "k313_bad_bound")
})

test_that("the set meta states the bound rule and the accept meta repeats it (AN3)", {
    k <- kitEnv()
    work <- tempfile("k313-an3b-")
    dir.create(work)
    rscript <- file.path(R.home("bin"), "Rscript")
    kitWriteRuns(file.path(work, "setting"), kitHeavyShipped())
    kitWriteRuns(file.path(work, "acceptance"), kitAcceptRows())
    seeds <- file.path(work, "seeds.tsv")
    writeLines(c("simulator\tcell\tS\tA", "S3\tG4\t1500\t500", "S3\tG6\t2100\t600"), seeds)
    sha <- \(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
    for (rule in c("shipped", "pooled")) {
        out_dir <- file.path(work, paste0("set-", rule))
        out <- system2(rscript, c(shQuote(kitScript()), "set", shQuote(out_dir), "RUN-SET", shQuote(file.path(work, "setting")),
            paste0("seeds=", seeds), paste0("bound=", rule)), stdout = TRUE, stderr = TRUE)
        expect_null(attr(out, "status"), info = paste(out, collapse = "\n"))
        meta <- readLines(file.path(out_dir, "k313-analysis-meta.txt"))
        expect_match(k$k313MetaValue(meta, "refusal bound rule"), if (rule == "shipped") "^shipped share only" else "^pooled over the four shares")
        limits_file <- file.path(out_dir, "k313-limits.tsv")
        selection_file <- file.path(out_dir, "k313-selection.tsv")
        k$k313AcceptLimits(limits_file, selection_file, file.path(work, "acceptance"), file.path(work, paste0("acc-", rule)), "RUN-ACC",
            seeds, kitScript(), file.path(out_dir, "k313-analysis-meta.txt"), sha(limits_file), sha(selection_file))
        accept_meta <- readLines(file.path(work, paste0("acc-", rule), "k313-analysis-meta.txt"))
        expect_identical(k$k313MetaValue(accept_meta, "refusal bound rule of the set step:"), k$k313MetaValue(meta, "refusal bound rule"))
    }
})

# --- the limits file, its sha256 and the command line ----------------------------------------------------------------

test_that("set and accept run from the command line; every frozen input is checked at acceptance (A1, A3, A4)", {
    k <- kitEnv()
    work <- tempfile("k313-")
    dir.create(work)
    rscript <- file.path(R.home("bin"), "Rscript")
    kitWriteRuns(file.path(work, "setting"), kitStratumA(noise = FALSE))
    kitWriteRuns(file.path(work, "acceptance"), kitAcceptRows())
    seeds <- file.path(work, "seeds.tsv")
    writeLines(c("simulator\tcell\tS\tA", "S3\tG4\t1500\t500", "S3\tG6\t2100\t600"), seeds)
    out <- system2(rscript, c(shQuote(kitScript()), "set", shQuote(file.path(work, "out-set")), "RUN-SET",
        shQuote(file.path(work, "setting")), paste0("seeds=", seeds)), stdout = TRUE, stderr = TRUE)
    expect_null(attr(out, "status"), info = paste(out, collapse = "\n"))
    limits_file <- file.path(work, "out-set", "k313-limits.tsv")
    selection_file <- file.path(work, "out-set", "k313-selection.tsv")
    meta_file <- file.path(work, "out-set", "k313-analysis-meta.txt")
    expect_true(all(file.exists(limits_file, paste0(limits_file, ".sha256"), selection_file, meta_file,
        file.path(work, "out-set", "k313-strata.tsv"), file.path(work, "out-set", "k313-share-qualification.tsv"),
        file.path(work, "out-set", "k313-arm-measures.tsv"), file.path(work, "out-set", "k313-mixed-k.tsv"),
        file.path(work, "out-set", "k313-input-counts.tsv"))))
    limits <- utils::read.delim(limits_file, stringsAsFactors = FALSE)
    expect_identical(names(limits), k$K313_LIMITS_COLUMNS)
    expect_equal(nrow(limits), 1L)
    expect_identical(c(limits$warn_above, limits$refuse_above), c(900 / 2000, 975 / 2000))
    sha <- \(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
    expect_identical(sub(" .*$", "", readLines(paste0(limits_file, ".sha256"))), sha(limits_file))
    # the meta carries the script, the seed table, the limits and the selection
    meta <- readLines(meta_file)
    expect_identical(k$k313MetaValue(meta, "script sha256"), sha(kitScript()))
    expect_true(grepl("^([0-9a-f]{40}|unknown) \\((clean|modified)\\)$", k$k313MetaValue(meta, "script git commit")))
    expect_identical(k$k313MetaValue(meta, "seed table sha256"), sha(seeds))
    expect_identical(k$k313MetaValue(meta, "limits sha256"), sha(limits_file))
    expect_identical(k$k313MetaValue(meta, "selection sha256"), sha(selection_file))
    expect_equal(utils::read.delim(selection_file)$floor, 0)                      # S3: no floor (A6)
    accept <- \(limits = limits_file, selection = selection_file, seeds_file = seeds, meta_in = meta_file, script = kitScript(),
                limits_sha = sha(limits_file), selection_sha = sha(selection_file)) {
        k$k313AcceptLimits(limits, selection, file.path(work, "acceptance"), file.path(work, "out-bad"), "RUN-ACC", seeds_file, script,
            meta_in, limits_sha, selection_sha)
    }
    # a limits file changed after the commit, with or without a regenerated sidecar, is refused against the commit's sha256
    tampered <- file.path(work, "tampered")
    dir.create(tampered)
    file.copy(c(limits_file, paste0(limits_file, ".sha256"), selection_file), tampered)
    writeLines(sub("0.4875", "0.9", readLines(file.path(tampered, "k313-limits.tsv")), fixed = TRUE), file.path(tampered, "k313-limits.tsv"))
    expect_error(accept(limits = file.path(tampered, "k313-limits.tsv")), class = "k313_limits_changed")
    writeLines(sprintf("%s  k313-limits.tsv", sha(file.path(tampered, "k313-limits.tsv"))), file.path(tampered, "k313-limits.tsv.sha256"))
    expect_error(accept(limits = file.path(tampered, "k313-limits.tsv")), class = "k313_limits_changed")
    # a selection file edited after the commit
    writeLines(c(readLines(file.path(tampered, "k313-selection.tsv")), ""), file.path(tampered, "k313-selection.tsv"))
    expect_error(accept(selection = file.path(tampered, "k313-selection.tsv")), class = "k313_selection_changed")
    # a different script, a different set meta, a different seed table
    changed <- file.path(work, "k313_limits_changed.R")
    writeLines(c(readLines(kitScript()), "# a comment changes the sha256"), changed)
    expect_error(accept(script = changed), class = "k313_script_changed")
    other_meta <- file.path(work, "other-meta.txt")
    writeLines(sub("script sha256 [0-9a-f]+", "script sha256 deadbeef", meta), other_meta)
    expect_error(accept(meta_in = other_meta), class = "k313_script_changed")
    # B1: the set meta's own limits and selection lines must equal the commit's sha256
    for (line in c("limits sha256", "selection sha256")) {
        stale_meta <- file.path(work, "stale-meta.txt")
        writeLines(sub(paste0("^", line, " [0-9a-f]+"), paste(line, "deadbeef"), meta), stale_meta)
        expect_error(accept(meta_in = stale_meta), class = "k313_meta_changed", info = line)
    }
    other_seeds <- file.path(work, "other-seeds.tsv")
    writeLines(c("simulator\tcell\tS\tA", "S3\tG4\t1600\t500", "S3\tG6\t2100\t600"), other_seeds)
    expect_error(accept(seeds_file = other_seeds), class = "k313_seeds_changed")
    # the accepted run
    out <- system2(rscript, c(shQuote(kitScript()), "accept", shQuote(file.path(work, "out-acc")), "RUN-ACC", shQuote(limits_file),
        shQuote(selection_file), shQuote(file.path(work, "acceptance")), paste0("seeds=", seeds), paste0("meta=", meta_file),
        paste0("limits_sha=", sha(limits_file)), paste0("selection_sha=", sha(selection_file))), stdout = TRUE, stderr = TRUE)
    expect_null(attr(out, "status"), info = paste(out, collapse = "\n"))
    accepted <- utils::read.delim(file.path(work, "out-acc", "k313-limits-accepted.tsv"), stringsAsFactors = FALSE)
    expect_identical(accepted$warn_acceptance_outcome, "accepted")
    expect_identical(accepted$refuse_acceptance_outcome, "accepted")
    expect_identical(accepted$acceptance_run, "RUN-ACC")
    expect_identical(c(accepted$warn_above, accepted$refuse_above), c(limits$warn_above, limits$refuse_above))
    expect_true(file.exists(file.path(work, "out-acc", "k313-limits-accepted.tsv.sha256")))
    accept_meta <- readLines(file.path(work, "out-acc", "k313-analysis-meta.txt"))
    expect_identical(k$k313MetaValue(accept_meta, "script sha256"), sha(kitScript()))
    expect_identical(k$k313MetaValue(accept_meta, "seed table sha256"), sha(seeds))
})
