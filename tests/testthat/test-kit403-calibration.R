# KIT-403: known answers for the calibration script's design, fold dealing, membership, seeds, study-level rates, the verdict
# rule (both levels), precedence, denominators, the arm 2 recomputation, and the fallback order
# (tests/testdata/integration/kit403_calibration.R). No MOFA2 is trained here.

kit403_env <- new.env()
kit403_env$kit403_matcher <- testthat::test_path("..", "testdata", "integration", "factor_matching.R")
source(testthat::test_path("..", "testdata", "integration", "kit403_calibration.R"), local = kit403_env)

test_that("KIT-403: the layouts balance the groups, keep two per group when a unit is left out, and the shares are the design's", {
    e <- kit403_env
    for (n in names(e$KIT403_LAYOUTS)) for (layout in e$KIT403_LAYOUTS[[n]]) {
        expect_identical(sum(layout$sizes), as.integer(n))
        design <- e$kit403Design(layout$sizes)
        table <- table(design$batch, design$group)
        expect_true(all(abs(table[, "A"] - table[, "B"]) <= 1L))
        expect_lte(abs(sum(design$group == "A") - sum(design$group == "B")), 1L)
        for (b in rownames(table)) expect_true(all(table(design$group[design$batch != b]) >= 2L))
    }
    expect_equal(e$kit403ExpectedShare("shipped", rep(3L, 4L)), 1 / 12)
    expect_equal(e$kit403ExpectedShare("shipped", rep(6L, 4L)), 1 / 24)
    expect_equal(e$kit403ExpectedShare("shipped", rep(9L, 4L)), 4 / 36)
    expect_equal(e$kit403ExpectedShare("shipped", rep(25L, 4L)), 0.1)
    for (n in c(3L, 6L, 9L, 25L)) {
        expect_equal(e$kit403ExpectedShare("fold", rep(n, 4L)), 0.25)
        expect_equal(e$kit403ExpectedShare("batch4", rep(n, 4L)), 0.25)
    }
    expect_equal(e$kit403ExpectedShare("batch3", rep(8L, 3L)), 1 / 3)
    expect_equal(e$kit403ExpectedShare("batch3", rep(12L, 3L)), 1 / 3)
})

test_that("KIT-403: the seeds follow the declared formulas, start at 2,012,001 and overlap neither each other nor KIT-366's ranges", {
    e <- kit403_env
    expect_identical(e$kit403Seeds("planted", 12L, 1L, 1L, FALSE)$noise, 2012001L)
    expect_identical(e$kit403Seeds("planted", 12L, 3L, 2L, FALSE), list(noise = 2012003L, confined = 4012403L))
    expect_identical(e$kit403Seeds("null", 36L, 100L, 1L, FALSE)$noise, 3036100L)
    expect_identical(e$kit403Seeds("planted", 12L, 1L, 1L, TRUE), list(noise = 5012001L, confined = 7012201L))
    expect_identical(e$kit403Seeds("null", 12L, 1L, 1L, TRUE)$noise, 6012001L)
    all_seeds <- function(lifecycle) {
        out <- list()
        for (n in c(12L, 24L, 36L, 100L)) for (r in 1:100) {
            out[[length(out) + 1L]] <- c(e$kit403Seeds("planted", n, r, 1L, lifecycle)$noise, e$kit403Seeds("null", n, r, 1L, lifecycle)$noise,
                e$kit403Seeds("planted", n, r, 1L, lifecycle)$confined, e$kit403Seeds("planted", n, r, 2L, lifecycle)$confined)
        }
        unlist(out)
    }
    counted <- all_seeds(FALSE)
    lifecycle <- all_seeds(TRUE)
    expect_identical(anyDuplicated(counted), 0L)
    expect_identical(anyDuplicated(lifecycle), 0L)
    expect_length(intersect(counted, lifecycle), 0L)
    expect_identical(min(counted), 2012001L)
    expect_gt(min(c(counted, lifecycle)), 568000L)
})

test_that("KIT-403: the four folds are balanced, keep two per group, continue the rotation across groups and differ from the batches", {
    e <- kit403_env
    for (n in c(12L, 24L, 36L, 100L)) {
        design <- e$kit403Design(rep(n %/% 4L, 4L))
        group <- unname(design$group[design$samples])
        folds <- e$kit403Folds(group)
        expect_identical(folds, e$kit403Folds(group))
        expect_identical(as.integer(table(folds)), rep(n %/% 4L, 4L))
        per_group <- table(group, folds)
        expect_lte(max(per_group[1L, ]) - min(per_group[1L, ]), 1L)
        expect_lte(max(per_group[2L, ]) - min(per_group[2L, ]), 1L)
        for (f in unique(folds)) expect_true(all(table(group[folds != f]) >= 2L))
        by_fold <- split(design$samples, folds)
        by_batch <- split(design$samples, unname(design$batch[design$samples]))
        expect_false(e$kit403SamePlan(by_fold, by_batch))
        expect_true(e$kit403SamePlan(by_fold, e$kit403ExpectedUnits("fold", design)))
        expect_true(e$kit403SamePlan(by_batch, e$kit403ExpectedUnits("batch4", design)))
    }
    d12 <- e$kit403Design(rep(3L, 4L))
    t12 <- table(unname(d12$group[d12$samples]), e$kit403Folds(unname(d12$group[d12$samples])))
    expect_identical(as.integer(t12["A", ]), c(2L, 2L, 1L, 1L))
    expect_identical(as.integer(t12["B", ]), c(1L, 1L, 2L, 2L))
    d36 <- e$kit403Design(rep(9L, 4L))
    t36 <- table(unname(d36$group[d36$samples]), e$kit403Folds(unname(d36$group[d36$samples])))
    expect_identical(as.integer(t36["A", ]), c(5L, 5L, 4L, 4L))
    expect_identical(as.integer(t36["B", ]), c(4L, 4L, 5L, 5L))
})

test_that("KIT-403: membership hashes tell the fold plan from the batch plan and the shipped sample plan", {
    e <- kit403_env
    design <- e$kit403Design(rep(3L, 4L))
    fold <- e$kit403PlanSummary(e$kit403ExpectedUnits("fold", design))
    batch <- e$kit403PlanSummary(e$kit403ExpectedUnits("batch4", design))
    shipped <- e$kit403PlanSummary(e$kit403ExpectedUnits("shipped", design))
    expect_identical(fold$unit_sizes, "3;3;3;3")
    expect_identical(batch$unit_sizes, "3;3;3;3")
    expect_identical(shipped$unit_sizes, paste(rep(1L, 12L), collapse = ";"))
    expect_false(identical(fold$plan_hash, batch$plan_hash))
    expect_false(identical(fold$unit_hashes, batch$unit_hashes))
    expect_identical(nchar(fold$plan_hash), 16L)
    expect_identical(e$kit403Hash(c("S001", "S002")), e$kit403Hash(c("S001", "S002")))
    expect_false(identical(e$kit403Hash(c("S001", "S002")), e$kit403Hash(c("S001", "S003"))))
    # the sample unit at 36 and 100 samples is ten folds dealt in order
    d36 <- e$kit403Design(rep(9L, 4L))
    expect_identical(sort(lengths(e$kit403ExpectedUnits("shipped", d36))), c(rep(3L, 4L), rep(4L, 6L)))
    d100 <- e$kit403Design(rep(25L, 4L))
    expect_identical(lengths(e$kit403ExpectedUnits("shipped", d100)), rep(10L, 10L))
    expect_identical(lengths(e$kit403ExpectedUnits("batch3", e$kit403Design(rep(8L, 3L)))), rep(8L, 3L))
})

test_that("KIT-403: the verdict of a rate at the 95% level and arm 1 (one-sided 0.024) at the boundary counts", {
    e <- kit403_env
    v <- function(k, m, kind, limit, level) e$kit403Rate(k, m, kind, limit, level)$verdict
    for (level in c(0.95, 1 - 2 * 0.024)) {
        expect_identical(v(4L, 100L, "FS", 0.10, level), "confirmed")
        expect_identical(v(5L, 100L, "FS", 0.10, level), "unresolved")
        expect_identical(v(16L, 100L, "FS", 0.10, level), "unresolved")
        expect_identical(v(17L, 100L, "FS", 0.10, level), "clearly_fails")
        expect_identical(v(96L, 100L, "SE", 0.90, level), "confirmed")
        expect_identical(v(95L, 100L, "SE", 0.90, level), "unresolved")
        expect_identical(v(84L, 100L, "SE", 0.90, level), "unresolved")
        expect_identical(v(83L, 100L, "SE", 0.90, level), "clearly_fails")
        expect_identical(v(84L, 100L, "SE", 0.75, level), "confirmed")
        expect_identical(v(83L, 100L, "SE", 0.75, level), "unresolved")
        expect_identical(v(66L, 100L, "SE", 0.75, level), "unresolved")
        expect_identical(v(65L, 100L, "SE", 0.75, level), "clearly_fails")
        expect_identical(v(68L, 80L, "SE", 0.75, level), "confirmed")
        expect_identical(v(67L, 80L, "SE", 0.75, level), "unresolved")
        expect_identical(v(52L, 80L, "SE", 0.75, level), "unresolved")
        expect_identical(v(51L, 80L, "SE", 0.75, level), "clearly_fails")
    }
    r <- e$kit403Rate(15L, 30L, "SE", 0.9, 0.95)
    expect_equal(c(r$lower, r$upper), as.numeric(binom.test(15L, 30L)$conf.int))
    expect_identical(e$kit403Rate(0L, 0L, "FS", 0.10, 0.95)$verdict, "unresolved")
    expect_equal(e$KIT403_LEVELS[["fold"]], 0.952)
    expect_equal(e$KIT403_LEVELS[["lowest07"]], 0.998)
    expect_equal(e$KIT403_LEVELS[["shipped"]], 0.95)
})

test_that("KIT-403: the verdict of a rate for arm 2 (one-sided 0.001) at the boundary counts", {
    e <- kit403_env
    v <- function(k, m, kind, limit) e$kit403Rate(k, m, kind, limit, 1 - 2 * 0.001)$verdict
    expect_identical(v(1L, 100L, "FS", 0.10), "confirmed")
    expect_identical(v(2L, 100L, "FS", 0.10), "unresolved")
    expect_identical(v(20L, 100L, "FS", 0.10), "unresolved")
    expect_identical(v(21L, 100L, "FS", 0.10), "clearly_fails")
    expect_identical(v(99L, 100L, "SE", 0.90), "confirmed")
    expect_identical(v(98L, 100L, "SE", 0.90), "unresolved")
    expect_identical(v(80L, 100L, "SE", 0.90), "unresolved")
    expect_identical(v(79L, 100L, "SE", 0.90), "clearly_fails")
    expect_identical(v(89L, 100L, "SE", 0.75), "confirmed")
    expect_identical(v(88L, 100L, "SE", 0.75), "unresolved")
    expect_identical(v(61L, 100L, "SE", 0.75), "unresolved")
    expect_identical(v(60L, 100L, "SE", 0.75), "clearly_fails")
    expect_identical(v(72L, 80L, "SE", 0.75), "confirmed")
    expect_identical(v(71L, 80L, "SE", 0.75), "unresolved")
    expect_identical(v(47L, 80L, "SE", 0.75), "unresolved")
    expect_identical(v(46L, 80L, "SE", 0.75), "clearly_fails")
})

test_that("KIT-403: guards, the order of precedence of a size, the verdict of an arm, and the fallback order", {
    e <- kit403_env
    expect_false(e$kit403Guards(55L, 55L, 100L, 0L)$ok)
    expect_identical(e$kit403SizeVerdict("confirmed", "confirmed", e$kit403Guards(55L, 55L, 100L, 0L)$ok), "too_small")
    expect_true(e$kit403Guards(60L, 80L, 100L, 10L)$ok)
    expect_false(e$kit403Guards(59L, 80L, 100L, 0L)$ok)
    expect_false(e$kit403Guards(69L, 100L, 100L, 0L)$ok)
    expect_true(e$kit403Guards(70L, 100L, 100L, 0L)$ok)
    expect_false(e$kit403Guards(100L, 100L, 100L, 11L)$ok)
    expect_identical(e$kit403SizeVerdict("clearly_fails", "confirmed", FALSE), "clearly_fails")
    expect_identical(e$kit403SizeVerdict("confirmed", "confirmed", TRUE), "confirmed")
    expect_identical(e$kit403SizeVerdict("confirmed", "unresolved", TRUE), "unresolved")
    sizes <- c(12L, 24L, 36L, 100L)
    verdict <- function(x) e$kit403ArmVerdict(stats::setNames(x, sizes), sizes)
    expect_identical(verdict(rep("confirmed", 4L))$verdict, "confirmed")
    expect_identical(verdict(c("confirmed", "clearly_fails", "unresolved", "confirmed"))$verdict, "fails")
    mixed <- verdict(c("confirmed", "unresolved", "too_small", "confirmed"))
    expect_identical(mixed$verdict, "not_confirmed")
    expect_identical(mixed$listed, c("24", "36"))
    expect_identical(e$kit403ArmVerdict(c(`12` = "confirmed"), sizes)$verdict, "not_confirmed")
    expect_identical(e$kit403Terminal("confirmed", "confirmed"), "Folds confirmed")
    expect_identical(e$kit403Terminal("confirmed", "fails"), "Folds confirmed")
    expect_identical(e$kit403Terminal("not_confirmed", "confirmed"), "Lowest 0.7 confirmed")
    expect_identical(e$kit403Terminal("fails", "not_confirmed"), "Neither confirmed, an arm fails")
    expect_identical(e$kit403Terminal("not_confirmed", "fails"), "Neither confirmed, an arm fails")
    expect_identical(e$kit403Terminal("not_confirmed", "not_confirmed"), "Neither confirmed, unresolved")
    three <- function(x) e$kit403ArmVerdict(stats::setNames(x, c(24L, 36L)), c(24L, 36L))
    expect_match(e$kit403ShareVerdict(three(c("confirmed", "confirmed")), "batch3"), "candidate")
    expect_match(e$kit403ShareVerdict(three(c("confirmed", "clearly_fails")), "batch3"), "0.25 stays")
    expect_match(e$kit403ShareVerdict(three(c("confirmed", "unresolved")), "batch3"), "unresolved")
    expect_match(e$kit403ShareVerdict(verdict(rep("confirmed", 4L)), "batch4"), "calibrated")
    expect_match(e$kit403ShareVerdict(verdict(c("confirmed", "clearly_fails", "confirmed", "confirmed")), "batch4"), "fails at: 24|clearly fails at: 24")
    expect_match(e$kit403ShareVerdict(mixed, "batch4"), "provisional")
})

fac <- function(id, type, status, class90, arm = "shipped", n = 12L) {
    data.frame(dataset_id = id, arm = arm, type = type, n = n, layout = 1L, batch_layout = "4x3", r = 1L, status = status,
        class90 = class90, stringsAsFactors = FALSE)
}

test_that("KIT-403: study-level classification of not_assessed factors and of the planted factor", {
    e <- kit403_env
    studies <- e$kit403Studies(rbind(
        fac("a", "null", c("not_supported", "not_assessed"), c("unplanted", "unplanted")),
        fac("b", "null", c("supported", "not_assessed"), c("unplanted", "unplanted")),
        fac("c", "null", c("not_supported", "not_supported"), c("unplanted", "unplanted")),
        fac("d", "null", c("supported", "not_supported"), c("unplanted", "unplanted")),
        fac("p1", "planted", c("supported", "not_supported", "supported"), c("continuous", "confined", "unplanted")),
        fac("p2", "planted", c("not_assessed", "supported"), c("continuous", "partly")),
        fac("p3", "planted", c("supported", "supported"), c("partly", "unplanted"))))
    s <- studies[match(c("a", "b", "c", "d", "p1", "p2", "p3"), studies$dataset_id), ]
    expect_identical(s$assessable, c(FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE))
    expect_identical(s$any_supported, c(FALSE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE))
    expect_identical(s$recovered_continuous, c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE))
    expect_identical(s$continuous_status[5:6], c("supported", "not_assessed"))
    expect_identical(s$confined_status[5L], "not_supported")
    expect_identical(s$unplanted_supported[5L], 1L)
    expect_identical(s$partly_supported[6:7], c(1L, 1L))
    expect_identical(s$planted_supported[5:7], c(1L, 0L, 0L))
})

test_that("KIT-403: the rates count studies; budget stops and throws are excluded and counted; a round_limit fit stays; not_assessed is excluded", {
    e <- kit403_env
    study <- function(id, type, any_supported = FALSE, assessable = TRUE, recovered = FALSE, status = NA_character_, arm = "shipped", n = 24L) {
        data.frame(dataset_id = id, arm = arm, type = type, n = n, any_supported = any_supported, assessable = assessable,
            recovered_continuous = recovered, continuous_status = status, stringsAsFactors = FALSE)
    }
    nulls <- do.call(rbind, lapply(1:100, function(i) study(sprintf("n%03d", i), "null", any_supported = i <= 4L)))
    planted <- do.call(rbind, lapply(1:100, function(i) study(sprintf("p%03d", i), "planted", recovered = TRUE,
        status = if (i <= 96L) "supported" else "not_supported")))
    studies <- rbind(nulls, planted)
    ds <- function(ids, type, status = "ok", round_limit = 0L) data.frame(dataset_id = ids, n = 24L, type = type, layout = 1L, status = status,
        fit_round_limit = round_limit, refits_failed_shipped = 0L, refit_round_limit_shipped = 0L, stringsAsFactors = FALSE)
    datasets <- rbind(ds(nulls$dataset_id, "null"), ds(planted$dataset_id, "planted"), ds(c("x1", "x2"), "null", "budget_stop"),
        ds("t1", "planted", "instrument_failure"))
    datasets$fit_round_limit[1L] <- 1L
    cell <- e$kit403CellRates(studies, datasets)
    expect_identical(c(cell$fs_k, cell$fs_m, cell$se_k, cell$se_m), c(4L, 100L, 96L, 100L))
    expect_identical(c(cell$fs_verdict, cell$se_verdict, cell$size_verdict), c("confirmed", "confirmed", "confirmed"))
    expect_identical(c(cell$budget_stop_null, cell$throws_planted, cell$fits_round_limit), c(2L, 1L, 1L))
    expect_false(cell$instrument_failure_cell)
    more <- rbind(datasets, ds(sprintf("t%d", 2:13), "planted", "instrument_failure"))
    expect_true(e$kit403CellRates(studies, more)$instrument_failure_cell)
    # not-assessable noise-only studies leave the rate and are counted; a guard fails above 10%
    studies$assessable[1:5] <- FALSE
    studies$any_supported[1:5] <- FALSE
    cell <- e$kit403CellRates(studies, datasets)
    expect_identical(c(cell$fs_k, cell$fs_m, cell$not_assessable), c(0L, 95L, 5L))
    expect_identical(cell$fs_not_assessable_as_failure_k, 5L)
    studies$assessable[1:11] <- FALSE
    studies$any_supported[1:11] <- FALSE
    expect_identical(e$kit403CellRates(studies, datasets)$size_verdict, "too_small")
    # a recovered planted factor that is not_assessed leaves the sensitivity count and is counted
    studies$assessable <- TRUE
    studies$continuous_status[101L] <- "not_assessed"
    cell <- e$kit403CellRates(studies, datasets)
    expect_identical(c(cell$se_k, cell$se_m, cell$recovered, cell$recovered_not_assessed), c(95L, 99L, 100L, 1L))
    # arm 1 is read at its own level: 5 false supports in 100 is not confirmed at either level
    arm <- studies
    arm$arm <- "fold"
    expect_equal(e$kit403CellRates(arm, datasets)$level, 0.952)
})

test_that("KIT-403: the arm 2 recomputation reproduces the shipped statuses at (0.8, 0.5) and honours the threshold argument", {
    e <- kit403_env
    f <- data.frame(median_correlation = c(0.95, 0.95, 0.95, 0.95, 0.9, NA, 0.95, 0.75),
        lowest_correlation = c(0.6, 0.7, 0.69, 0.5, 0.95, NA, 0.95, 0.9),
        largest_sample_share = c(0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.5, 0.1), largest_sample_limit = 0.3)
    s <- function(m, l) e$kit403Status(f$median_correlation, f$lowest_correlation, f$largest_sample_share, f$largest_sample_limit, m, l)
    expect_identical(s(0.8, 0.5), c("supported", "supported", "supported", "supported", "supported", "not_assessed", "not_supported", "not_supported"))
    expect_identical(s(0.8, 0.7), c("not_supported", "supported", "not_supported", "not_supported", "supported", "not_assessed", "not_supported", "not_supported"))
    expect_false(identical(s(0.8, 0.7), s(0.8, 0.5)))
    expect_identical(s(0.7, 0.5)[8L], "supported")
    r <- e$kit403Reason(f$median_correlation, f$lowest_correlation, f$largest_sample_share, f$largest_sample_limit, 0.8, 0.7)
    expect_identical(r, c("unstable", "", "unstable", "unstable", "", "refits_failed", "single_sample", "unstable"))
})

test_that("KIT-403: a factor matched to no planted score is partly recovered when its largest |r| is at least 0.5, else unplanted", {
    e <- kit403_env
    abs_r <- matrix(c(0.95, 0.1, 0.95, 0.2, 0.3, 0.1, 0.6, 0.1), nrow = 2L,
        dimnames = list(c("continuous", "confined"), c("Factor1", "Factor2", "Factor3", "Factor4")))
    expect_identical(e$kit403FactorClasses(abs_r, c(Factor1 = "continuous")), c("continuous", "partly", "unplanted", "partly"))
    expect_identical(e$kit403FactorClasses(abs_r[, 3L, drop = FALSE], stats::setNames(character(0), character(0))), "unplanted")
})

test_that("KIT-403: the cells of a job are parsed in order; the failing data set comes first; noise-only data sets run at layout 1", {
    e <- kit403_env
    specs <- e$kit403Specs(24L, "1/n1;1/p1-2;2/p1", TRUE, TRUE)
    expect_identical(vapply(specs, function(s) paste(s$type, s$L, s$r, isTRUE(s$failing)), character(1)),
        c("planted 1 99 TRUE", "null 1 1 FALSE", "planted 1 1 FALSE", "planted 1 2 FALSE", "planted 2 1 FALSE"))
    expect_error(e$kit403Specs(24L, "2/n1", FALSE, FALSE))
    expect_error(e$kit403Specs(12L, "2/p1", FALSE, FALSE))
    expect_identical(e$kit403DatasetId(list(lifecycle = TRUE, n = 100L, L = 1L, type = "null", r = 7L)), "lc-n100-L1-null-r007")
    expect_identical(e$kit403BatchArm(e$kit403Design(rep(8L, 3L))), "batch3")
})

test_that("KIT-403: the summary writes the study, cell, arm and decision tables and the study table agrees with the factor table", {
    e <- kit403_env
    arms <- c("shipped", "fold", "lowest07", "batch4")
    ids <- c("n12-L1-null-r001", "n12-L1-null-r002", "n12-L1-planted-r001", "n12-L1-planted-r002")
    types <- c("null", "null", "planted", "planted")
    for (flag in c(FALSE, TRUE)) {
        path <- tempfile("kit403-summary")
        dir.create(path)
        factors <- do.call(rbind, lapply(seq_along(ids), function(i) do.call(rbind, lapply(arms, function(arm) {
            planted <- types[[i]] == "planted"
            data.frame(dataset_id = ids[[i]], lifecycle = flag, arm = arm, type = types[[i]], n = 12L, layout = 1L,
                batch_layout = "4x3", r = 1L, status = c(if (planted) "supported" else "not_supported", "not_supported", "not_supported"),
                class90 = if (planted) c("continuous", "confined", "unplanted") else rep("unplanted", 3L), stringsAsFactors = FALSE)
        }))))
        datasets <- data.frame(dataset_id = ids, lifecycle = flag, type = types, n = 12L, layout = 1L, status = "ok",
            total_seconds = 10, fit_seconds = 5, r = 1L, recovered_continuous_90 = TRUE, recovered_confined_90 = TRUE, fit_round_limit = 0L, refits_failed_shipped = 0L,
            refits_failed_fold = 0L, refits_failed_batch4 = 0L, refit_round_limit_shipped = 0L, refit_round_limit_fold = 0L,
            refit_round_limit_batch4 = 0L, stringsAsFactors = FALSE)
        utils::write.table(factors, file.path(path, "kit403-factors-x.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
        utils::write.table(datasets, file.path(path, "kit403-datasets-x.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
        out <- tempfile("kit403-out")
        result <- e$kit403Summarise(list(`in` = path, out = out, stage = if (flag) "lifecycle" else "counted"))
        expect_true(all(c("kit403-studies.tsv", "kit403-cells.tsv", "kit403-arms.tsv", "kit403-paired.tsv", "kit403-side.tsv",
            "kit403-seconds.tsv", "kit403-decision.txt", "kit403-factors-all.tsv") %in% list.files(out)))
        decision <- readLines(file.path(out, "kit403-decision.txt"))
        expect_true(any(grepl("study table agrees with the factor table: TRUE", decision, fixed = TRUE)))
        expect_match(decision[[1L]], if (flag) "LIFECYCLE, NOT A RATE" else "COUNTED RUN", fixed = TRUE)
        expect_true(any(grepl(if (flag) "continuous-recovery gate (lifecycle only; the counted run has no gate): FAIL" else "gate (lifecycle only; the counted run has no gate): not applicable", decision, fixed = TRUE)))
        expect_identical(result$terminal, "Neither confirmed, unresolved")
    }
})

test_that("KIT-403: the harness override picks the fold plan and the batch plan, and is applied and restored", {
    skip_if_not_installed("MultiScholaR")
    e <- kit403_env
    ns <- asNamespace("MultiScholaR")
    name <- "INTEGRATION_SUPPORT_MAX_BATCH_SHARE"
    before <- get(name, envir = ns)
    design <- e$kit403Design(rep(3L, 4L))
    samples <- design$samples
    group <- unname(design$group[samples])
    folds <- stats::setNames(e$kit403Folds(group), samples)
    picker <- get("integrationLeaveOutUnits", envir = ns)
    inside <- e$kit403WithBatchShare(1, function() list(limit = get(name, envir = ns), fold = picker(samples, folds, group),
        batch = picker(samples, design$batch, group)))
    expect_identical(inside$limit, 1)
    expect_identical(inside$fold$unit, "batch")
    expect_length(inside$fold$units, 4L)
    expect_true(e$kit403SamePlan(inside$fold$units, e$kit403ExpectedUnits("fold", design)))
    expect_false(e$kit403SamePlan(inside$fold$units, e$kit403ExpectedUnits("batch4", design)))
    expect_true(e$kit403SamePlan(inside$batch$units, e$kit403ExpectedUnits("batch4", design)))
    expect_identical(picker(samples, NULL, group)$unit, "sample")
    expect_true(e$kit403SamePlan(picker(samples, NULL, group)$units, e$kit403ExpectedUnits("shipped", design)))
    expect_identical(get(name, envir = ns), before)
    expect_error(e$kit403WithBatchShare(1, function() stop("x")), "x")
    expect_identical(get(name, envir = ns), before)
})
