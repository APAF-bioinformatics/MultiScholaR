# KIT-366: known answers for the calibration script's design, cell verdicts, minimum counts, not_assessed exclusion, share
# cases and grid statuses (tests/testdata/integration/kit366_calibration.R). No MOFA2 is trained here.

kit366_env <- new.env()
kit366_env$kit366_matcher <- testthat::test_path("..", "testdata", "integration", "factor_matching.R")
source(testthat::test_path("..", "testdata", "integration", "kit366_calibration.R"), local = kit366_env)

test_that("KIT-366: the layouts balance the groups, keep two per group when a batch is left out, and the shares are the design's", {
    e <- kit366_env
    for (n in names(e$kit366Layouts)) for (layout in e$kit366Layouts[[n]]) {
        expect_identical(sum(layout$sizes), as.integer(n))
        design <- e$kit366Design(layout$sizes)
        table <- table(design$batch, design$group)
        expect_true(all(abs(table[, "A"] - table[, "B"]) <= 1L))
        expect_lte(abs(sum(design$group == "A") - sum(design$group == "B")), 1L)
        if (n != "200") for (b in rownames(table)) expect_true(all(table(design$group[design$batch != b]) >= 2L))
    }
    expect_equal(e$kit366ExpectedShare("batch", c(5L, 4L, 3L)), 5 / 12)
    expect_equal(e$kit366ExpectedShare("sample", rep(1L, 12L)), 1 / 12)
    expect_equal(e$kit366ExpectedShare("sample", rep(1L, 24L)), 1 / 24)
    expect_equal(e$kit366ExpectedShare("sample", rep(1L, 36L)), 4 / 36)
    expect_equal(e$kit366ExpectedShare("sample", rep(50L, 4L)), 0.1)
})

test_that("KIT-366: the seeds follow the declared formulas and the lifecycle seeds lie outside every counted range", {
    e <- kit366_env
    expect_identical(e$kit366Seeds("planted", 12L, 3L, 2L, FALSE), list(noise = 378003L, confined = 378703L))
    expect_identical(e$kit366Seeds("null", 36L, 10L, 1L, FALSE)$noise, 402110L)
    expect_identical(e$kit366Seeds("planted", 12L, 1L, 4L, TRUE)$confined, 379901L)
    counted <- unlist(lapply(c(12L, 24L, 36L, 200L), function(n) c(366000L + 1:30 + 1000L * n, 366100L + 1:30 + 1000L * n,
        366500L + 1:30 + 1000L * n + rep(c(100L, 200L, 300L, 400L), each = 30L))))
    lifecycle <- unlist(lapply(c(12L, 24L, 36L, 200L), function(n) c(367000L + 1:3 + 1000L * n, 367100L + 1:3 + 1000L * n,
        367500L + 1:3 + 1000L * n + rep(c(100L, 200L, 300L, 400L), each = 3L))))
    expect_length(intersect(counted, lifecycle), 0L)
})

test_that("KIT-366: cell verdicts (meets, clearly fails, unresolved) and the minimum count", {
    v <- kit366_env$kit366RateVerdict
    expect_identical(v(30L, 30L, "P_C")$verdict, "meets")
    expect_identical(v(27L, 30L, "P_C")$verdict, "meets")
    expect_identical(v(23L, 30L, "P_C")$verdict, "unresolved")
    expect_identical(v(22L, 30L, "P_C")$verdict, "clearly_fails")
    expect_identical(v(19L, 19L, "P_C")$verdict, "too_small")
    expect_identical(v(4L, 20L, "P_U")$verdict, "meets")
    expect_identical(v(8L, 20L, "P_U")$verdict, "unresolved")
    expect_identical(v(9L, 20L, "P_U")$verdict, "clearly_fails")
    expect_identical(v(2L, 20L, "P_B")$verdict, "meets")
    expect_identical(v(4L, 20L, "P_B")$verdict, "unresolved")
    expect_identical(v(8L, 20L, "P_B")$verdict, "clearly_fails")
    expect_identical(v(0L, 0L, "P_B")$verdict, "too_small")
    ci <- v(15L, 30L, "P_C")
    expect_equal(c(ci$lower, ci$upper), as.numeric(binom.test(15L, 30L)$conf.int))
})

test_that("KIT-366: rates exclude not_assessed factors and count the classes apart", {
    f <- data.frame(n = 12L, layout = 2L, unit = "batch",
        class90 = rep(c("continuous", "confined", "unplanted"), c(25L, 20L, 21L)),
        status = c(rep("supported", 24L), "not_assessed", rep("not_supported", 19L), "supported",
            rep("not_supported", 20L), "supported"), stringsAsFactors = FALSE)
    f$class95 <- f$class90
    f$status_corr_only <- f$status
    r <- kit366_env$kit366Rates(f)
    pick <- function(rate) r[r$rate == rate, ]
    expect_identical(c(pick("P_C")$k, pick("P_C")$m), c(24L, 24L))
    expect_identical(pick("P_C")$verdict, "meets")
    expect_identical(c(pick("P_B")$k, pick("P_B")$m), c(1L, 20L))
    expect_identical(pick("P_B")$verdict, "meets")
    expect_identical(c(pick("P_U")$k, pick("P_U")$m), c(1L, 21L))
})

test_that("KIT-366: the layout verdict and the share case table", {
    e <- kit366_env
    lv <- e$kit366LayoutVerdict
    expect_identical(lv("meets", "meets"), "meets")
    expect_identical(lv("meets", "unresolved"), "unresolved")
    expect_identical(lv("clearly_fails", "too_small"), "clearly_fails")
    expect_identical(lv("meets", "too_small"), "too_small")
    expect_identical(lv("meets", "meets", valid = FALSE), "too_small")
    case <- function(a, b, c, d) e$kit366ShareCase(c("17" = a, "25" = b, "33" = c, "42" = d))
    expect_identical(case("meets", "meets", "clearly_fails", "clearly_fails")$case, 1L)
    expect_identical(case("meets", "meets", "unresolved", "unresolved")$case, 2L)
    expect_identical(case("meets", "meets", "too_small", "meets")$case, 6L)
    three <- case("meets", "meets", "meets", "unresolved")
    expect_identical(c(three$case, three$proposed, three$proposed_from_25), c("3", "33", "33"))
    three <- case("unresolved", "meets", "meets", "meets")
    expect_true(is.na(three$proposed))
    expect_identical(three$proposed_from_25, "42")
    expect_identical(case("meets", "clearly_fails", "clearly_fails", "clearly_fails")$case, 4L)
    expect_identical(case("clearly_fails", "clearly_fails", "clearly_fails", "clearly_fails")$case, 5L)
    expect_identical(case("unresolved", "clearly_fails", "clearly_fails", "clearly_fails")$case, 6L)
    expect_identical(case("clearly_fails", "unresolved", "meets", "meets")$case, 6L)
})

test_that("KIT-366: the grid status follows the shipped rule on stored correlations, with the single-sample flag as recorded", {
    f <- data.frame(median_correlation = c(0.95, 0.85, 0.75, NA, 0.95), lowest_correlation = c(0.9, 0.6, 0.4, NA, 0.9),
        largest_sample_share = c(0.1, 0.1, 0.1, 0.1, 0.5), largest_sample_limit = c(0.3, 0.3, 0.3, 0.3, 0.3))
    s <- kit366_env$kit366GridStatus
    expect_identical(s(f, 0.8, 0.5), c("supported", "supported", "not_supported", "not_assessed", "not_supported"))
    expect_identical(s(f, 0.9, 0.5)[2L], "not_supported")
    expect_identical(s(f, 0.7, 0.3)[3L], "supported")
    expect_identical(s(f, 0.7, 0.5)[3L], "not_supported")
})

test_that("KIT-366: the harness override of the batch share is applied and restored", {
    skip_if_not_installed("MultiScholaR")
    ns <- asNamespace("MultiScholaR")
    name <- "INTEGRATION_SUPPORT_MAX_BATCH_SHARE"
    before <- get(name, envir = ns)
    samples <- sprintf("S%03d", 1:12)
    design <- kit366_env$kit366Design(c(5L, 4L, 3L))
    group <- unname(design$group[samples])
    inside <- kit366_env$kit366WithBatchShare(1, function() {
        list(limit = get(name, envir = ns), unit = get("integrationLeaveOutUnits", envir = ns)(samples, design$batch, group)$unit)
    })
    expect_identical(inside$limit, 1)
    expect_identical(inside$unit, "batch")
    expect_identical(get(name, envir = ns), before)
    expect_error(kit366_env$kit366WithBatchShare(1, function() stop("x")), "x")
    expect_identical(get(name, envir = ns), before)
    expect_identical(get("integrationLeaveOutUnits", envir = ns)(samples, design$batch, group)$unit,
        if (5 / 12 > before) "sample" else "batch")
})
