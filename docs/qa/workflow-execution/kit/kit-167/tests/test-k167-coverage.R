# B5: V9's coverage generator (6.5), written before coverage-k167.R: the grid of 12 cells, the same
# table whatever the split over cores, the one-sided miss per cell, zero-width simulations counted
# as not covering, and a cell outside [0.93, 0.99] marking the regime failed.

cov <- k167Source("coverage-k167.R")

test_that("T-COV-1: the grid is the 12 cells of 6.5", {
    g <- cov$k167CoverageGrid()
    expect_identical(nrow(g), 12L)
    expect_setequal(g$n, c(1800L, 4500L))
    expect_setequal(g$k, c(20L, 100L))
    expect_setequal(g$w, c(0.05, 0.15, 0.25))
    expect_true(all(g$q == 0.8))
    expect_identical(g$cell, 1:12)
})

test_that("T-COV-2: the table is the same whatever the split over cores", {
    skip_if(.Platform$OS.type != "unix", "forked workers need a unix system")
    one <- cov$k167CoverageTable(nsim = 30L, seed = 167500L, levels = 0.95, target_sims = 100L,
                                 cells = 1:2, cores = 1L, size_scale = 0.05)
    two <- cov$k167CoverageTable(nsim = 30L, seed = 167500L, levels = 0.95, target_sims = 100L,
                                 cells = 1:2, cores = 2L, size_scale = 0.05)
    expect_identical(one, two)
    expect_true(all(c("cell", "level", "covered", "miss_low", "miss_high", "zero_width") %in% names(one)))
    expect_identical(sort(unique(one$cell)), c("1", "2"))
    expect_identical(sum(one$cell == "1"), 30L)
})

test_that("T-COV-3: a zero-width interval does not cover, and the share is kept", {
    d <- cov$k167Cover(statistic = 0.95, deletions = rep(0.95, 20L), target = 0.95, level = 0.95)
    expect_false(d$covered)
    expect_true(d$zero_width)
    d2 <- cov$k167Cover(statistic = 0.95, deletions = 0.95 + seq(-0.01, 0.01, length.out = 20L),
                        target = 0.95, level = 0.95)
    expect_true(d2$covered)
    expect_false(d2$zero_width)
    d3 <- cov$k167Cover(statistic = 0.95, deletions = 0.95 + seq(-0.01, 0.01, length.out = 20L),
                        target = 0.5, level = 0.95)
    expect_false(d3$covered)
    expect_true(d3$miss_low)
})

test_that("T-COV-4: a cell outside [0.93, 0.99] marks the regime failed", {
    tab <- data.frame(cell = c("1", "2", "3"), level = 0.95, coverage = c(0.95, 0.92, 0.995))
    b <- cov$k167CoverageBand(tab)
    expect_identical(b$pass, c(TRUE, FALSE, FALSE))
    expect_false(cov$k167RegimePasses(tab))
    expect_true(cov$k167RegimePasses(tab[1L, ]))
})
