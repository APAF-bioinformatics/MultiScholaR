# KIT-363: the shared routine that matches trained factors to planted scores gives known answers on a fixed table for two
# thresholds (KIT-363 uses 0.95, KIT-366 its own), and pairs samples by name.

source(testthat::test_path("..", "testdata", "integration", "factor_matching.R"), local = TRUE)

test_that("KIT-363: matchAbsoluteCorrelations on a fixed table, at 0.95 and at 0.9", {
    r <- rbind(
        s1 = c(f1 = 0.99, f2 = 0.10, f3 = 0.05, f4 = 0.02),
        s2 = c(f1 = 0.97, f2 = 0.20, f3 = 0.96, f4 = 0.01),
        s3 = c(f1 = 0.02, f2 = 0.93, f3 = 0.10, f4 = 0.03))
    high <- matchAbsoluteCorrelations(r, 0.95)
    expect_identical(high$best_factor, c("f1", "f1", "f2"))
    expect_identical(high$matched, c(TRUE, FALSE, FALSE))
    expect_identical(high$conflict, c(FALSE, TRUE, FALSE))
    expect_identical(high$factor, c("f1", NA, NA))
    low <- matchAbsoluteCorrelations(r, 0.9)
    expect_identical(low$matched, c(TRUE, FALSE, TRUE))
    expect_identical(low$conflict, c(FALSE, TRUE, FALSE))
    expect_identical(low$factor, c("f1", NA, "f2"))
    expect_equal(low$abs_r, c(0.99, 0.97, 0.93))
    # a value exactly at the threshold matches (>=)
    expect_true(matchAbsoluteCorrelations(rbind(s = c(f1 = 0.95)), 0.95)$matched)
})

test_that("KIT-363: matchFactorsToScores pairs samples by name, not by position", {
    ids <- paste0("S", 1:8)
    planted <- cbind(a = c(-1, -1, -1, -1, 1, 1, 1, 1), b = c(1, 2, 3, 4, 4, 3, 2, 1) - 2.5)
    rownames(planted) <- ids
    trained <- cbind(t1 = planted[, "a"] * 2, t2 = -planted[, "b"])
    rownames(trained) <- ids
    ok <- matchFactorsToScores(planted, trained[8:1, ], 0.95)
    expect_identical(ok$table$factor, c("t1", "t2"))
    moved <- trained
    rownames(moved) <- ids[c(2L, 5L, 1L, 7L, 3L, 8L, 4L, 6L)]
    expect_false(any(matchFactorsToScores(planted, moved, 0.95)$table$matched))
    rownames(moved) <- paste0("X", 1:8)
    expect_error(matchFactorsToScores(planted, moved, 0.95), "shared")
})
