# The journey run scripts must end with a non-zero status on any failure or error.
library(testthat)

test_that("an error followed by a warning at the clean-up is counted, and so is a failure", {
    source(test_path("ux-layout-run-check.R"), local = TRUE)
    file <- withr::local_tempfile(fileext = ".R")
    writeLines(c('testthat::test_that("error then warning", {',
        '    withr::defer(warning("at the clean-up"))',
        '    testthat::expect_true(TRUE)',
        '    stop("on purpose")',
        '})',
        'testthat::test_that("failure", testthat::expect_true(FALSE))',
        'testthat::test_that("passes", testthat::expect_true(TRUE))'), file)
    result <- testthat::test_file(file, reporter = "silent", stop_on_failure = FALSE)
    counts <- uxRunCounts(result)
    expect_identical(counts$errors, c(1L, 0L, 0L))
    expect_identical(counts$failed, c(0L, 1L, 0L))
    expect_identical(counts$passed, c(1L, 0L, 1L))
})
