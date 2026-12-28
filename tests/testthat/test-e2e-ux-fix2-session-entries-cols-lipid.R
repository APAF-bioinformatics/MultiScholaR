# Real browser, made-up data: see helper-e2e-ux-entries.R.

test_that("lipidomics: the same file with other sample columns (by tick, fewer first) is not the same table", {
    .uxe_columns_case("lipidomics", "tick", "fewer")
})

test_that("lipidomics: the same file with other sample columns (by tick, all first) is not the same table", {
    .uxe_columns_case("lipidomics", "tick", "all")
})

test_that("lipidomics: the same file with other sample columns (by pattern, fewer first) is not the same table", {
    .uxe_columns_case("lipidomics", "pattern", "fewer")
})

test_that("lipidomics: the same file with other sample columns (by pattern, all first) is not the same table", {
    .uxe_columns_case("lipidomics", "pattern", "all")
})
