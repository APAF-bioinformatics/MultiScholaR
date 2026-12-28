# Real browser, made-up data: see helper-e2e-ux-entries.R.

test_that("metabolomics: the same file with other sample columns (by tick, fewer first) is not the same table", {
    .uxe_columns_case("metabolomics", "tick", "fewer")
})

test_that("metabolomics: the same file with other sample columns (by tick, all first) is not the same table", {
    .uxe_columns_case("metabolomics", "tick", "all")
})

test_that("metabolomics: the same file with other sample columns (by pattern, fewer first) is not the same table", {
    .uxe_columns_case("metabolomics", "pattern", "fewer")
})

test_that("metabolomics: the same file with other sample columns (by pattern, all first) is not the same table", {
    .uxe_columns_case("metabolomics", "pattern", "all")
})
