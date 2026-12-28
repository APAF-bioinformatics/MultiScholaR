# Real browser, made-up data: see helper-e2e-ux-entries.R.

test_that("metabolomics: after a session file the Design page and Save hold that session's design", {
    .uxe_after_load("metabolomics")
})

test_that("metabolomics: a renamed sample, an .rds load and the same table again can be saved", {
    .uxe_rds_rename("metabolomics")
})
