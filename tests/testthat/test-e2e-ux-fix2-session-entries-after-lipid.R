# Real browser, made-up data: see helper-e2e-ux-entries.R.

test_that("lipidomics: after a session file the Design page and Save hold that session's design", {
    .uxe_after_load("lipidomics")
})

test_that("lipidomics: a renamed sample, an .rds load and the same table again can be saved", {
    .uxe_rds_rename("lipidomics")
})
