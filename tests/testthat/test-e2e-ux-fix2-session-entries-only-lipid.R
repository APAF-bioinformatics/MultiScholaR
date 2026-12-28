# Real browser, made-up data: see helper-e2e-ux-entries.R.

test_that("lipidomics: after a session file, the page has a QC sample and the session none: the page lists the session's", {
    .uxe_only("lipidomics", "page_qc")
})

test_that("lipidomics: after a session file, the session has a QC sample and the page none: the page lists the session's", {
    .uxe_only("lipidomics", "session_qc")
})

test_that("lipidomics: after a session file, only the group order differs: the page lists the session's", {
    .uxe_only("lipidomics", "order")
})
