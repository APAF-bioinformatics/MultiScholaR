library(testthat)
# AUDIT PROBE, never merged.
source(testthat::test_path("apr-helpers.R"), local = TRUE)
.apr_old_folder("stag", "trx_screen")
.apr_old_project("stag", "trx_screen")
