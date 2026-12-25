library(testthat)
# AUDIT PROBE, never merged.
source(testthat::test_path("apr-helpers.R"), local = TRUE)
.apr_old_folder("stag", "metab_lc")
.apr_old_project("stag", "metab_lc")
