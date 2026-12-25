library(testthat)
# AUDIT PROBE, never merged.
source(testthat::test_path("apr-late.R"), local = TRUE)
.apr_make6("prot_lfq", "dated")
