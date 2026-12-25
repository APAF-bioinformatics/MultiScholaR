library(testthat)
# AUDIT PROBE, never merged.
source(testthat::test_path("apr-helpers.R"), local = TRUE)
.apr_case_old6("v092", "prot_lfq", "swap", c("data", "locked"))
