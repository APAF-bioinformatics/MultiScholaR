source("tools/uxb1/v092-common.R")
Sys.setenv(AUDIT_CASES = "comparisons", UXB1_CASES = "none")
uxbV092("tests/testthat/test-e2e-audit-i.R", "prot_lfq", 1L)
