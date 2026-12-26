source("tools/uxb1/v092-common.R")
Sys.setenv(AUDIT_CASES = "doses", UXB1_CASES = "none")
uxbV092("tests/testthat/test-e2e-audit-j.R", "prot_dia", 1L)
