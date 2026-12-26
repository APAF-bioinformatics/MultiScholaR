source("tools/uxb1/v092-common.R")
Sys.setenv(UXB1_CASES = "control", UXB1_OWN_OLD = "1")
uxbV092("tests/testthat/test-e2e-ux-fix2-designio-i-n12.R", "prot_lfq", 1L)
