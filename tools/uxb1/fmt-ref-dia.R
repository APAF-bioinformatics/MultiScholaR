source("tools/uxb1/v092-common.R")
Sys.setenv(UXB1_CASES = "swapped,renamed,removed")
uxbV092("tests/testthat/test-e2e-ux-fix2-designio-i-n12.R", "prot_dia", 3L)
