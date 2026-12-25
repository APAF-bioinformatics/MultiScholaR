source("tools/uxb1/v092-common.R")
Sys.setenv(UXB1_CASES = "plain,numbers,letters,reimported,imported")
uxbV092("tests/testthat/test-e2e-ux-fix2-designio-i-n12.R", "prot_lfq", 5L)
