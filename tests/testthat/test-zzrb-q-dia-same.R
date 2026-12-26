library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR q-dia-same", { zrGo("q-dia-same", "prot_dia", character(0), character(0), "copied", "own", "", reopen = TRUE, report = TRUE, change = TRUE, quiet = "yes") })
