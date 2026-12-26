library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR dia-dir", { zrGo("dia-dir", "prot_dia", character(0), character(0), "copied", "none", "", reopen = TRUE, report = TRUE, change = FALSE) })
