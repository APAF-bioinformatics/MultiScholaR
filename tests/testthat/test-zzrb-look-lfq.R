library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR look-lfq", { zrGo("look-lfq", "prot_lfq", look = TRUE) })
