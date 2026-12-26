library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR look-dia", { zrGo("look-dia", "prot_dia", look = TRUE) })
