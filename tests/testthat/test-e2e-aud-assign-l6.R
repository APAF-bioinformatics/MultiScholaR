library(testthat)
source(testthat::test_path("aud-assign-body.R"), local = TRUE)
test_that("both groups after an import over a loaded session", { aud_select("l6", 16, one = aud_one) })
