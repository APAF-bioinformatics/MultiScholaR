library(testthat)
source(testthat::test_path("aud-assign-body.R"), local = TRUE)
test_that("both groups, then the next choice across the clear", { aud_select("l3", 16, load = TRUE, one = aud_one) })
