library(testthat)
source(testthat::test_path("aud-assign-body.R"), local = TRUE)
test_that("both groups, then the next choice across the clear", { aud_select("n1", 16, load = FALSE, one = aud_one) })
