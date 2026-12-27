library(testthat)
source(testthat::test_path("aud-assign-body.R"), local = TRUE)
test_that("both groups without a session", { aud_select("n1", 20, load = FALSE, one = aud_one) })
