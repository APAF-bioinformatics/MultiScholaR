library(testthat)
source(testthat::test_path("aud-select-body.R"), local = TRUE)
test_that("the same without a session", { aud_select("n1", 25, load = FALSE) })
