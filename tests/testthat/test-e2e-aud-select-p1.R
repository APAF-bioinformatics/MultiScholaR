library(testthat)
source(testthat::test_path("aud-select-body.R"), local = TRUE)
test_that("the same, ten seconds after the page opened", { aud_select("p1", 16, pause = 10) })
