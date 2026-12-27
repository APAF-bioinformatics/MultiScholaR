library(testthat)
source(testthat::test_path("aud-select-body.R"), local = TRUE)
test_that("sample choice after an import over a loaded session", { aud_select("l6", 18) })
