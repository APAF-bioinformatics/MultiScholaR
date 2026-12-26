library(testthat)
source(testthat::test_path("uxn-newdata-body.R"), local = TRUE)
test_that("UXN rna: data imported after a session load are the data analysed", { uxn_journey(.uxn_rna(), "rna") })
