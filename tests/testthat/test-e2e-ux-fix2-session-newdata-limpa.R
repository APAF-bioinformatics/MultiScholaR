library(testthat)
source(testthat::test_path("uxn-newdata-body.R"), local = TRUE)
# No design is chosen by hand: after a session load and a new import the page must offer what a new project offers.
test_that("UXN limpa: data imported after a session load are the data analysed", {
  uxn_journey(.uxn_prot("prot_dia_limpa", shipped = TRUE), "limpa")
})
