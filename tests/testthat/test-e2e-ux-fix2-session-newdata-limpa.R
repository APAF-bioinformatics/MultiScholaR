library(testthat)
source(testthat::test_path("uxn-newdata-body.R"), local = TRUE)
test_that("UXN limpa: data imported after a session load are the data analysed", { uxn_journey(.uxn_prot("prot_dia_limpa"), "limpa") })
# This one finds a fault: after a session load, a new import leaves "No removal of unwanted variation" selected, where
# a new project has all proteins as controls.
test_that("UXN limpa with the shipped RUV choice: data imported after a session load are the data analysed", {
  uxn_journey(.uxn_prot("prot_dia_limpa", shipped = TRUE), "limpa-shipped")
})
