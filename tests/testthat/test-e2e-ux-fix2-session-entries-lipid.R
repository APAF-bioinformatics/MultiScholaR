library(testthat)

test_that("lipidomics: entries typed on the Design page are not lost to a session load or the same table again", {
  .uxe_journey("lipidomics")
})
