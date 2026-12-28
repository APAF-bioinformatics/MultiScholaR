# G1-41, metabolomics. See helper-e2e-ux-new-import.R.
test_that("G1-41: metabolomics, a new import into a reopened project asks first", {
  .uxe_new_import_journey("metabolomics")
})
