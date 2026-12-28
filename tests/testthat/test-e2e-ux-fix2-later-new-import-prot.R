# G1-41, proteomics. See helper-e2e-ux-new-import.R.
test_that("G1-41: proteomics, a new import into a reopened project asks first", {
  .uxe_new_import_journey("proteomics")
})
