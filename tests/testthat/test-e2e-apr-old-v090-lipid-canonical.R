library(testthat)
# AUDIT PROBE, never merged.
source(testthat::test_path("apr-helpers.R"), local = TRUE)
.apr_old_folder("v090", "lipid_canonical")
.apr_old_project("v090", "lipid_canonical")
