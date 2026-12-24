library(testthat)
# AUDIT PROBE (branch audit-designio-1225, never merged): the mixed-folder cases, with the helpers of the formula probe.
for (.apr_one in parse(testthat::test_path("test-e2e-audit-designio.R"))) {
  if (is.call(.apr_one) && (identical(.apr_one[[1L]], as.name("<-")) || identical(.apr_one[[1L]], as.name("for")))) eval(.apr_one)
}
test_that("APR lipidomics mixed folder", .apr_mix("lipid_canonical", "lipidomics"))
test_that("APR metabolomics mixed folder", .apr_mix("metab_lc", "metabolomics"))
test_that("APR LFQ mixed folder", .apr_mix("prot_lfq", "proteomics"))
