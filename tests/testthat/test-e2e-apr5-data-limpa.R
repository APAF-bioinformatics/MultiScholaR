library(testthat)
# AUDIT PROBE, never merged.
source(testthat::test_path("apr-helpers.R"), local = TRUE)
.apr_no_uniprot <- TRUE; Sys.setenv(https_proxy = "http://127.0.0.1:9", http_proxy = "http://127.0.0.1:9", HTTPS_PROXY = "http://127.0.0.1:9", HTTP_PROXY = "http://127.0.0.1:9", no_proxy = "localhost,127.0.0.1", NO_PROXY = "localhost,127.0.0.1")
.apr_case_data2("prot_dia_limpa")
