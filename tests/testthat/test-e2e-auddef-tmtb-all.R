library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD tmtb-all", { aud_journey("tmtb_all", load = .uxn_prot("prot_tmt", batch = TRUE), choices = list(norm = c(.aud_norm_all("none", rule = FALSE), norm_method = "quantile", ruv_grouping_variable = "batch"), da = modifyList(.aud_da_all, list(formula_string = "~ 0 + group + batch")))) })
