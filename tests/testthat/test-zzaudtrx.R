test_that("audit trx page lines", {
  env <- new.env(parent = environment(aud)); for (e in parse(testthat::test_path("test-e2e-ux-fix2-designio-b.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, env)
  for (x in list(c("trx_screen", "transcriptomics"), c("metab_lc", "metabolomics"))) tryCatch(env$.uxd_labels(x[1], x[2]), error = function(e) aud(x[1], "ERROR", substr(gsub("\\s+", " ", conditionMessage(e)), 1, 800)))
  testthat::succeed()
})
