# Audit probe: two time-outs left red on purpose, to see what the run's own failure file shows (made-up data).
library(testthat)
aud <- new.env(parent = environment())
for (e in parse(testthat::test_path("test-ux-fix2-import-browser.R"))) {
  if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, aud)
}

test_that("AUD red 1: files chosen, the import never starts (through e2e_with_failure_artifacts)", {
  skip_if_no_e2e_browser()
  session <- aud$ux2Start("aud-red")
  e2e_with_failure_artifacts(session$driver, "aud-red", {
    aud$ux2Import(session$driver, aud$ux2TwoPlexTable(), "auto", aud$ux2Fasta())
    e2e_wait_for_step_status(session$driver, "proteomics", "setup_import", "complete", timeout = 10000L)
  })
})

test_that("AUD red 2: the same without the wrapper", {
  skip_if_no_e2e_browser()
  session <- aud$ux2Start("aud-red-bare")
  aud$ux2Import(session$driver, aud$ux2TwoPlexTable(), "auto", aud$ux2Fasta())
  e2e_wait_for_step_status(session$driver, "proteomics", "setup_import", "complete", timeout = 10000L)
})
