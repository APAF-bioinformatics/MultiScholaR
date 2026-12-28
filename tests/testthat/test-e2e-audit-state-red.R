# Audit probe: two time-outs left red on purpose, to see what the run's own failure file shows (made-up data).
library(testthat)
aud <- new.env(parent = environment())
for (e in parse(testthat::test_path("test-ux-fix2-import-browser.R"))) {
  if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, aud)
}

test_that("AUD red: a question is open and nobody answers (through e2e_with_failure_artifacts)", {
  skip_if_no_e2e_browser()
  session <- aud$ux2Start("aud-red")
  path <- tempfile("channel-", fileext = ".txt")
  writeLines(c("Accession\tAbundance: F1: 126, A\tAbundance: F1: 129-X, B", "P1\t1\t2"), path)
  e2e_with_failure_artifacts(session$driver, "aud-red", {
    aud$ux2Import(session$driver, path, "pd_tmt", aud$ux2Fasta())
    e2e_click_process_import(session$driver, "proteomics")
    e2e_wait_for_step_status(session$driver, "proteomics", "setup_import", "complete", timeout = 10000L)
  })
})
