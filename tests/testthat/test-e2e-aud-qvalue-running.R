library(testthat)
source(testthat::test_path("aud-lnorm-common.R"), local = TRUE)

test_that("AUD classic DIA: a step pressed while the Q-value filter still runs", {
  skip_if_no_e2e_browser()
  a <- aud_open("AUDR-dia", "prot_dia")
  d <- a$driver
  on.exit(e2e_stop_driver(d), add = TRUE)
  a$start()
  a$part("G", {
    a$tab("Peptide QC", "Sample Quality")
    a$tab("Peptide QC", "Precursor Rollup")
    a$tab("Peptide QC", "Q-Value Filter")
    a$clear(); a$watch()
    a$log("G first press:", a$press(a$qc("peptide_qc-qvalue_filter-apply_qvalue_filter")))
    for (i in 1:25) { Sys.sleep(0.2); if (nzchar(a$said())) break }
    a$log("G said before the second press:", a$said())
    a$log("G second press (Sample Quality):", a$press(a$qc("peptide_qc-sample_filter-apply_sample_filter")))
    for (i in 1:12) { Sys.sleep(0.25); if (length(a$modal())) break }
    a$log("G dialogs:", length(a$modal()), "|", paste(a$modal(), collapse = " ## "), "| said:", a$seen())
    a$log("G answer Go on:", a$press(a$qc("peptide_qc-sample_filter-sample_without_qvalue")))
    Sys.sleep(1)
    a$log("G after the answer: dialogs", length(a$modal()), "| said:", a$seen())
    a$has("qvalue_filtered")
    a$settle(4)
    a$log("G once the filter ended: history", paste(a$hist(), collapse = ","), "| dialogs:", paste(a$modal(), collapse = " ## "), "| said:", a$seen())
    a$goback()
    a$settle(5)
    a$log("G end: history", paste(a$hist(), collapse = ","))
  })
  succeed()
})
