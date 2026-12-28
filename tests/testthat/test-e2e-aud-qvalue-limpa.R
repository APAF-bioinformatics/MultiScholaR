library(testthat)
source(testthat::test_path("aud-lnorm-common.R"), local = TRUE)

test_that("AUD DIA with limpa: the 1 % question, the late steps, and the RUV files of an earlier normalisation in an odd folder", {
  skip_if_no_e2e_browser()
  a <- aud_open("AUDQ-limpa", "prot_dia_limpa", paste0("Odd [a-c] {x} it's ", Sys.getpid()))
  a$route <- "DIA_LIMPA"
  d <- a$driver
  on.exit(e2e_stop_driver(d), add = TRUE)
  a$start()
  steps <- list(
    c("Peptide QC", "Precursor Rollup", "peptide_qc-rollup-apply_rollup", "precursor_rollup"),
    c("Peptide QC", "Log2 Matrix", "peptide_qc-log2_matrix-apply_log2_matrix", "log2_matrix"),
    c("Peptide QC", "Peptide Accession Cleanup", "peptide_qc-accession_cleanup-apply_peptide_accession", "peptide_accession_cleaned"),
    c("Protein QC", "DPC Quantification", "protein_qc-dpc_quant-apply_dpc_quant", "protein_dpc_quant"),
    c("Protein QC", "Between-Sample Normalisation", "protein_qc-normalisation-apply_protein_normalisation", "protein_normalised"),
    c("Protein QC", "Peptide Count Filter", "protein_qc-peptide_count-apply_peptide_count", "peptide_count_filtered"))
  asks <- function(s, wait = 2) any(grepl(AUD_Q, a$ask(s[[1L]], s[[2L]], s[[3L]], wait), fixed = TRUE))

  a$part("A from the import: which steps ask", {
    history <- a$hist()
    for (s in steps[1:3]) {
      expect_true(asks(s), info = s[[2L]])
      a$goback()
      expect_identical(a$hist(), history, info = s[[2L]])
    }
    a$log("A DPC Quantification straight from the import asks:", asks(steps[[4L]], 6))
    a$goback()
    a$log("A history:", paste(a$hist(), collapse = ","))
  })
  a$part("B answered once at the rollup, the whole route runs without another question", {
    expect_true(asks(steps[[1L]]))
    a$press(a$qc("peptide_qc-rollup-rollup_without_qvalue"))
    expect_true(a$has("precursor_rollup"))
    a$settle(5)
    for (s in steps[2:6]) {
      expect_false(asks(s, 5), info = s[[2L]])
      expect_true(a$has(s[[4L]], 240), info = s[[2L]])
      a$settle(5)
    }
    a$log("B last step says:", gsub("\\s+", " ", a$text(a$qc("protein_qc-peptide_count-peptide_count_results"))), "| said:", a$seen())
    a$log("B history:", paste(a$hist(), collapse = ","))
  })
  a$part("C peptide steps after DPC Quantification", {
    a$log("C Log2 again:"); a$ask("Peptide QC", "Log2 Matrix", steps[[2L]][[3L]], 3)
  })

  norm <- function(id) e2e_input_id("proteomics", "norm", id)
  qcdir <- a$paths$protein_qc_dir
  ruv <- function() list.files(qcdir, pattern = "^ruv_|results_cln|_notes")
  a$part("D normalisation with the RUV covariates in a folder with brackets, then undo, then a normalisation again", {
    writeLines("mine", file.path(qcdir, "ruv_notes.tsv"))
    e2e_switch_workflow_tab(d, "proteomics", "normalization")
    a$log("D RUV option shown:", d$get_js(sprintf("(document.querySelector('input[name=\"'+%s+'\"]:checked')||{}).value||''", aud_js(norm("ruv_mode")))))
    # Apply and Skip before the normalisation
    a$clear(); a$watch()
    e2e_set_input_and_idle(d, norm("norm_qc_tabs"), "Correlation Filtering", timeout = 120000L)
    a$log("D apply before:", a$press(norm("apply_correlation_filter"))); a$settle(4); a$log("D said:", a$seen())
    a$clear(); a$watch()
    a$log("D skip before:", a$press(norm("skip_correlation_filter"))); a$settle(4); a$log("D said:", a$seen())
    a$log("D run button text:", a$text(norm("run_normalization")))
    e2e_click_testid(d, "prot-norm-run", timeout = 240000L)
    a$settle(20)
    e2e_set_input_and_idle(d, norm("min_pearson_correlation_threshold"), 0.5, timeout = 240000L)
    e2e_click_input_id(d, norm("apply_correlation_filter"), timeout = 240000L)
    expect_true(a$has("correlation_filtered", 240))
    a$settle(10)
    a$press(norm("apply_ruv_covariates"))
    expect_true(a$has("ruv_covariates", 240) || a$has("ruv_corrected", 5))
    a$settle(15)
    a$log("D files after the covariates:", paste(ruv(), collapse = ","))
    expect_true("ruv_covariates_design.tsv" %in% ruv())
    # Run Normalization again on the RUV result: the covariates' files belong to the current result
    a$clear(); a$watch()
    a$log("D run again:", a$press(norm("run_normalization")))
    a$settle(25)
    a$log("D after Run again on the RUV result: history", paste(a$hist(), collapse = ","), "| files:", paste(ruv(), collapse = ","), "| said:", a$seen())
    # Undo the last quality-control step, apply it again, normalise again
    for (i in 1:5) {
      a$tab("Protein QC", "Peptide Count Filter")
      a$press(a$qc("protein_qc-peptide_count-revert_peptide_count")); a$settle(3)
      a$log("D undo dialog:", paste(a$modal(), collapse = " ## "))
      d$get_js("document.querySelectorAll('.modal-footer [id$=\"_confirm\"]').forEach(function(b){b.click();}); true"); a$settle(5)
      a$log("D history after undo", i, ":", paste(a$hist(), collapse = ","), "| files:", paste(ruv(), collapse = ","))
      if (!"peptide_count_filtered" %in% a$hist()) break
    }
    a$ask("Protein QC", "Peptide Count Filter", steps[[6L]][[3L]], 5)
    a$has("peptide_count_filtered", 240); a$settle(5)
    a$log("D files before the new run:", paste(ruv(), collapse = ","))
    e2e_switch_workflow_tab(d, "proteomics", "normalization")
    a$clear(); a$watch()
    a$log("D new run:", a$press(norm("run_normalization")))
    a$settle(30)
    a$log("D files after the new run:", paste(ruv(), collapse = ","), "| said:", a$seen(), "| history:", paste(a$hist(), collapse = ","))
    a$log("D in the scripts folder:", paste(list.files(a$paths$source_dir, "ruv"), collapse = ","))
    a$log("D whole folder:", paste(list.files(qcdir), collapse = ","))
    expect_true("ruv_notes.tsv" %in% ruv())
    expect_false(any(c("ruv_covariates_design.tsv", "ruv_adjusted_protein_matrix.tsv", "ruv_covariates_optimization.tsv",
      "ruv_covariates_cancor.png") %in% ruv()))
  })
  succeed()
})
