library(testthat)
source(testthat::test_path("aud-lnorm-common.R"), local = TRUE)

test_that("AUD classic DIA: the 1 % question", {
  skip_if_no_e2e_browser()
  a <- aud_open("AUDQ-dia", "prot_dia")
  d <- a$driver
  on.exit(e2e_stop_driver(d), add = TRUE)
  a$start()
  steps <- list(
    c("Peptide QC", "Precursor Rollup", "peptide_qc-rollup-apply_rollup"),
    c("Peptide QC", "Intensity Filter", "peptide_qc-intensity_filter-apply_intensity_filter"),
    c("Peptide QC", "Protein Evidence", "peptide_qc-protein_peptide_filter-apply_protein_peptide_filter"),
    c("Peptide QC", "Sample Quality", "peptide_qc-sample_filter-apply_sample_filter"),
    c("Peptide QC", "Replicate Filter", "peptide_qc-replicate_filter-apply_replicate_filter"),
    c("Peptide QC", "Imputation", "peptide_qc-imputation-apply_imputation"),
    c("Protein QC", "IQ Protein Rollup", "protein_qc-rollup-apply_iq_rollup"))
  sample <- steps[[4L]]
  asks <- function(s, wait = 2) any(grepl(AUD_Q, a$ask(s[[1L]], s[[2L]], s[[3L]], wait), fixed = TRUE))

  a$part("A every step asks, Go back changes nothing", {
    before <- a$files(); history <- a$hist()
    status <- e2e_state_digest(d)$tab_status
    for (s in steps) {
      expect_true(asks(s), info = s[[2L]])
      a$goback()
      expect_length(a$modal(), 0L)
      expect_identical(a$hist(), history, info = s[[2L]])
    }
    a$settle(5)
    after <- a$files()
    a$log("A files changed by Go back:", paste(union(setdiff(names(after), names(before)), names(before)[!before %in% after]), collapse = ", "))
    expect_identical(a$hist(), history)
    expect_identical(e2e_state_digest(d)$tab_status, status)
  })

  a$part("B double press asks once; double answer runs once with the entered number", {
    a$tab("Peptide QC", "Sample Quality")
    e2e_set_input_and_idle(d, a$qc("peptide_qc-sample_filter-min_peptides_per_sample"), 3, timeout = 60000L)
    a$clear(); a$watch()
    a$log("B", a$twice(a$qc(sample[[3L]])))
    a$settle(2)
    a$log("B dialogs after a double click:", length(a$modal()))
    expect_length(a$modal(), 1L)
    a$press(a$qc(sample[[3L]])) # a later second press, behind the dialog
    a$settle(2)
    a$log("B dialogs after a third press 2 s later:", length(a$modal()))
    expect_length(a$modal(), 1L)
    expect_false("sample_filtered" %in% a$hist())
    a$log("B answer:", a$twice(a$qc("peptide_qc-sample_filter-sample_without_qvalue")))
    expect_true(a$has("sample_filtered"))
    a$settle(6)
    a$log("B history:", paste(a$hist(), collapse = ","), "| dialogs left:", length(a$modal()), "| said:", a$seen())
    a$log("B result:", gsub("\\s+", " ", a$text(a$qc("peptide_qc-sample_filter-sample_results"))))
    expect_identical(a$hist(), c("raw_data_s4", "sample_filtered"))
    expect_length(a$modal(), 0L)
  })

  a$part("C later steps do not ask again", {
    for (s in steps[c(1L, 5L, 6L, 7L)]) {
      expect_false(asks(s, 4), info = s[[2L]])
      state <- c("Precursor Rollup" = "precursor_rollup", "Replicate Filter" = "replicate_filtered", "Imputation" = "imputed",
        "IQ Protein Rollup" = "protein_s4_created")[[s[[2L]]]]
      ok <- a$has(state)
      a$log("C", s[[2L]], "ran:", ok)
      expect_true(ok, info = s[[2L]])
      a$settle(4)
    }
  })

  a$part("D a peptide step after the protein rollup", {
    a$ask("Peptide QC", "Intensity Filter", steps[[2L]][[3L]], 3)
    a$goback()
    a$ask("Peptide QC", "Protein Evidence", steps[[3L]][[3L]], 3)
    a$goback()
    a$log("D history:", paste(a$hist(), collapse = ","))
  })

  a$part("E the filter applied late, then no question", {
    a$ask("Peptide QC", "Q-Value Filter", "peptide_qc-qvalue_filter-apply_qvalue_filter", 4)
    expect_true(a$has("qvalue_filtered"))
    a$settle(5)
    a$log("E result:", gsub("\\s+", " ", a$text(a$qc("peptide_qc-qvalue_filter-qvalue_results"))), "| history:", paste(a$hist(), collapse = ","))
    expect_false(asks(sample, 4))
    expect_true(a$has("sample_filtered"))
    a$settle(5)
  })

  undo_qvalue <- function() {
    a$tab("Peptide QC", "Q-Value Filter")
    a$press(a$qc("peptide_qc-qvalue_filter-revert_qvalue"))
    a$settle(3)
    a$log("undo dialog:", paste(a$modal(), collapse = " ## "))
    a$press(a$qc("peptide_qc-qvalue_filter-revert_qvalue_confirm"))
    a$settle(5)
    a$log("after undo:", paste(a$hist(), collapse = ","))
  }

  a$part("F Undo of the Q-value filter makes it ask again", {
    undo_qvalue()
    expect_identical(a$hist(), "raw_data_s4")
    expect_true(asks(sample))
    a$goback()
  })

  a$part("H a new import makes it ask again", {
    expect_true(asks(sample))
    a$press(a$qc("peptide_qc-sample_filter-sample_without_qvalue"))
    expect_true(a$has("sample_filtered"))
    a$settle(5)
    a$import()
    a$save_design()
    a$log("H history after the import:", paste(a$hist(), collapse = ","))
    expect_true(asks(sample))
    a$press(a$qc("peptide_qc-sample_filter-sample_without_qvalue"))
    expect_true(a$has("sample_filtered"))
    a$settle(5)
  })

  a$part("I a checkpoint loaded makes it ask again", {
    a$press("proteomics_workflow-save_peptide_checkpoint")
    a$settle(10)
    archive <- list.files(a$root, "[.]msdia[.]tar$", recursive = TRUE, full.names = TRUE)
    a$log("I archives:", paste(basename(archive), collapse = ","), "| status:", a$text("proteomics_workflow-peptide_checkpoint_status"))
    copy <- file.path(a$root, "checkpoint_copy.msdia.tar")
    file.copy(archive[[length(archive)]], copy)
    e2e_upload_file(d, "proteomics_workflow-peptide_checkpoint_upload", copy)
    a$settle(5)
    a$press("proteomics_workflow-open_peptide_checkpoint")
    a$settle(5)
    a$log("I open dialog:", paste(a$modal(), collapse = " ## "))
    d$get_js("Array.from(document.querySelectorAll('.modal-footer button')).filter(function(b){return !/cancel|keep|go back/i.test(b.innerText);}).forEach(function(b){b.click();}); true")
    a$settle(10)
    a$log("I status:", a$text("proteomics_workflow-peptide_checkpoint_status"), "| history:", paste(a$hist(), collapse = ","))
    expect_true(asks(steps[[1L]]))
    a$press(a$qc("peptide_qc-rollup-rollup_without_qvalue"))
    expect_true(a$has("precursor_rollup"))
    a$settle(5)
  })

  a$part("J a saved folder of another project imported", {
    folder <- file.path(a$root, "elsewhere", "scripts", "proteomics")
    dir.create(folder, recursive = TRUE)
    files <- list.files(a$paths$source_dir, full.names = TRUE)
    file.copy(files[!dir.exists(files)], folder)
    a$log("J folder:", paste(list.files(folder), collapse = ","))
    dsg <- function(id) e2e_input_id("proteomics", "design", id)
    e2e_switch_workflow_tab(d, "proteomics", "design_matrix")
    e2e_click_input_id(d, dsg("show_import_modal"), timeout = 120000L)
    e2e_wait_for_input_id(d, dsg("import_dir_text"), timeout = 60000L)
    e2e_set_input_and_idle(d, dsg("import_dir_text"), file.path(a$root, "elsewhere", "scripts", "proteomics"), timeout = 60000L)
    a$clear(); a$watch()
    e2e_click_input_id(d, dsg("confirm_import"), timeout = 120000L)
    e2e_answer_start_again(d, timeout = 180000L)
    a$settle(15)
    a$log("J dialogs:", paste(a$modal(), collapse = " ## "), "| said:", a$seen(), "| history:", paste(a$hist(), collapse = ","))
    a$log("J asks after the folder import:", asks(sample, 4))
  })
  succeed()
})
