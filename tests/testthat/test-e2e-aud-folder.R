library(testthat)
source(testthat::test_path("aud-lnorm-common.R"), local = TRUE)

test_that("AUD classic DIA: a saved folder of another project imported after the question was answered", {
  skip_if_no_e2e_browser()
  a <- aud_open("AUDF-dia", "prot_dia")
  d <- a$driver
  on.exit(e2e_stop_driver(d), add = TRUE)
  a$start()
  sample <- c("Peptide QC", "Sample Quality", "peptide_qc-sample_filter-apply_sample_filter")
  rollup <- c("Peptide QC", "Precursor Rollup", "peptide_qc-rollup-apply_rollup")
  ask <- function(s) any(grepl(AUD_Q, a$ask(s[[1L]], s[[2L]], s[[3L]], 4), fixed = TRUE))
  a$part("J", {
    a$log("J first press asks:", ask(rollup))
    a$press(a$qc("peptide_qc-rollup-rollup_without_qvalue"))
    a$log("J rollup ran:", a$has("precursor_rollup")); a$settle(5)
    folder <- file.path(a$root, "elsewhere", "scripts", "proteomics")
    dir.create(folder, recursive = TRUE)
    files <- list.files(a$paths$source_dir, full.names = TRUE)
    file.copy(files[!dir.exists(files)], folder)
    dsg <- function(id) e2e_input_id("proteomics", "design", id)
    e2e_switch_workflow_tab(d, "proteomics", "design_matrix"); Sys.sleep(4)
    a$clear(); a$watch()
    a$log("J open:", a$press(dsg("show_import_modal"))); Sys.sleep(6)
    e2e_set_input(d, dsg("import_dir_text"), folder, wait = FALSE, timeout = 60000L); Sys.sleep(3)
    a$log("J import pressed:", a$press(dsg("confirm_import"))); Sys.sleep(8)
    a$log("J question:", paste(a$modal(), collapse = " ## "))
    a$log("J answered:", a$press(dsg("foreign_design_confirm")))
    for (i in 1:24) {
      Sys.sleep(5)
      busy <- isTRUE(d$get_js("document.documentElement.classList.contains('shiny-busy')"))
      if (!busy && i > 3) break
    }
    a$log("J waited", i * 5, "s; busy:", busy, "| disconnected:", d$get_js("!!document.getElementById('shiny-disconnected-overlay')"),
      "| dialogs:", paste(a$modal(), collapse = " ## "), "| said:", a$seen())
    a$log("J history:", paste(a$hist(), collapse = ","))
    a$log("J Sample Quality asks after the folder import:", ask(sample)); a$goback()
    a$log("J history:", paste(a$hist(), collapse = ","))
    a$log("J Precursor Rollup asks after the folder import:", ask(rollup)); a$goback()
    a$log("J history:", paste(a$hist(), collapse = ","))
  })
  succeed()
})
