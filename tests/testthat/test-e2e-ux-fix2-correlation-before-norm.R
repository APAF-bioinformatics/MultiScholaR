library(testthat)

# The app: "Apply Correlation Filter" and "Skip" pressed before the normalisation say to run it first.

test_that("E2E-CBN: Apply and Skip before the normalisation say what to do", {
  skip_if_no_e2e_browser()
  for (omic in c("lipidomics", "metabolomics", "proteomics", "transcriptomics")) {
    case_id <- paste0("E2E-CBN-", omic)
    app <- .uxe_window(omic, case_id)
    driver <- app$driver
    family <- .uxe_family(omic)
    e2e_with_failure_artifacts(driver, case_id, {
      # Up to the end of quality control: the data are ready and nothing is normalised.
      if (identical(omic, "transcriptomics")) {
        helpers <- new.env(parent = environment())
        for (e in parse(testthat::test_path("test-e2e-trx-journey.R"))) {
          if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, helpers)
        }
        family$import(app)
        design <- utils::read.delim(file.path(dirname(family$seed), "design_matrix.tab"), stringsAsFactors = FALSE)
        helpers$.e2e_trx_design(driver, design, 300000L)
        e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 300000L)
        helpers$.e2e_trx_qc(driver, 300000L)
      } else {
        lane <- read_e2e_manifest()[[c(proteomics = "prot_lfq", lipidomics = "lipid_canonical",
          metabolomics = "metab_gc")[[omic]]]]
        if (identical(omic, "proteomics")) guiEntryInstallUniprotCache(e2e_proteomics_project_paths(app$root, case_id))
        family$import(app)
        switch(omic, proteomics = e2e_complete_prot_design_from_manifest(driver, lane, timeout = 180000L),
          lipidomics = e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L),
          metabolomics = e2e_complete_metab_design_from_manifest(driver, lane, timeout = 180000L))
        e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
        switch(omic, proteomics = e2e_run_prot_protein_qc(driver, timeout = 180000L),
          lipidomics = e2e_run_lipid_qc_finalize(driver, timeout = 180000L),
          metabolomics = e2e_run_metab_qc_finalize(driver, timeout = 180000L))
      }
      e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 300000L)
      app$tab("norm")
      for (button in c("apply_correlation_filter", "skip_correlation_filter")) {
        driver$get_js(paste0("document.querySelectorAll('.shiny-notification').forEach(function(n){n.remove();}); true"))
        e2e_click_input_id(driver, e2e_input_id(omic, "norm", button), timeout = 120000L)
        e2e_wait_for_idle(driver, timeout = 120000L)
        Sys.sleep(2)
        said <- as.character(driver$get_js(paste("Array.from(document.querySelectorAll('.shiny-notification')).map(",
          "function(n){return n.innerText;}).join(' | ')")))
        message(sprintf("%s %s: %s", case_id, button, said))
        expect_match(said, "Run the normalisation first", fixed = TRUE, info = paste(omic, button))
      }
    })
    e2e_stop_driver(driver)
  }
})
