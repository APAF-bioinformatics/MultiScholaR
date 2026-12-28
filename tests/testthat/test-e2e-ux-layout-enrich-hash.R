# The Enrichment journey's tables, by hash (both tools; the app's test mode answers for the services). Runs only when
# MULTISCHOLAR_ENRICH_HASH is set; its console lines are compared between the layout branch and its base.
library(testthat)

test_that("enrichment tables of both tools, by hash", {
  skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_ENRICH_HASH")), "MULTISCHOLAR_ENRICH_HASH is not set")
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["prot_dia"]]
  for (backend in c("gprofiler2", "clusterprofiler")) {
    case_id <- paste("ux-layout-enrich-hash", backend, sep = "-")
    root <- tempfile("hash-")
    dir.create(root)
    paths <- e2e_proteomics_project_paths(root, case_id)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    e2e_with_failure_artifacts(driver, case_id, {
      e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
      e2e_select_omics(driver, "proteomics", assert_digest = TRUE, timeout = 60000L)
      e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
      e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
      e2e_assert_project_dirs_exist(paths)
      guiEntryInstallUniprotCache(paths)
      e2e_upload_lane_inputs(driver, lane)
      # a press on the button while the file is still being read does nothing
      e2e_wait_for_idle(driver, duration = 2000L, timeout = 120000L)
      e2e_wait_for_js(driver, paste0("(function(){var b=document.querySelector('[data-testid=prot-import-process]');",
        "return !!b && !b.disabled && !b.classList.contains('disabled');})()"), timeout = 120000L)
      e2e_click_process_import(driver, "proteomics")
      e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
      e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
      e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
      e2e_run_prot_dia_qc(driver, timeout = 180000L)
      e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
      e2e_run_prot_dia_normalization_export(driver, timeout = 900000L)
      e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 900000L)
      e2e_run_prot_da(driver, timeout = 240000L)
      e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 240000L)
      e2e_run_prot_enrichment_backend(driver, backend = backend, expected_contrast = lane$expected_contrasts[[1]],
        timeout = 240000L)
      e2e_wait_for_step_status(driver, "proteomics", "enrichment_analysis", "complete", timeout = 240000L)
      files <- sort(list.files(paths$pathway_dir, pattern = "[.]tsv$", full.names = TRUE))
      expect_gt(length(files), 0L)
      for (file in files) message("ENRICHHASH ", backend, " ", basename(file), " ", unname(tools::md5sum(file)))
    })
    e2e_stop_driver(driver)
  }
})
