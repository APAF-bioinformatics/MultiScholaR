library(testthat)

# In the running app: a design file on its own (no data tables beside it) that lists exactly the imported samples is
# taken by "Import Existing Design" for lipids and metabolites. Lines starting `UXD` are what was found.

.uxd_import <- function(omic, lane_id) {
  skip_if_no_e2e_browser()
  root <- file.path(tempdir(), paste0("uxd-", omic, "-", Sys.getpid()))
  dir.create(root)
  driver <- e2e_new_app_driver(case_id = paste0("UXD-", omic), launch_surface = "run_app", timeout = 90000L,
    load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  e2e_with_failure_artifacts(driver, paste0("UXD-", omic), {
    e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
    e2e_select_omics(driver, omic, timeout = 60000L)
    e2e_complete_project_setup(driver, "uxd", root, timeout = 60000L)
    Sys.sleep(5)
    lane <- read_e2e_manifest()[[lane_id]]
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, omic)
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 180000L)
    design <- e2e_read_lane_design(lane)
    folder <- file.path(root, "given")
    dir.create(folder)
    utils::write.table(data.frame(Run = design$sample, group = design$group,
      replicates = stats::ave(seq_along(design$group), design$group, FUN = seq_along)),
      file.path(folder, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
    e2e_switch_workflow_tab(driver, omic, "design", timeout = 180000L)
    e2e_click_input_id(driver, e2e_input_id(omic, "design", "show_import_modal"), timeout = 120000L)
    dir_input <- e2e_input_id(omic, "design", "import_dir")
    e2e_wait_for_input_id(driver, dir_input, timeout = 120000L)
    e2e_set_input_and_idle(driver, dir_input, folder, timeout = 60000L)
    driver$get_js(paste0("window.__seen=[]; new MutationObserver(function(){",
      "document.querySelectorAll('.shiny-notification-content-text').forEach(function(e){var t=e.innerText.trim(); ",
      "if(t && window.__seen.indexOf(t)<0) window.__seen.push(t);});}).observe(document.body,",
      "{childList:true,subtree:true,characterData:true}); true"))
    e2e_click_input_id(driver, e2e_input_id(omic, "design", "confirm_import"), timeout = 120000L)
    end <- Sys.time() + 180
    repeat {
      said <- gsub("[[:space:]]+", " ", paste(unlist(driver$get_js("window.__seen")), collapse = " | "))
      if (grepl("Design saved|cannot be used|Invalid", said) || Sys.time() > end) break
      Sys.sleep(0.25)
    }
    cat("\nUXD", omic, "said:", said, "\n")
    expect_match(said, "Design saved", fixed = TRUE)
    expect_no_match(said, "cannot be used", fixed = TRUE)
  })
}

test_that("UXD metabolomics: a correct design file on its own is taken", {
  .uxd_import("metabolomics", "metab_lc")
})
test_that("UXD lipidomics: a correct design file on its own is taken", {
  .uxd_import("lipidomics", "lipid_canonical")
})
