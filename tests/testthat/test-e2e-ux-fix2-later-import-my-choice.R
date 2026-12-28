library(testthat)
source(testthat::test_path("uxn-newdata-body.R"), local = TRUE)

# In the real app: a metabolomics session with a significance threshold and a fold-change cutoff of 0.1 is loaded. The
# threshold is changed away and back to 0.1 by hand, and the cutoff is changed while the next import runs. Both are the
# user's choices and must stay after that import. Lines starting `UXY` are what was found.

test_that("UXY metabolomics: choices made after a load stay through a new import", {
  skip_if_no_e2e_browser()
  family <- .uxn_wide("metabolomics")
  omic <- family$omic
  lane <- read_e2e_manifest()[["metab_gc"]]
  root <- file.path(tempdir(), paste0("E2E-UXY-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- family$paths(root, "UXY-a")
  run <- function(code, reopen = FALSE) {
    driver <- .uxn_start(omic, "UXY-a", root, reopen)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, "UXY-a", code(driver))
  }
  run(function(driver) {
    family$analyse(driver, family$seed, paths, ready = function(driver) .uxn_choose(driver, omic, family$choices))
    .uxn_export_again(driver, omic, paths, family$export)
  })
  .uxn_wait_for_file(file.path(paths$source_dir, "filtered_session_latest.json"))
  archives <- .uxn_archives(paths)
  archive <- archives[[which.max(as.numeric(file.mtime(archives)))]]
  threshold <- e2e_input_id(omic, "da", "da_q_val_thresh")
  cutoff <- e2e_input_id(omic, "da", "treat_lfc_cutoff")
  run(reopen = TRUE, function(driver) {
    value <- function(id) driver$get_js(sprintf("String(document.getElementById('%s').value)", id))
    family$analyse(driver, .uxn_alter(family$seed), paths, design_only = TRUE)
    family$load(driver, archive)
    e2e_switch_workflow_tab(driver, omic, "de", timeout = 240000L)
    Sys.sleep(5)
    cat("\nUXY after the load:", value(threshold), value(cutoff), "\n")
    expect_identical(c(value(threshold), value(cutoff)), c("0.1", "0.1"))
    e2e_set_input_and_idle(driver, threshold, 0.2, timeout = 120000L)
    e2e_set_input_and_idle(driver, threshold, 0.1, timeout = 120000L)
    e2e_switch_workflow_tab(driver, omic, "import", timeout = 240000L)
    upload <- e2e_upload_lane_inputs
    environment(upload) <- list2env(list(e2e_lane_seed_path = function(...) family$seed), parent = environment(upload))
    upload(driver, lane)
    e2e_click_process_import(driver, omic)
    Sys.sleep(3)
    e2e_wait_for_idle(driver, timeout = 240000L)
    # The choice is made once the page shows the server busy with the answered question: the import is then running.
    asked <- driver$get_js(sprintf(paste0("(function(){var b=document.querySelector('[id$=\"reimport_confirm\"]'); ",
      "if(!b) return false; window.uxy = 'not made'; window.jQuery(document).one('shiny:busy', function(){ ",
      "setTimeout(function(){ window.uxy = 'made, server busy: ' + ",
      "document.documentElement.classList.contains('shiny-busy'); ",
      "window.jQuery('#%s').val('0.3').trigger('change'); }, 100); }); b.click(); return true;})()"), cutoff))
    expect_true(isTRUE(asked))
    Sys.sleep(3)
    e2e_wait_for_idle(driver, timeout = 240000L)
    cat("\nUXY the choice was", driver$get_js("window.uxy"), "\n")
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 180000L)
    e2e_switch_workflow_tab(driver, omic, "de", timeout = 240000L)
    Sys.sleep(5)
    e2e_wait_for_idle(driver, timeout = 240000L)
    cat("\nUXY after the new import: threshold (changed away and back)", value(threshold),
      "cutoff (changed during the import)", value(cutoff), "\n")
    expect_identical(value(threshold), "0.1")
    expect_identical(value(cutoff), "0.3")
  })
})
