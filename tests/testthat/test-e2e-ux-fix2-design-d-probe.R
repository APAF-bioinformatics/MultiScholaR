library(testthat)

# Probe (not an assertion of behaviour): after reopening and Load Filtered Session, what the Design page lists and what
# one click on Save Design does to the saved design. Lines starting `UXP` are what the run found.

for (.uxp_file in c("test-e2e-ux-fix2-designio-b.R", "test-e2e-ux-fix2-designio-b-reload.R")) {
  for (.uxp_call in parse(testthat::test_path(.uxp_file))) {
    if (is.call(.uxp_call) && identical(.uxp_call[[1L]], as.name("<-"))) eval(.uxp_call)
  }
}

.uxp_files <- function(dir) {
  files <- list.files(dir, pattern = "^(design_matrix[.]tab|contrast_strings[.]tab|data_cln.*[.]tab|manifest[.]json|config[.]ini)$")
  stats::setNames(unname(tools::md5sum(file.path(dir, files))), files)
}

.uxp_page <- function(app, when) {
  .uxd_tab(app)
  Sys.sleep(3)
  text <- function(output) substr(gsub("[[:space:]]+", " ", .uxr_js(app, sprintf(
    "(function(){var e=document.getElementById(%s); return e ? e.innerText : 'absent';})()",
    jsonlite::toJSON(.uxd_builder(app, output), auto_unbox = TRUE)))), 1L, 300L)
  cat("UXP", app$label, when, "| design table:", text("data_table"), "\n")
  cat("UXP", app$label, when, "| comparisons:", text("defined_contrasts_display"), "\n")
}

.uxp_lane <- function(lane_id, omic) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  root <- file.path(tempdir(), paste0("uxp-", lane_id, "-", Sys.getpid()))
  dir.create(root)
  start <- function(reuse, envir = parent.frame()) {
    driver <- e2e_new_app_driver(case_id = paste0("UXP", if (reuse) "B", "-", lane_id), launch_surface = "run_app",
      timeout = 90000L, load_timeout = 180000L)
    withr::defer(e2e_stop_driver(driver), envir = envir)
    e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
    e2e_select_omics(driver, omic, assert_digest = TRUE, timeout = 60000L)
    e2e_complete_project_setup(driver, "uxp", root, timeout = 60000L)
    if (reuse) {
      Sys.sleep(2)
      e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
    }
    Sys.sleep(3)
    list(driver = driver, omic = omic, label = lane_id,
      source_dir = file.path(e2e_project_base_dir(root, "uxp"), "scripts", omic))
  }
  prot <- identical(omic, "proteomics")
  cache <- function() if (prot) guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, "uxp"))

  first <- start(FALSE)
  e2e_with_failure_artifacts(first$driver, first$label, {
    if (prot) {
      cache()
      e2e_wait_for_selector(first$driver, "prot-import-process", timeout = 180000L)
      e2e_wait_for_idle(first$driver, timeout = 180000L)
    }
    if (identical(omic, "transcriptomics")) {
      e2e_upload_file(first$driver, e2e_input_id(omic, "import", "assay1_file_std"), e2e_lane_seed_path(lane))
      e2e_wait_for_idle(first$driver, timeout = 180000L)
      e2e_click_testid(first$driver, "trx-import-process", timeout = 180000L)
    } else {
      e2e_upload_lane_inputs(first$driver, lane)
      e2e_click_process_import(first$driver, omic)
    }
    e2e_wait_for_step_status(first$driver, omic, "setup_import", "complete", timeout = 180000L)
    .uxd_design(first, lane)
    .uxp_page(first, "control, after the save")
    if (identical(omic, "transcriptomics")) {
      e2e_switch_workflow_tab(first$driver, omic, "qc", timeout = 180000L)
      e2e_click_testid(first$driver, "trx-qc-apply-filter", timeout = 240000L)
      e2e_wait_for_r6_state(first$driver, omic, "trx_expression_filtered", timeout = 240000L)
      e2e_set_input_and_idle(first$driver, e2e_input_id(omic, "qc", "trx_qc_tabs"), "Finalize QC", timeout = 120000L)
      e2e_click_input_id(first$driver, e2e_input_id(omic, "qc", "s4_finalize-finalize_qc"), timeout = 120000L)
      e2e_wait_for_step_status(first$driver, omic, "quality_control", "complete", timeout = 240000L)
      e2e_switch_workflow_tab(first$driver, omic, "norm", timeout = 120000L)
      e2e_click_testid(first$driver, "trx-norm-run", timeout = 240000L)
      e2e_wait_for_step_status(first$driver, omic, "normalization", "complete", timeout = 240000L)
      e2e_wait_for_idle(first$driver, timeout = 240000L)
    } else {
      .uxr_qc_norm(first, lane_id)
    }
    cat("UXP", first$label, "session files:", paste(list.files(first$source_dir, pattern = "session"), collapse = ", "), "\n")
  })
  e2e_stop_driver(first$driver)

  second <- start(TRUE)
  e2e_with_failure_artifacts(second$driver, second$label, {
    cache()
    .uxp_page(second, "before the session is loaded")
    loaded <- tryCatch({
      .uxr_go_da(second)
      e2e_click_da_load_session(second$driver, omic, timeout = 120000L)
      said <- ""
      for (attempt in 1:90) {
        said <- .uxr_said(second)
        if (grepl("Session loaded successfully|Error loading session|Session file not found", said)) break
        Sys.sleep(2)
      }
      e2e_wait_for_idle(second$driver, timeout = 240000L)
      substr(said, 1L, 300L)
    }, error = function(e) paste("no load:", conditionMessage(e)))
    cat("UXP", second$label, "load says:", loaded, "\n")
    .uxp_page(second, "after the session is loaded")
    before <- .uxp_files(second$source_dir)
    clicked <- tryCatch({
      .uxd_click(second, "save_results")
      Sys.sleep(5)
      e2e_wait_for_idle(second$driver, timeout = 180000L)
      "clicked"
    }, error = function(e) paste("not clickable:", conditionMessage(e)))
    after <- .uxp_files(second$source_dir)
    keys <- union(names(before), names(after))
    changed <- keys[!vapply(keys, function(k) identical(unname(before[k]), unname(after[k])), NA)]
    cat("UXP", second$label, "Save Design on that page:", clicked, "| page says:", substr(.uxr_said(second), 1L, 600L),
      "| files changed:", if (length(changed)) paste(changed, collapse = ", ") else "none", "\n")
    .uxp_page(second, "after the click")
    expect_true(TRUE)
  })
}

test_that("UXP MaxQuant LFQ: Save Design after reopening", {
  .uxp_lane("prot_lfq", "proteomics")
})
test_that("UXP DIA: Save Design after reopening", {
  .uxp_lane("prot_dia", "proteomics")
})
test_that("UXP lipidomics: Save Design after reopening", {
  .uxp_lane("lipid_canonical", "lipidomics")
})
test_that("UXP metabolomics: Save Design after reopening", {
  .uxp_lane("metab_lc", "metabolomics")
})
test_that("UXP transcriptomics: Save Design after reopening", {
  .uxp_lane("trx_screen", "transcriptomics")
})
