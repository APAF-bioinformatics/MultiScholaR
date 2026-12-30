# A comparison that can be read two ways is refused on the page; one with a single reading is accepted.

.uxtr_relabel <- function(complete, groups) {
  changed <- new.env(parent = environment(complete))
  changed$e2e_read_lane_design <- function(lane) {
    design <- e2e_read_lane_design(lane)
    design$group <- rep(groups, length.out = nrow(design))
    design
  }
  environment(complete) <- changed
  complete
}

.uxtr_watch <- function(driver) {
  driver$run_js(paste0("window.__uxtr = []; new MutationObserver(function(){document.querySelectorAll(",
    "'.shiny-notification').forEach(function(e){var t = e.innerText; if (window.__uxtr.indexOf(t) < 0) ",
    "window.__uxtr.push(t);});}).observe(document.body, {childList: true, subtree: true, characterData: true});"))
}

.uxtr_said <- function(driver) gsub("\\s+", " ", as.character(driver$get_js("window.__uxtr.join(' // ')")))

test_that("lipidomics: groups A, B and groupA, B against A is accepted and runs", {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["lipid_canonical"]]
  lane$expected_contrasts <- list("B_vs_A")
  case_id <- "UXTR-lipid"
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "tile-lipidomics", timeout = 60000L)
    e2e_select_omics(driver, "lipidomics", assert_digest = TRUE, timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "lipid-tab-import", timeout = 60000L)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, "lipidomics")
    e2e_wait_for_step_status(driver, "lipidomics", "setup_import", "complete", timeout = 180000L)
    .uxtr_watch(driver)
    .uxtr_relabel(e2e_complete_lipid_design_from_manifest, c("A", "B", "groupA"))(driver, lane, timeout = 180000L)
    e2e_wait_for_step_status(driver, "lipidomics", "design_matrix", "complete", timeout = 180000L)
    e2e_run_lipid_qc_finalize(driver, timeout = 180000L)
    e2e_wait_for_step_status(driver, "lipidomics", "quality_control", "complete", timeout = 180000L)
    e2e_run_lipid_normalization_export(driver, timeout = 300000L)
    e2e_wait_for_step_status(driver, "lipidomics", "normalization", "complete", timeout = 300000L)
    e2e_run_lipid_da(driver, expected_assays = unlist(lane$assays), timeout = 300000L)
    e2e_wait_for_step_status(driver, "lipidomics", "differential_analysis", "complete", timeout = 300000L)
    message("UXTR lipid | notices: ", .uxtr_said(driver))
    expect_false(grepl("two different things|was not tested", .uxtr_said(driver)))
  })
})

test_that("transcriptomics: a comparison that can be read two ways is refused at Design Save", {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["trx_screen"]]
  design <- e2e_read_lane_design(lane)
  groups <- c("A", "B", "groupA", "groupB")
  design$group <- rep(groups, length.out = nrow(design))
  case_id <- "UXTR-rna"
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  builder <- function(input) e2e_input_id("transcriptomics", "design", paste0("builder-", input))
  timeout <- 300000L
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "tile-transcriptomics", timeout = 60000L)
    e2e_select_omics(driver, "transcriptomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "trx-tab-import", timeout = timeout)
    e2e_upload_file(driver, e2e_input_id("transcriptomics", "import", "assay1_file_std"), e2e_lane_seed_path(lane))
    e2e_wait_for_idle(driver, timeout = timeout)
    e2e_click_testid(driver, "trx-import-process", timeout = timeout)
    e2e_wait_for_step_status(driver, "transcriptomics", "setup_import", "complete", timeout = timeout)
    e2e_switch_workflow_tab(driver, "transcriptomics", "design", timeout = timeout)
    e2e_wait_for_selector(driver, "trx-tab-design", timeout = timeout)
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Factors", timeout = timeout)
    for (group in groups) {
      e2e_set_input_and_idle(driver, builder("new_factor"), group, timeout = timeout)
      e2e_click_input_id(driver, builder("add_factor"), timeout = timeout)
    }
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = timeout)
    available <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = timeout)
    for (group in groups) {
      e2e_set_selectize_values(driver, builder("selected_runs"),
        e2e_match_available_values(design$sample[design$group == group], available), timeout = timeout)
      e2e_wait_for_input_id(driver, builder("replicate_start"), timeout = timeout)
      e2e_set_selectize_values(driver, builder("factor1_select"), group, timeout = timeout, multiple = FALSE)
      e2e_click_input_id(driver, builder("assign_metadata"), timeout = timeout)
    }
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = timeout)
    e2e_set_selectize_values(driver, builder("contrast_group1"), "B", timeout = timeout, multiple = FALSE)
    e2e_set_selectize_values(driver, builder("contrast_group2"), "A", timeout = timeout, multiple = FALSE)
    e2e_click_input_id(driver, builder("add_contrast"), timeout = timeout)
    .uxtr_watch(driver)
    e2e_click_input_id(driver, builder("save_results"), timeout = timeout)
    Sys.sleep(8)
    message("UXTR rna | notices: ", .uxtr_said(driver))
    expect_match(.uxtr_said(driver), "The design was not saved. The comparison B_vs_A", fixed = TRUE)
    expect_match(.uxtr_said(driver), "give the samples of one of those two groups another group name", fixed = TRUE)
    expect_false(identical(e2e_digest_step_status(e2e_state_digest(driver), "transcriptomics", "design_matrix"), "complete"))
  })
})
