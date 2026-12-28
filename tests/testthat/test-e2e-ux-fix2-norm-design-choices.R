library(testthat)

# The app: the RUV grouping variable chosen on the Normalization tab stays after the design is changed and saved again.
# The RUV choice itself is left as the page shows it.

test_that("E2E-NDC: the RUV grouping variable stays after the design is saved again", {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["prot_lfq"]]
  case_id <- "E2E-NDC-prot_lfq"
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- e2e_proteomics_project_paths(root, case_id)
  design <- function(input) e2e_input_id("proteomics", "design", paste0("builder-", input))
  grouping <- e2e_input_id("proteomics", "norm", "ruv_grouping_variable")
  colour <- e2e_input_id("proteomics", "norm", "color_variable")
  value <- function(driver, id) driver$get_js(sprintf("(document.getElementById(%s) || {}).value",
    jsonlite::toJSON(id, auto_unbox = TRUE)))

  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
    e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)

    e2e_switch_workflow_tab(driver, "proteomics", "normalization")
    e2e_set_input_and_idle(driver, grouping, "factor1", timeout = 120000L)
    e2e_set_input_and_idle(driver, colour, "factor1", timeout = 120000L)
    expect_identical(value(driver, grouping), "factor1")

    # The design changes (a second factor) and is saved again.
    e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
    e2e_set_input_and_idle(driver, design("main_tabs"), "Factors", timeout = 60000L)
    e2e_set_input_and_idle(driver, design("new_factor"), "second", timeout = 60000L)
    e2e_click_input_id(driver, design("add_factor"), timeout = 60000L)
    e2e_set_input_and_idle(driver, design("main_tabs"), "Assign Metadata", timeout = 60000L)
    rows <- e2e_read_lane_design(lane)
    available <- e2e_selectize_option_values(driver, design("selected_runs"), timeout = 60000L)
    for (group in unique(rows$group)) {
      e2e_set_selectize_values(driver, design("selected_runs"),
        e2e_match_available_values(rows$sample[rows$group == group], available), timeout = 60000L)
      e2e_set_selectize_values(driver, design("factor1_select"), group, timeout = 60000L, multiple = FALSE)
      e2e_set_selectize_values(driver, design("factor2_select"), "second", timeout = 60000L, multiple = FALSE)
      e2e_click_input_id(driver, design("assign_metadata"), timeout = 60000L)
      e2e_wait_for_idle(driver, timeout = 120000L)
    }
    e2e_click_input_id(driver, design("save_results"), timeout = 120000L)
    e2e_click_optional_input_id(driver, e2e_input_id("proteomics", "design", "confirm_design_resave"), timeout = 30000L)
    e2e_wait_for_idle(driver, timeout = 240000L)
    saved <- utils::read.delim(list.files(root, pattern = "^design_matrix[.]tab$",
      recursive = TRUE, full.names = TRUE)[1L])
    message(sprintf("%s saved design: %s; factor2: %s", case_id, paste(names(saved), collapse = ","),
      paste(saved$factor2, collapse = ",")))
    # The design really changed.
    expect_true(all(saved$factor2 == "second"))

    e2e_switch_workflow_tab(driver, "proteomics", "normalization")
    e2e_wait_for_idle(driver, timeout = 120000L)
    Sys.sleep(3)
    message(sprintf("%s after the save: grouping=%s colour=%s", case_id, value(driver, grouping), value(driver, colour)))
    expect_identical(value(driver, grouping), "factor1")
    expect_identical(value(driver, colour), "factor1")
  })
})
