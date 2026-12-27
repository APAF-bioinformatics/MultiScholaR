library(testthat)

# In the running app: the user picks Group 1 and Group 2 while a refresh of those boxes is on its way. The order is
# forced, not timed: the pick is made at the moment the browser is about to apply the server's refresh, so the server
# cannot have seen it. The pick stays, Add Contrast adds it and the saved contrast file holds it.

.uxr_id <- function(app, input) e2e_input_id(app$omic, "design", paste0("builder-", input))
.uxr_set <- function(app, input, value) e2e_set_input_and_idle(app$driver, .uxr_id(app, input), value, timeout = 90000L)
.uxr_click <- function(app, input) e2e_click_input_id(app$driver, .uxr_id(app, input), timeout = 90000L)
.uxr_idle <- function(app) e2e_wait_for_idle(app$driver, timeout = 120000L)
.uxr_value <- function(app, input) app$driver$get_js(sprintf(
  "(function(){var e=document.getElementById('%s'); return e && e.selectize ? e.selectize.getValue() : null;})()",
  .uxr_id(app, input)))
.uxr_text <- function(app, input) gsub("[[:space:]]+", " ", app$driver$get_js(sprintf(
  "(function(){var e=document.getElementById('%s'); return e ? e.innerText : 'absent';})()", .uxr_id(app, input))))
.uxr_said <- function(app) gsub("[[:space:]]+", " ", app$driver$get_js(
  "Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' | ')"))

# The next refresh of this box finds the user's pick already made.
.uxr_pick_before_refresh <- function(app, input, value) app$driver$run_js(sprintf(
  "$(document.getElementById('%s')).one('shiny:updateinput', function(){ this.selectize.setValue('%s'); });",
  .uxr_id(app, input), value))

.uxr_assign <- function(app, sample, group) {
  .uxr_set(app, "main_tabs", "Assign Metadata")
  e2e_set_selectize_values(app$driver, .uxr_id(app, "selected_runs"), sample, timeout = 60000L)
  e2e_wait_for_input_id(app$driver, .uxr_id(app, "replicate_start"), timeout = 60000L)
  e2e_set_selectize_values(app$driver, .uxr_id(app, "factor1_select"), group, timeout = 60000L, multiple = FALSE)
  .uxr_click(app, "assign_metadata")
  .uxr_idle(app)
}

.uxr_lane <- function(lane_id, omic) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  root <- file.path(tempdir(), paste0("uxr-", lane_id, "-", Sys.getpid()))
  dir.create(root)
  prot <- identical(omic, "proteomics")
  driver <- e2e_new_app_driver(case_id = paste0("UXR-", lane_id), launch_surface = "run_app", timeout = 90000L,
    load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  app <- list(driver = driver, omic = omic)
  source_dir <- file.path(e2e_project_base_dir(root, "uxr"), "scripts", omic)
  e2e_with_failure_artifacts(driver, lane_id, {
    e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
    e2e_select_omics(driver, omic, assert_digest = TRUE, timeout = 60000L)
    e2e_complete_project_setup(driver, "uxr", root, timeout = 60000L)
    Sys.sleep(3)
    if (prot) {
      guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, "uxr"))
      e2e_wait_for_selector(driver, "prot-import-process", timeout = 180000L)
      .uxr_idle(app)
    }
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, omic)
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 180000L)

    design <- e2e_read_lane_design(lane)
    groups <- unique(design$group)
    e2e_switch_workflow_tab(driver, omic, if (prot) "design_matrix" else "design", timeout = 120000L)
    .uxr_idle(app)
    .uxr_set(app, "main_tabs", "Factors")
    for (group in c(groups, "XX")) {
      .uxr_set(app, "new_factor", group)
      .uxr_click(app, "add_factor")
      .uxr_idle(app)
    }
    .uxr_set(app, "main_tabs", "Assign Metadata")
    runs <- e2e_selectize_option_values(driver, .uxr_id(app, "selected_runs"), timeout = 60000L)
    for (group in groups) .uxr_assign(app, e2e_match_available_values(design$sample[design$group == group], runs), group)

    # nothing chosen: Add Contrast says so
    .uxr_set(app, "main_tabs", "Contrasts")
    .uxr_click(app, "add_contrast")
    .uxr_idle(app)
    nothing <- "No comparison was added: choose a group in both"
    expect_match(e2e_read_until(function() .uxr_said(app), nothing), nothing, fixed = TRUE)

    # a design change brings a refresh (one sample moves to a third group); the user's pick meets it
    .uxr_pick_before_refresh(app, "contrast_group1", groups[[1L]])
    .uxr_pick_before_refresh(app, "contrast_group2", groups[[2L]])
    moved <- e2e_match_available_values(design$sample[design$group == groups[[1L]]][[1L]], runs)
    .uxr_assign(app, moved, "XX")
    .uxr_set(app, "main_tabs", "Contrasts")
    cat("UXR", lane_id, "after the refresh:", .uxr_value(app, "contrast_group1"), .uxr_value(app, "contrast_group2"), "\n")
    expect_identical(.uxr_value(app, "contrast_group1"), groups[[1L]])
    expect_identical(.uxr_value(app, "contrast_group2"), groups[[2L]])
    .uxr_click(app, "add_contrast")
    .uxr_idle(app)
    .uxr_click(app, "save_results")
    e2e_wait_for_idle(driver, timeout = 180000L)
    e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
    written <- readLines(file.path(source_dir, "contrast_strings.tab"))
    cat("UXR", lane_id, "saved comparisons:", paste(written, collapse = " "), "\n")
    expect_length(written, 1L)
    expect_match(written, paste0("group", groups[[1L]], "-group", groups[[2L]]), fixed = TRUE)

    # after a reset the groups are gone: both boxes are empty
    .uxr_set(app, "main_tabs", "Settings")
    .uxr_set(app, "reset_scope", "all")
    .uxr_click(app, "reset_changes")
    e2e_wait_for_input_id(driver, .uxr_id(app, "confirm_reset"), timeout = 60000L)
    .uxr_click(app, "confirm_reset")
    .uxr_idle(app)
    Sys.sleep(3)
    .uxr_set(app, "main_tabs", "Contrasts")
    cat("UXR", lane_id, "after Reset:", .uxr_value(app, "contrast_group1"), "|", .uxr_value(app, "contrast_group2"), "\n")
    expect_identical(.uxr_value(app, "contrast_group1"), "")
    expect_identical(.uxr_value(app, "contrast_group2"), "")

    # the project's saved design imported: the groups are offered again and the untouched boxes stay empty
    e2e_click_input_id(driver, e2e_input_id(omic, "design", "show_import_modal"), timeout = 120000L)
    dir_input <- e2e_input_id(omic, "design", if (prot) "import_dir_text" else "import_dir")
    e2e_wait_for_input_id(driver, dir_input, timeout = 120000L)
    e2e_set_input_and_idle(driver, dir_input, source_dir, timeout = 60000L)
    e2e_click_input_id(driver, e2e_input_id(omic, "design", "confirm_import"), timeout = 120000L)
    e2e_wait_for_idle(driver, timeout = 180000L)
    Sys.sleep(5)
    e2e_switch_workflow_tab(driver, omic, if (prot) "design_matrix" else "design", timeout = 120000L)
    .uxr_set(app, "main_tabs", "Contrasts")
    offered <- e2e_selectize_option_values(driver, .uxr_id(app, "contrast_group1"), timeout = 60000L)
    cat("UXR", lane_id, "after the import: offered", paste(offered, collapse = ","), "| boxes",
      .uxr_value(app, "contrast_group1"), "|", .uxr_value(app, "contrast_group2"), "\n")
    expect_true(all(c(groups, "XX") %in% offered))
    expect_identical(.uxr_value(app, "contrast_group1"), "")
    expect_identical(.uxr_value(app, "contrast_group2"), "")

    # a chosen group that no longer exists is cleared; the other stays
    .uxr_set(app, "main_tabs", "Contrasts")
    e2e_set_selectize_values(driver, .uxr_id(app, "contrast_group1"), "XX", timeout = 60000L, multiple = FALSE)
    e2e_set_selectize_values(driver, .uxr_id(app, "contrast_group2"), groups[[2L]], timeout = 60000L, multiple = FALSE)
    .uxr_idle(app)
    .uxr_assign(app, moved, groups[[1L]])
    .uxr_set(app, "main_tabs", "Contrasts")
    expect_identical(.uxr_value(app, "contrast_group1"), "")
    expect_identical(.uxr_value(app, "contrast_group2"), groups[[2L]])
  })
}

test_that("UXR DIA: a comparison picked while the boxes are refreshed is kept and saved", {
  .uxr_lane("prot_dia", "proteomics")
})
test_that("UXR lipidomics: a comparison picked while the boxes are refreshed is kept and saved", {
  .uxr_lane("lipid_canonical", "lipidomics")
})
