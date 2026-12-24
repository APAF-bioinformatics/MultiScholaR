library(testthat)

# In the running app (lipidomics, MaxQuant LFQ): a sample with no batch stops the analysis with a sentence naming it; and
# a reopened session whose formula differs from the project's config.ini, with nothing recorded to decide, shows both and
# takes the one the user picks, then does not ask again. Lines starting `UXM` are what the run found.

# The project, design, QC and tab helpers of the model-formula app test.
for (.uxd_call in parse(testthat::test_path("test-e2e-ux-fix-model.R"))) {
  if (is.call(.uxd_call) && identical(.uxd_call[[1L]], as.name("<-"))) eval(.uxd_call)
}

.uxd_lane <- function(lane_id, omic) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  app <- .uxm_start(paste0("UXD-", lane_id), omic)
  app$lane_id <- lane_id
  e2e_with_failure_artifacts(app$driver, app$label, {
    if (identical(omic, "proteomics")) guiEntryInstallUniprotCache(app$paths)
    e2e_upload_lane_inputs(app$driver, lane)
    e2e_click_process_import(app$driver, omic)
    e2e_wait_for_step_status(app$driver, omic, "setup_import", "complete", timeout = 180000L)
    missing <- e2e_read_lane_design(lane)$sample[[1L]]
    .uxm_tab(app, "design")
    e2e_set_input_and_idle(app$driver, e2e_input_id(omic, "design", "builder-main_tabs"), "Assign Metadata", timeout = 60000L)
    missing <- e2e_match_available_values(missing,
      e2e_selectize_option_values(app$driver, e2e_input_id(omic, "design", "builder-selected_runs"), timeout = 60000L))
    .uxm_design(app, lane, unbatched = missing)
    .uxm_qc_norm(app)
    da <- function(input) e2e_input_id(omic, "da", input)
    said <- function(text) e2e_wait_for_js(app$driver, sprintf(
      "Array.from(document.querySelectorAll('.shiny-notification, .modal-content')).some(function(n){return (n.textContent||'').indexOf(%s)!==-1;})",
      jsonlite::toJSON(text, auto_unbox = TRUE)), timeout = 240000L)

    .uxm_tab(app, "da")
    e2e_click_da_load_session(app$driver, omic)
    e2e_wait_for_idle(app$driver, timeout = 240000L)
    e2e_click_da_run(app$driver, omic, timeout = 60000L)
    if (identical(omic, "proteomics")) e2e_click_optional_input_id(app$driver, da("acknowledge_qvalue_warning"),
      timeout = 30000L)
    said("the design has no value in 'batch' for")
    text <- .uxm_said(app, "after the run with a sample that has no batch")
    expect_match(paste(text), sprintf("no value in 'batch' for %s", missing), fixed = TRUE)

    # The project's config.ini now holds another formula and no time: nothing recorded says which is newer.
    config <- file.path(app$paths$source_dir, "config.ini")
    lines <- grep("^; formula saved:", readLines(config), value = TRUE, invert = TRUE)
    writeLines(sub("^\\s*formula_string\\s*=.*", "formula_string = ~ 0 + group", lines), config)
    e2e_click_da_load_session(app$driver, omic)
    said("Which model formula?")
    text <- .uxm_said(app, "the question")
    expect_match(paste(text), "Saved session: ~ 0 + group + batch", fixed = TRUE)
    expect_match(paste(text), "Project configuration: ~ 0 + group", fixed = TRUE)
    e2e_click_input_id(app$driver, da("formula_from_project"), timeout = 60000L)
    e2e_wait_for_idle(app$driver, timeout = 120000L)
    cat("UXM", omic, "box after choosing the project's formula:", .uxm_box(app), "\n")
    expect_identical(.uxm_box(app), "~ 0 + group")
    expect_length(grep("^; formula saved:", readLines(config)), 1L)
    e2e_click_da_load_session(app$driver, omic)
    e2e_wait_for_idle(app$driver, timeout = 240000L)
    expect_false(isTRUE(app$driver$get_js("document.querySelector('.modal.show, .modal.in') !== null")))
    expect_identical(.uxm_box(app), "~ 0 + group")
  })
  e2e_stop_driver(app$driver)
}

test_that("UXD lipidomics: a missing batch stops the analysis; two formulas and no time ask", {
  .uxd_lane("lipid_canonical", "lipidomics")
})

test_that("UXD MaxQuant LFQ: a missing batch stops the analysis; two formulas and no time ask", {
  .uxd_lane("prot_lfq", "proteomics")
})
