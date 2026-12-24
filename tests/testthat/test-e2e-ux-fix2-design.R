library(testthat)

# UX audit, lane "design": the Design page in the running app (lipidomics, metabolomics, proteomics, transcriptomics).
# Read back from the page and from the files the design folder holds. Lines starting `UXD` are what the run found.

.uxd_text <- function(app, selector = "body") {
  app$driver$get_js(sprintf(paste0("Array.from(document.querySelectorAll(%s)).map(function(e) {",
    " return e.textContent; }).join(' | ').replace(/\\s+/g, ' ')"), jsonlite::toJSON(selector, auto_unbox = TRUE)))
}

.uxd_notes <- function(app, when) {
  said <- .uxd_text(app, ".shiny-notification-content-text")
  cat("UXD", app$omic, when, "notifications:", said, "\n")
  app$driver$run_js("document.querySelectorAll('.shiny-notification').forEach(function(e) { e.remove(); });")
  said
}

.uxd_id <- function(app, input) e2e_input_id(app$omic, "design", paste0("builder-", input))
.uxd_set <- function(app, input, value) e2e_set_input_and_idle(app$driver, .uxd_id(app, input), value, timeout = 60000L)
.uxd_click <- function(app, input) {
  e2e_click_input_id(app$driver, .uxd_id(app, input), timeout = 120000L)
  e2e_wait_for_idle(app$driver, timeout = 120000L)
}
.uxd_select <- function(app, input, value, multiple = FALSE) {
  e2e_set_selectize_values(app$driver, .uxd_id(app, input), value, timeout = 60000L, multiple = multiple)
  e2e_wait_for_idle(app$driver, timeout = 60000L)
}
.uxd_runs <- function(app) e2e_selectize_option_values(app$driver, .uxd_id(app, "selected_runs"), timeout = 60000L)
.uxd_comparisons <- function(app) {
  .uxd_text(app, paste0("#", .uxd_id(app, "defined_contrasts_display")))
}
.uxd_reset <- function(app, scope) {
  .uxd_set(app, "main_tabs", "Settings")
  .uxd_set(app, "reset_scope", scope)
  .uxd_click(app, "reset_changes")
  cat("UXD", app$omic, scope, "question:", .uxd_text(app, ".modal-body"), "\n")
  .uxd_click(app, "confirm_reset")
  .uxd_notes(app, paste("after reset", scope))
}
.uxd_file <- function(app, name) file.path(app$paths$source_dir, name)
.uxd_design_file <- function(app) utils::read.delim(.uxd_file(app, "design_matrix.tab"), colClasses = "character")
.uxd_save <- function(app, when) {
  .uxd_click(app, "save_results")
  e2e_wait_for_step_status(app$driver, app$omic, "design_matrix", "complete", timeout = 180000L)
  e2e_wait_for_idle(app$driver, timeout = 120000L)
  .uxd_notes(app, when)
}

.uxd_lane <- function(lane_id, omic) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  # The app as a user has it: the unwanted-variation section on (the other browser lanes switch it off).
  withr::local_envvar(MULTISCHOLAR_E2E_RUV_PANEL = "1")
  case_id <- paste0("UXD-", lane_id)
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, assert_digest = TRUE, timeout = 60000L)
  e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
  paths <- switch(omic, proteomics = e2e_proteomics_project_paths(root, case_id),
    lipidomics = e2e_lipidomics_project_paths(root, case_id), metabolomics = e2e_metabolomics_project_paths(root, case_id),
    transcriptomics = list(source_dir = file.path(e2e_project_base_dir(root, case_id), "scripts", "transcriptomics")))
  app <- list(driver = driver, omic = omic, paths = paths)

  e2e_with_failure_artifacts(driver, case_id, {
    if (identical(omic, "proteomics")) guiEntryInstallUniprotCache(paths)
    if (identical(omic, "transcriptomics")) {
      e2e_upload_file(driver, e2e_input_id(omic, "import", "assay1_file_std"), e2e_lane_seed_path(lane))
      e2e_wait_for_idle(driver, timeout = 120000L)
      e2e_click_testid(driver, "trx-import-process", timeout = 120000L)
    } else {
      e2e_upload_lane_inputs(driver, lane)
      e2e_click_process_import(driver, omic)
    }
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 180000L)
    cat("UXD", omic, "after import:", .uxd_notes(app, "import"), "\n")
    design <- e2e_read_lane_design(lane)
    name_column <- intersect(c("sample", "Run"), names(design))[[1L]]
    e2e_switch_workflow_tab(driver, omic, if (identical(omic, "proteomics")) "design_matrix" else "design",
      timeout = 120000L)
    e2e_wait_for_idle(driver, timeout = 120000L)
    groups <- unique(design$group)[1:2]
    .uxd_set(app, "main_tabs", "Factors")
    for (group in groups) {
      .uxd_set(app, "new_factor", group)
      .uxd_click(app, "add_factor")
    }
    .uxd_set(app, "main_tabs", "Assign Metadata")
    imported <- .uxd_runs(app)
    cat("UXD", omic, "imported runs:", paste(imported, collapse = ", "), "\n")
    of_group <- lapply(stats::setNames(groups, groups), function(group)
      e2e_match_available_values(design[[name_column]][design$group == group], imported))
    for (group in groups) {
      .uxd_select(app, "selected_runs", of_group[[group]], multiple = TRUE)
      e2e_wait_for_input_id(driver, .uxd_id(app, "replicate_start"), timeout = 60000L)
      .uxd_select(app, "factor1_select", group)
      .uxd_click(app, "assign_metadata")
    }
    assigned <- unlist(of_group, use.names = FALSE)
    # Groups beyond the first two are left out of this run.
    others <- setdiff(imported, assigned)
    if (length(others)) {
      .uxd_set(app, "main_tabs", "Remove Samples")
      .uxd_select(app, "samples_to_remove", others, multiple = TRUE)
      .uxd_click(app, "remove_samples")
    }
    .uxd_set(app, "main_tabs", "Assign Metadata")
    # Two batches, each holding samples of both groups.
    second <- unname(vapply(of_group, function(runs) runs[[length(runs)]], ""))
    for (value in c("1", "2")) {
      .uxd_select(app, "selected_runs", if (value == "1") setdiff(assigned, second) else second, multiple = TRUE)
      .uxd_set(app, "batch_value", value)
      .uxd_click(app, "assign_batch")
    }
    .uxd_set(app, "main_tabs", "Contrasts")
    for (pair in list(groups, rev(groups))) {
      .uxd_select(app, "contrast_group1", pair[[1L]])
      .uxd_select(app, "contrast_group2", pair[[2L]])
      .uxd_click(app, "add_contrast")
    }
    .uxd_notes(app, "assignments")

    # Rename, then a rename onto another sample's name (G2-19).
    old <- of_group[[1L]][[1L]]
    .uxd_set(app, "main_tabs", "Rename Samples")
    .uxd_select(app, "sample_to_rename", old)
    .uxd_set(app, "new_sample_name", "renamed_1")
    .uxd_click(app, "rename_sample")
    .uxd_select(app, "sample_to_rename", "renamed_1")
    .uxd_set(app, "new_sample_name", of_group[[2L]][[1L]])
    .uxd_click(app, "rename_sample")
    expect_match(.uxd_notes(app, "rename onto an existing name"), "same name", fixed = TRUE)
    expect_true("renamed_1" %in% .uxd_runs(app))

    # A group emptied: its comparisons are marked and the save refused (G3-23); reset brings the samples back.
    .uxd_set(app, "main_tabs", "Remove Samples")
    .uxd_select(app, "samples_to_remove", of_group[[2L]], multiple = TRUE)
    .uxd_click(app, "remove_samples")
    cat("UXD", omic, "comparisons with an emptied group:", .uxd_comparisons(app), "\n")
    expect_match(.uxd_comparisons(app), paste("no sample is in group", groups[[2L]]), fixed = TRUE)
    .uxd_click(app, "save_results")
    expect_match(.uxd_notes(app, "save with an emptied group"), "The design was not saved.", fixed = TRUE)
    expect_false(file.exists(.uxd_file(app, "design_matrix.tab")))
    .uxd_reset(app, "removed_samples")
    expect_true(all(of_group[[2L]] %in% .uxd_runs(app)))
    if (length(others)) {
      .uxd_set(app, "main_tabs", "Remove Samples")
      .uxd_select(app, "samples_to_remove", others, multiple = TRUE)
      .uxd_click(app, "remove_samples")
    }
    driver$run_js(sprintf("document.querySelectorAll('#%s button')[1].click();",
      .uxd_id(app, "defined_contrasts_display")))
    e2e_wait_for_idle(driver, timeout = 60000L)
    cat("UXD", omic, "comparisons after Remove:", .uxd_comparisons(app), "\n")

    # Save, and what the folder holds.
    said <- .uxd_save(app, "first save")
    expect_match(said, "saved successfully! ", fixed = TRUE)
    saved <- .uxd_design_file(app)
    cat("UXD", omic, "design_matrix.tab runs:", paste(saved$Run, collapse = ", "), "\n")
    expect_true("renamed_1" %in% saved$Run && !old %in% saved$Run)
    expect_length(readLines(.uxd_file(app, "contrast_strings.tab")), 1L)
    if (!identical(omic, "proteomics")) {
      mapping <- jsonlite::read_json(.uxd_file(app, "column_mapping.json"), simplifyVector = TRUE)
      cat("UXD", omic, "column_mapping.json sample columns:", paste(mapping$sample_columns, collapse = ", "), "\n")
      expect_true("renamed_1" %in% mapping$sample_columns)
    }

    # Saved without comparisons: the file goes (G1-33).
    .uxd_set(app, "main_tabs", "Contrasts")
    driver$run_js(sprintf("document.querySelectorAll('#%s button')[0].click();",
      .uxd_id(app, "defined_contrasts_display")))
    e2e_wait_for_idle(driver, timeout = 60000L)
    said <- .uxd_save(app, "save without comparisons")
    expect_match(said, "saved without comparisons", fixed = TRUE)
    expect_false(file.exists(.uxd_file(app, "contrast_strings.tab")))

    # All changes: the imported sample list; Undo since the last save: the saved design (P-4).
    .uxd_reset(app, "all")
    .uxd_set(app, "main_tabs", "Assign Metadata")
    expect_setequal(.uxd_runs(app), imported)
    .uxd_reset(app, "last_save")
    .uxd_set(app, "main_tabs", "Assign Metadata")
    cat("UXD", omic, "runs after Undo since the last save:", paste(.uxd_runs(app), collapse = ", "), "\n")
    expect_setequal(.uxd_runs(app), saved$Run)
    said <- .uxd_save(app, "save after Undo")
    again <- .uxd_design_file(app)
    expect_identical(again[order(again$Run), c("Run", "group")], saved[order(saved$Run), c("Run", "group")])

    .uxd_set(app, "main_tabs", "Formula")
    panel <- .uxd_text(app, ".tab-pane.active")
    cat("UXD", omic, "Formula tab:", panel, "\n")
    if (identical(omic, "transcriptomics")) {
      expect_match(panel, "In transcriptomics the model is set for you", fixed = TRUE)
    } else expect_match(panel, "gives each group its own average", fixed = TRUE)
    body <- .uxd_text(app)
    for (text in c("First part to keep:", "Add group label", "You can restore removed samples", "Groups:",
      "Use the batch you entered in the model")) expect_true(grepl(text, body, fixed = TRUE), info = text)

    # G3-07 on the Normalization tab, after quality control.
    if (identical(omic, "lipidomics")) {
      e2e_run_lipid_qc_finalize(driver, timeout = 180000L)
      e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 180000L)
      e2e_switch_workflow_tab(driver, omic, "norm", timeout = 120000L)
      e2e_wait_for_idle(driver, timeout = 120000L)
      # The sentence is filled by the server after the tab is shown; print what the section holds.
      try(app$driver$wait_for_js("!!Array.from(document.querySelectorAll('[id$=ruv_default_note]')).filter(function(e) { return e.textContent.trim().length > 0; }).length", timeout = 60000), silent = TRUE)
      cat("UXD", omic, "RUV sentence:", .uxd_text(app, "[id$=ruv_default_note]"), "\n")
      cat("UXD", omic, "RUV section:", substr(.uxd_text(app, ".ruv-design"), 1L, 3000L), "\n")
      note <- .uxd_text(app, "[id$=ruv_default_note]")
      expect_match(note, "You entered a batch, but the approach selected here does not use it.", fixed = TRUE)
      cat("UXD", omic, "Normalization tab says the batch is unused:",
        grepl("You entered a batch, but", note, fixed = TRUE), "\n")
    }
  })
}

test_that("UXD lipidomics: the Design page keeps what it shows", {
  .uxd_lane("lipid_canonical", "lipidomics")
})

test_that("UXD metabolomics: the Design page keeps what it shows", {
  .uxd_lane("metab_lc", "metabolomics")
})

test_that("UXD MaxQuant LFQ: the Design page keeps what it shows", {
  .uxd_lane("prot_lfq", "proteomics")
})

test_that("UXD transcriptomics: the Design page keeps what it shows", {
  .uxd_lane("trx_screen", "transcriptomics")
})
