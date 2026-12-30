library(testthat)

# UX audit, lane "design": the Design page in the running app (lipidomics, metabolomics, proteomics, transcriptomics).
# Read back from the page and from the files the design folder holds. Lines starting `UXD` are what the run found.

.uxd_text <- function(app, selector = "body") {
  app$driver$get_js(sprintf(paste0("Array.from(document.querySelectorAll(%s)).map(function(e) {",
    " return e.textContent; }).join(' | ').replace(/\\s+/g, ' ')"), jsonlite::toJSON(selector, auto_unbox = TRUE)))
}

# `shows` (a text, or a function of what was read) is waited for before the notices are read and taken off the page.
.uxd_notes <- function(app, when, shows = NULL) {
  # with the notices kept since before a Save (`e2e_note_notices()`): a notice stays a few seconds only
  read <- function() paste(c(unlist(app$driver$get_js("window.__noted || []")),
    .uxd_text(app, ".shiny-notification-content-text")), collapse = " | ")
  said <- if (is.null(shows)) read() else e2e_read_until(read, shows)
  cat("UXD", app$omic, when, "notifications:", said, "\n")
  app$driver$run_js(paste0("clearInterval(window.__noting); window.__noted = [];",
    " document.querySelectorAll('.shiny-notification').forEach(function(e) { e.remove(); });"))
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
.uxd_reset <- function(app, scope, shows = NULL) {
  .uxd_set(app, "main_tabs", "Settings")
  .uxd_set(app, "reset_scope", scope)
  .uxd_click(app, "reset_changes")
  cat("UXD", app$omic, scope, "question:", .uxd_text(app, ".modal-body"), "\n")
  .uxd_click(app, "confirm_reset")
  .uxd_notes(app, paste("after reset", scope), shows)
}
.uxd_file <- function(app, name) file.path(app$paths$source_dir, name)
.uxd_design_file <- function(app) utils::read.delim(.uxd_file(app, "design_matrix.tab"), colClasses = "character")
.uxd_save <- function(app, when, shows = NULL) {
  e2e_note_notices(app$driver)
  .uxd_click(app, "save_results")
  e2e_wait_for_step_status(app$driver, app$omic, "design_matrix", "complete", timeout = 180000L)
  e2e_wait_for_idle(app$driver, timeout = 120000L)
  .uxd_notes(app, when, shows)
}

.uxd_lane <- function(lane_id, omic) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  # The app as a user has it: the unwanted-variation section on.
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
    expect_match(.uxd_notes(app, "rename onto an existing name", "same name"), "same name", fixed = TRUE)
    expect_true("renamed_1" %in% .uxd_runs(app))

    # A group emptied: its comparisons are marked and the save refused (G3-23); reset brings the samples back.
    .uxd_set(app, "main_tabs", "Remove Samples")
    .uxd_select(app, "samples_to_remove", of_group[[2L]], multiple = TRUE)
    .uxd_click(app, "remove_samples")
    cat("UXD", omic, "comparisons with an emptied group:", .uxd_comparisons(app), "\n")
    emptied <- paste("no sample is in group", groups[[2L]])
    expect_match(e2e_read_until(function() .uxd_comparisons(app), emptied), emptied, fixed = TRUE)
    why <- paste0("#", .uxd_id(app, "save_results"), "_why")
    expect_match(e2e_read_until(function() .uxd_text(app, why), "Save Design is off."), "Save Design is off.",
      fixed = TRUE)
    cat("UXD", omic, "save with an emptied group:", .uxd_text(app, why), "\n")
    expect_true(driver$get_js(sprintf("document.getElementById('%s').disabled", .uxd_id(app, "save_results"))))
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
    said <- .uxd_save(app, "first save", "saved successfully! ")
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
    said <- .uxd_save(app, "save without comparisons", "saved without comparisons")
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
    formula <- if (identical(omic, "transcriptomics")) "In transcriptomics the model is set for you" else
      "gives each group its own average"
    panel <- e2e_read_until(function() .uxd_text(app, ".tab-pane.active"), formula)
    cat("UXD", omic, "Formula tab:", panel, "\n")
    if (identical(omic, "transcriptomics")) {
      expect_match(panel, "In transcriptomics the model is set for you", fixed = TRUE)
    } else expect_match(panel, "gives each group its own average", fixed = TRUE)
    body <- .uxd_text(app)
    for (text in c("First part to keep:", "Add group label", "You can restore removed samples", "Groups:",
      "Use the batch you entered in the model")) expect_true(grepl(text, body, fixed = TRUE), info = text)

    # G3-07 on the Normalisation tab, after quality control.
    if (identical(omic, "lipidomics")) {
      e2e_run_lipid_qc_finalize(driver, timeout = 180000L)
      e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 180000L)
      e2e_switch_workflow_tab(driver, omic, "norm", timeout = 120000L)
      e2e_wait_for_idle(driver, timeout = 120000L)
      # The sentence is filled by the server after the tab is shown; print what the section holds.
      try(app$driver$wait_for_js("!!Array.from(document.querySelectorAll('[id$=ruv_default_note]')).filter(function(e) { return e.textContent.trim().length > 0; }).length", timeout = 60000), silent = TRUE)
      cat("UXD", omic, "RUV sentence:", .uxd_text(app, "[id$=ruv_default_note]"), "\n")
      cat("UXD", omic, "RUV section:", substr(.uxd_text(app, ".ruv-design"), 1L, 3000L), "\n")
      note <- e2e_read_until(function() .uxd_text(app, "[id$=ruv_default_note]"),
        "You entered a batch, but the approach selected here does not use it")
      expect_match(note, "You entered a batch, but the approach selected here does not use it, unless your formula contains it.", fixed = TRUE)
      cat("UXD", omic, "Normalisation tab says the batch is unused:",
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

# B1 and M1: the differential analysis table of a design whose samples were renamed and swapped, saved, opened in a new
# project and saved again, against the same design made without renaming.
.uxd2_start <- function(case_id) {
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
  e2e_wait_for_selector(driver, "tile-lipidomics", timeout = 60000L)
  e2e_select_omics(driver, "lipidomics", assert_digest = TRUE, timeout = 60000L)
  e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
  list(driver = driver, omic = "lipidomics", label = case_id,
    paths = e2e_lipidomics_project_paths(root, case_id))
}

.uxd2_import <- function(app, lane) {
  e2e_upload_lane_inputs(app$driver, lane)
  e2e_click_process_import(app$driver, app$omic)
  e2e_wait_for_step_status(app$driver, app$omic, "setup_import", "complete", timeout = 180000L)
  e2e_complete_lipid_design_from_manifest(app$driver, lane, timeout = 180000L)
  e2e_wait_for_step_status(app$driver, app$omic, "design_matrix", "complete", timeout = 180000L)
  e2e_wait_for_idle(app$driver, timeout = 120000L)
}

# Through quality control and normalisation to the differential analysis; the tables of the KO against WT comparison.
.uxd2_da <- function(app, lane) {
  e2e_run_lipid_qc_finalize(app$driver, timeout = 180000L)
  e2e_wait_for_step_status(app$driver, app$omic, "quality_control", "complete", timeout = 180000L)
  e2e_run_lipid_normalization_export(app$driver, timeout = 240000L)
  e2e_wait_for_step_status(app$driver, app$omic, "normalization", "complete", timeout = 240000L)
  e2e_run_lipid_da(app$driver, expected_assays = unlist(lane$assays), timeout = 240000L)
  e2e_wait_for_step_status(app$driver, app$omic, "differential_analysis", "complete", timeout = 240000L)
  files <- list.files(app$paths$da_output_dir, pattern = "^de_.+_lipids_.+_long_annot\\.tsv$", full.names = TRUE,
    recursive = TRUE)
  table <- do.call(rbind, lapply(files, utils::read.delim, check.names = FALSE, stringsAsFactors = FALSE))
  table <- table[table$comparison == table$comparison[grepl("^(group)?KO", table$comparison)][[1L]], , drop = FALSE]
  table[order(table$assay, table$lipid_id), , drop = FALSE]
}

test_that("UXD2 lipidomics: renamed and swapped samples give the differential analysis of the design made without", {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["lipid_canonical"]]
  saved <- file.path(tempdir(), paste0("uxd2-saved-", Sys.getpid()))
  # The name each sample has afterwards, by its imported name.
  now <- c(WT_1 = "KO_1", KO_1 = "WT_1", WT_2 = "renamed_1", WT_3 = "WT_3", KO_2 = "KO_2", KO_3 = "KO_3")

  reference <- .uxd2_start("UXD2-reference")
  e2e_with_failure_artifacts(reference$driver, reference$label, {
    .uxd2_import(reference, lane)
    truth <- .uxd2_da(reference, lane)
  })
  e2e_stop_driver(reference$driver)

  renamed <- .uxd2_start("UXD2-renamed")
  e2e_with_failure_artifacts(renamed$driver, renamed$label, {
    .uxd2_import(renamed, lane)
    .uxd_set(renamed, "main_tabs", "Rename Samples")
    for (step in list(c("WT_1", "tmp"), c("KO_1", "WT_1"), c("tmp", "KO_1"), c("WT_2", "renamed_1"))) {
      .uxd_select(renamed, "sample_to_rename", step[[1L]])
      .uxd_set(renamed, "new_sample_name", step[[2L]])
      .uxd_click(renamed, "rename_sample")
    }
    expect_match(.uxd_save(renamed, "save after renaming", "saved successfully! "), "saved successfully! ", fixed = TRUE)
    mapping <- jsonlite::read_json(.uxd_file(renamed, "column_mapping.json"), simplifyVector = TRUE)
    expect_null(mapping$sample_renames)
    dir.create(saved)
    file.copy(list.files(renamed$paths$source_dir,
      pattern = "^(design_matrix|contrast_strings|data_cln.*|assay_manifest|column_mapping|manifest|config)\\.(tab|txt|json|ini)$",
      full.names = TRUE), saved)
  })
  e2e_stop_driver(renamed$driver)

  opened <- .uxd2_start("UXD2-opened")
  withr::defer(e2e_stop_driver(opened$driver))
  e2e_with_failure_artifacts(opened$driver, opened$label, {
    e2e_switch_workflow_tab(opened$driver, "lipidomics", "design", timeout = 120000L)
    e2e_wait_for_idle(opened$driver, timeout = 120000L)
    e2e_click_input_id(opened$driver, e2e_input_id("lipidomics", "design", "show_import_modal"), timeout = 120000L)
    e2e_wait_for_input_id(opened$driver, e2e_input_id("lipidomics", "design", "import_dir"), timeout = 60000L)
    e2e_set_input_and_idle(opened$driver, e2e_input_id("lipidomics", "design", "import_dir"), saved, timeout = 60000L)
    e2e_click_input_id(opened$driver, e2e_input_id("lipidomics", "design", "confirm_import"), timeout = 120000L)
    e2e_wait_for_step_status(opened$driver, "lipidomics", "design_matrix", "complete", timeout = 180000L)
    e2e_wait_for_idle(opened$driver, timeout = 120000L)
    .uxd_notes(opened, "folder after the import")
    .uxd_set(opened, "main_tabs", "Contrasts")
    groups <- e2e_selectize_option_values(opened$driver, .uxd_id(opened, "contrast_group1"), timeout = 60000L)
    .uxd_select(opened, "contrast_group1", e2e_match_available_values("WT", groups))
    .uxd_select(opened, "contrast_group2", e2e_match_available_values("KO", groups))
    .uxd_click(opened, "add_contrast")
    # The step is already complete from the import: the save's own message and file are what is waited on.
    e2e_note_notices(opened$driver)
    .uxd_click(opened, "save_results")
    e2e_wait_for_idle(opened$driver, timeout = 180000L)
    expect_match(.uxd_notes(opened, "save again with a comparison added", "saved successfully! "), "saved successfully! ",
      fixed = TRUE)
    expect_length(readLines(.uxd_file(opened, "contrast_strings.tab")), 2L)
    table <- .uxd2_da(opened, lane)

    key <- function(t) paste(t$assay, t$lipid_id)
    expect_identical(key(table), key(truth))
    for (column in c("logFC", "raw_pvalue", "fdr_qvalue")) {
      expect_true(is.numeric(table[[column]]) && is.numeric(truth[[column]]), info = column)
      expect_equal(table[[column]], truth[[column]], tolerance = 1e-8, info = column)
    }
    # An intensity column is named by sample and group: the group goes with the sample, not with the name.
    intensities <- grep("^intensity\\.", names(table), value = TRUE)
    cat("UXD2 rows:", nrow(table), "intensity columns:", paste(intensities, collapse = ", "), "\n")
    group <- sub("_.*$", "", names(now))
    then <- stats::setNames(paste0("intensity.", names(now), ".", group), names(now))
    after <- stats::setNames(paste0("intensity.", now, ".", group), names(now))
    expect_setequal(intensities, unname(after))
    for (old in names(now)) {
      expect_true(is.numeric(truth[[then[[old]]]]), info = old)
      expect_equal(table[[after[[old]]]], truth[[then[[old]]]], tolerance = 1e-8, info = old)
    }
    cat("UXD2 largest logFC difference:", max(abs(table$logFC - truth$logFC), na.rm = TRUE), "\n")
  })
})

# B3: a swap saved, analysed and exported; the app started again on the project; the session loaded; then "Undo changes
# since the last save" and Save. What is on disk afterwards must be what was saved before the restart, sample by sample.
.uxd3_app <- function(case_id, root, reuse) {
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
  e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
  e2e_select_omics(driver, "proteomics", assert_digest = TRUE, timeout = 60000L)
  e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
  if (reuse) e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
  app <- list(driver = driver, omic = "proteomics", paths = e2e_proteomics_project_paths(root, case_id))
  guiEntryInstallUniprotCache(app$paths)
  app
}

# Each run's group in design_matrix.tab and the sum of its values in data_cln.tab.
.uxd3_disk <- function(app) {
  table <- utils::read.delim(.uxd_file(app, "data_cln.tab"))
  quantity <- intersect(c("Abundance", "Precursor.Normalised", "Intensity"), names(table))[[1L]]
  sums <- tapply(table[[quantity]], table$Run, sum, na.rm = TRUE)
  design <- .uxd_design_file(app)
  design <- design[order(design$Run), ]
  data.frame(run = design$Run, group = design$group, sum = signif(as.numeric(sums[design$Run]), 8))
}

test_that("UXD3 proteomics: Undo after a restart leaves every sample its own values and group (B3)", {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["prot_lfq"]]
  case_id <- "UXD3-prot-restart"
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)

  app <- .uxd3_app(case_id, root, reuse = FALSE)
  Sys.sleep(10)
  e2e_upload_lane_inputs(app$driver, lane)
  e2e_click_process_import(app$driver, app$omic)
  e2e_wait_for_step_status(app$driver, app$omic, "setup_import", "complete", timeout = 300000L)
  e2e_switch_workflow_tab(app$driver, app$omic, "design_matrix", timeout = 120000L)
  e2e_wait_for_idle(app$driver, timeout = 120000L)
  design <- e2e_read_lane_design(lane)
  groups <- lapply(split(design$sample, design$group), e2e_match_available_values, available = .uxd_runs(app))
  .uxd_set(app, "main_tabs", "Factors")
  for (name in names(groups)) {
    .uxd_set(app, "new_factor", name)
    .uxd_click(app, "add_factor")
  }
  for (name in names(groups)) {
    .uxd_set(app, "main_tabs", "Assign Metadata")
    .uxd_select(app, "selected_runs", groups[[name]], TRUE)
    e2e_wait_for_input_id(app$driver, .uxd_id(app, "replicate_start"), timeout = 60000L)
    .uxd_select(app, "factor1_select", name)
    .uxd_click(app, "assign_metadata")
  }
  .uxd_set(app, "main_tabs", "Contrasts")
  .uxd_select(app, "contrast_group1", unlist(lane$groups)[[2L]])
  .uxd_select(app, "contrast_group2", unlist(lane$groups)[[1L]])
  .uxd_click(app, "add_contrast")
  first <- groups[[1L]][[1L]]
  second <- groups[[2L]][[1L]]
  .uxd_set(app, "main_tabs", "Rename Samples")
  for (step in list(c(first, "t1"), c(second, first), c("t1", second))) {
    .uxd_select(app, "sample_to_rename", step[[1L]])
    .uxd_set(app, "new_sample_name", step[[2L]])
    .uxd_click(app, "rename_sample")
  }
  .uxd_save(app, "swap saved")
  saved <- .uxd3_disk(app)
  print(saved)
  e2e_run_prot_protein_qc(app$driver, timeout = 300000L)
  e2e_wait_for_step_status(app$driver, app$omic, "quality_control", "complete", timeout = 300000L)
  e2e_run_prot_normalization_export(app$driver, timeout = 300000L)
  e2e_wait_for_step_status(app$driver, app$omic, "normalization", "complete", timeout = 300000L)
  e2e_wait_for_idle(app$driver, timeout = 300000L)
  e2e_stop_driver(app$driver)

  app <- .uxd3_app(case_id, root, reuse = TRUE)
  withr::defer(e2e_stop_driver(app$driver))
  # The differential analysis tab loads the saved session; its step status is not set on this route.
  e2e_run_prot_da(app$driver, timeout = 300000L)
  e2e_wait_for_idle(app$driver, timeout = 300000L)
  .uxd_notes(app, "after the session is loaded")
  e2e_switch_workflow_tab(app$driver, app$omic, "design_matrix", timeout = 120000L)
  e2e_wait_for_idle(app$driver, timeout = 120000L)
  # not restored is only known once the reset has reported
  said <- .uxd_reset(app, "last_save", function(x) grepl("last save undone|was not restored|Nothing was reset", x))
  expect_false(grepl("was not restored", said, fixed = TRUE))
  expect_setequal(.uxd_runs(app), saved$run)
  before <- file.mtime(.uxd_file(app, "design_matrix.tab"))
  .uxd_click(app, "save_results")
  Sys.sleep(8)
  e2e_wait_for_idle(app$driver, timeout = 180000L)
  try(e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "confirm_design_resave"), timeout = 10000L))
  Sys.sleep(8)
  e2e_wait_for_idle(app$driver, timeout = 180000L)
  .uxd_notes(app, "saved after Undo")
  # The save writes the folder again, or finds nothing changed: either way the files hold the user's design.
  cat("UXD proteomics written again:", file.mtime(.uxd_file(app, "design_matrix.tab")) > before, "\n")
  after <- .uxd3_disk(app)
  print(after)
  expect_identical(after, saved)
})
