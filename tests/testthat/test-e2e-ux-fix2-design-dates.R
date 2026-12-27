library(testthat)

# In the running app: a design is saved, then a corrected one (one KO and one WT sample exchanged, with date and time
# columns) is imported and saved, and the analysis run. The fitted groups (read from the downloaded results), the design
# file and every published design table hold the corrected groups. Lines starting `UXT` are what the run found.

.uxp_id <- function(app, input) e2e_input_id(app$omic, "design", paste0("builder-", input))
.uxp_set <- function(app, input, value) e2e_set_input_and_idle(app$driver, .uxp_id(app, input), value, timeout = 90000L)
.uxp_click <- function(app, input) e2e_click_input_id(app$driver, .uxp_id(app, input), timeout = 90000L)
.uxp_tab <- function(app, tab) {
  e2e_switch_workflow_tab(app$driver, app$omic, tab, timeout = 120000L)
  e2e_wait_for_idle(app$driver, timeout = 120000L)
}
.uxp_design_tab <- function(app) .uxp_tab(app, if (identical(app$omic, "proteomics")) "design_matrix" else "design")
.uxp_text <- function(app, id) gsub("[[:space:]]+", " ", app$driver$get_js(sprintf(
  "(function(){var e=document.getElementById(%s); return e ? e.innerText : 'absent';})()",
  jsonlite::toJSON(id, auto_unbox = TRUE))))
.uxp_said <- function(app) gsub("[[:space:]]+", " ", app$driver$get_js(
  "Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' | ')"))

# The lane's groups and first comparison, one sample renamed and one removed, saved.
.uxp_first_design <- function(app, lane) {
  design <- e2e_read_lane_design(lane)
  groups <- unique(design$group)
  .uxp_design_tab(app)
  .uxp_set(app, "main_tabs", "Factors")
  for (group in groups) {
    .uxp_set(app, "new_factor", group)
    .uxp_click(app, "add_factor")
  }
  .uxp_set(app, "main_tabs", "Assign Metadata")
  runs <- e2e_selectize_option_values(app$driver, .uxp_id(app, "selected_runs"), timeout = 60000L)
  for (group in groups) {
    e2e_set_selectize_values(app$driver, .uxp_id(app, "selected_runs"),
      e2e_match_available_values(design$sample[design$group == group], runs), timeout = 60000L)
    e2e_wait_for_input_id(app$driver, .uxp_id(app, "replicate_start"), timeout = 60000L)
    e2e_set_selectize_values(app$driver, .uxp_id(app, "factor1_select"), group, timeout = 60000L, multiple = FALSE)
    .uxp_click(app, "assign_metadata")
  }
  contrast <- strsplit(lane$expected_contrasts[[1L]], "_vs_", fixed = TRUE)[[1L]]
  .uxp_set(app, "main_tabs", "Contrasts")
  choices <- e2e_selectize_option_values(app$driver, .uxp_id(app, "contrast_group1"), timeout = 60000L)
  for (side in 1:2) e2e_set_selectize_values(app$driver, .uxp_id(app, paste0("contrast_group", side)),
    e2e_match_available_values(contrast[[side]], choices), timeout = 60000L, multiple = FALSE)
  .uxp_click(app, "add_contrast")
  .uxp_click(app, "save_results")
  e2e_wait_for_idle(app$driver, timeout = 180000L)
  e2e_wait_for_step_status(app$driver, app$omic, "design_matrix", "complete", timeout = 180000L)
}

.uxp_qc_norm <- function(app, lane_id) {
  driver <- app$driver
  if (identical(app$omic, "lipidomics")) {
    e2e_run_lipid_qc_finalize(driver, timeout = 240000L)
    e2e_wait_for_step_status(driver, app$omic, "quality_control", "complete", timeout = 240000L)
    e2e_run_lipid_normalization_export(driver, timeout = 240000L)
  } else if (identical(app$omic, "metabolomics")) {
    e2e_run_metab_qc_finalize(driver, timeout = 240000L)
    e2e_wait_for_step_status(driver, app$omic, "quality_control", "complete", timeout = 240000L)
    e2e_run_metab_normalization_export(driver, timeout = 240000L)
  } else if (identical(lane_id, "prot_dia_limpa")) {
    e2e_run_prot_dia_limpa_qc(driver, timeout = 300000L)
    e2e_run_prot_dia_limpa_normalization_export(driver, timeout = 300000L)
  } else {
    if (identical(lane_id, "prot_dia")) e2e_run_prot_dia_qc(driver, timeout = 300000L) else
      e2e_run_prot_protein_qc(driver, timeout = 180000L)
    e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
    e2e_run_prot_normalization_export(driver, timeout = 240000L)
  }
  e2e_wait_for_idle(driver, timeout = 240000L)
}

.uxo_start <- function(case_id, omic, root, envir = parent.frame()) {
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver), envir = envir)
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, assert_digest = !identical(omic, "transcriptomics"), timeout = 60000L)
  e2e_complete_project_setup(driver, "uxo", root, timeout = 60000L)
  Sys.sleep(5)
  list(driver = driver, omic = omic, label = case_id,
    source_dir = file.path(e2e_project_base_dir(root, "uxo"), "scripts", omic))
}

.uxt_groups <- function(table) stats::setNames(as.character(table$group), table$Run)[sort(table$Run)]

.uxt_lane <- function(lane_id, omic) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  root <- file.path(tempdir(), paste0("uxt-", lane_id, "-", Sys.getpid()))
  dir.create(root)
  app <- .uxo_start(paste0("UXT-", lane_id), omic, root)
  e2e_with_failure_artifacts(app$driver, app$label, {
    e2e_upload_lane_inputs(app$driver, lane)
    e2e_click_process_import(app$driver, omic)
    e2e_answer_start_again(app$driver)
    e2e_wait_for_step_status(app$driver, omic, "setup_import", "complete", timeout = 180000L)
    .uxp_first_design(app, lane)
    design <- utils::read.delim(file.path(app$source_dir, "design_matrix.tab"), colClasses = "character",
      check.names = FALSE)
    design$tech_rep_group <- NULL
    exchanged <- c(which(design$group == unique(design$group)[[1L]])[[1L]],
      which(design$group == unique(design$group)[[2L]])[[1L]])
    corrected <- design
    moved <- intersect(c("group", "factor1", "replicates"), names(corrected))
    corrected[exchanged, moved] <- corrected[rev(exchanged), moved]
    corrected$visit <- sprintf("2026-03-%02d", seq_len(nrow(corrected)))
    corrected$taken <- paste(corrected$visit, "10:30")
    folder <- file.path(root, "corrected")
    dir.create(folder)
    utils::write.table(corrected, file.path(folder, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE,
      na = "NA")
    file.copy(file.path(app$source_dir, "contrast_strings.tab"), folder)
    # Proteomics applies the design file to the imported data. A lipid design-only import of these tables is refused
    # for their retention-time columns, so the lipid lane opens a copy of the whole saved folder with the design edited.
    if (!identical(omic, "proteomics")) file.copy(setdiff(list.files(app$source_dir,
      pattern = "^(data_cln.*[.]tab|assay_manifest[.]txt|column_mapping[.]json|config[.]ini|manifest[.]json)$",
      full.names = TRUE), character(0)), folder)

    e2e_click_input_id(app$driver, e2e_input_id(omic, "design", "show_import_modal"), timeout = 120000L)
    dir_input <- e2e_input_id(omic, "design", if (identical(omic, "proteomics")) "import_dir_text" else "import_dir")
    e2e_wait_for_input_id(app$driver, dir_input, timeout = 120000L)
    e2e_set_input_and_idle(app$driver, dir_input, folder, timeout = 60000L)
    e2e_click_input_id(app$driver, e2e_input_id(omic, "design", "confirm_import"), timeout = 120000L)
    e2e_answer_start_again(app$driver)
    e2e_wait_for_idle(app$driver, timeout = 180000L)
    Sys.sleep(5)
    cat("UXT", lane_id, "after the import said:", substr(.uxp_said(app), 1L, 400L), "\n")
    .uxp_design_tab(app)
    on_disk <- utils::read.delim(file.path(app$source_dir, "design_matrix.tab"), colClasses = "character",
      check.names = FALSE)
    cat("UXT", lane_id, "file before Save:", paste(on_disk$Run, on_disk$group, sep = "=", collapse = " "), "\n")
    cat("UXT", lane_id, "page before Save:", substr(.uxp_text(app, .uxp_id(app, "data_table")), 1L, 600L), "\n")
    .uxp_click(app, "save_results")
    e2e_wait_for_idle(app$driver, timeout = 180000L)
    Sys.sleep(5)
    said <- e2e_read_until(function() .uxp_said(app),
      function(x) grepl("saved successfully|saved without comparisons|Error saving design", x), 180000L)
    cat("UXT", lane_id, "after Save said:", substr(said, 1L, 500L), "\n")
    expect_false(grepl("Error saving design", said, fixed = TRUE))
    written <- utils::read.delim(file.path(app$source_dir, "design_matrix.tab"), colClasses = "character",
      check.names = FALSE)
    cat("UXT", lane_id, "file:", paste(written$Run, written$group, sep = "=", collapse = " "), "\n")
    expect_identical(.uxt_groups(written), .uxt_groups(corrected))

    .uxp_qc_norm(app, lane_id)
    .uxp_tab(app, if (identical(omic, "proteomics")) "differential_expression" else "de")
    switch(omic, proteomics = e2e_run_prot_da(app$driver, timeout = 300000L),
      lipidomics = e2e_run_lipid_da(app$driver, timeout = 300000L))
    file <- e2e_get_download(app$driver, e2e_input_id(omic, "da", "download_da_results"),
      artifact_dir = e2e_case_artifact_dir(app$label), filename = "da.download")
    results <- if (identical(readBin(file, "raw", 2L), charToRaw("PK"))) {
      sheet <- paste0(file, ".xlsx")
      file.copy(file, sheet, overwrite = TRUE)
      as.data.frame(openxlsx::read.xlsx(sheet))
    } else utils::read.delim(file, sep = if (grepl("\t", readLines(file, n = 1L))) "\t" else ",", check.names = FALSE)
    columns <- grep("^(log2norm|intensity)[.]", names(results), value = TRUE)
    runs <- sub("^(log2norm|intensity)[.](.*)[.][^.]+$", "\\2", columns)
    fitted <- stats::setNames(sub("^.*[.]", "", columns), runs)
    fitted <- fitted[sort(names(fitted))]
    cat("UXT", lane_id, "fitted:", paste(names(fitted), fitted, sep = "=", collapse = " "), "\n")
    expect_identical(fitted, .uxt_groups(corrected))

    .uxp_tab(app, if (identical(omic, "proteomics")) "session_summary" else "summary")
    e2e_set_input_and_idle(app$driver, e2e_input_id(omic, "summary", "experiment_label"), "uxt", timeout = 60000L)
    e2e_click_summary_action(app$driver, omic, "save_workflow_args")
    e2e_wait_for_idle(app$driver, timeout = 240000L)
    e2e_click_summary_action(app$driver, omic, "copy_publication")
    e2e_wait_for_idle(app$driver, timeout = 240000L)
    published <- list.files(file.path(e2e_project_base_dir(root, "uxo"), "results_summary"), pattern = "design.*[.](tab|tsv|csv|xlsx)$",
      recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
    cat("UXT", lane_id, "published design tables:", paste(published, collapse = " "), "\n")
    for (path in published) {
      table <- if (grepl("xlsx$", path)) openxlsx::read.xlsx(path) else
        utils::read.delim(path, sep = if (grepl("csv$", path)) "," else "\t", colClasses = "character")
      if (all(c("Run", "group") %in% names(table))) expect_identical(.uxt_groups(table), .uxt_groups(corrected))
    }
  })
}

test_that("UXT MaxQuant LFQ: a corrected design with date columns is saved, fitted and published", {
  .uxt_lane("prot_lfq", "proteomics")
})
test_that("UXT DIA: a corrected design with date columns is saved, fitted and published", {
  .uxt_lane("prot_dia", "proteomics")
})
test_that("UXT lipidomics: a corrected design with date columns is saved, fitted and published", {
  .uxt_lane("lipid_canonical", "lipidomics")
})
