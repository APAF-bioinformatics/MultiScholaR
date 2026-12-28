library(testthat)

# In the running app: a saved project's OWN design folder is opened with Import Existing Design, a comparison is added
# and Save Design pressed. The design on the page and the design file keep every sample's name and group (by value), and
# DIA and RNA go on through QC and normalisation. Lines starting `UXO` are what the run found.

.e2e_trx <- function(step, input) e2e_input_id("transcriptomics", step, input)

.e2e_trx_project_paths <- function(project_dir, experiment_label) {
  base_dir <- e2e_project_base_dir(project_dir, experiment_label)
  results <- file.path(base_dir, "results", "transcriptomics")
  list(base_dir = base_dir, source_dir = file.path(base_dir, "scripts", "transcriptomics"),
    results_summary_dir = file.path(base_dir, "results_summary", "transcriptomics"), da_output_dir = file.path(results, "da_genes"),
    publication_graphs_dir = file.path(results, "publication_graphs"), gene_qc_dir = file.path(results, "gene_qc"),
    integration_dir = file.path(base_dir, "integration"))
}

.e2e_trx_import <- function(driver, counts_file, timeout) {
  e2e_wait_for_selector(driver, "trx-tab-import", timeout = timeout)
  e2e_upload_file(driver, .e2e_trx("import", "assay1_file_std"), counts_file)
  e2e_wait_for_idle(driver, timeout = timeout)
  e2e_click_testid(driver, "trx-import-process", timeout = timeout)
}

.e2e_trx_design <- function(driver, design, timeout) {
  builder <- function(input) .e2e_trx("design", paste0("builder-", input))
  groups <- c("RPMI", "Sera")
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
    e2e_set_selectize_values(driver, builder("selected_runs"), e2e_match_available_values(design$Run[design$group == group], available), timeout = timeout)
    e2e_wait_for_input_id(driver, builder("replicate_start"), timeout = timeout)
    e2e_set_selectize_values(driver, builder("factor1_select"), group, timeout = timeout, multiple = FALSE)
    e2e_click_input_id(driver, builder("assign_metadata"), timeout = timeout)
  }
  e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = timeout)
  e2e_set_selectize_values(driver, builder("contrast_group1"), "Sera", timeout = timeout, multiple = FALSE)
  e2e_set_selectize_values(driver, builder("contrast_group2"), "RPMI", timeout = timeout, multiple = FALSE)
  e2e_click_input_id(driver, builder("add_contrast"), timeout = timeout)
  e2e_click_input_id(driver, builder("save_results"), timeout = timeout)
}

.e2e_trx_qc <- function(driver, timeout) {
  e2e_switch_workflow_tab(driver, "transcriptomics", "qc", timeout = timeout)
  e2e_wait_for_selector(driver, "trx-tab-qc", timeout = timeout)
  e2e_click_testid(driver, "trx-qc-apply-filter", timeout = timeout)
  e2e_wait_for_r6_state(driver, "transcriptomics", "trx_expression_filtered", timeout = timeout)
  e2e_set_input_and_idle(driver, .e2e_trx("qc", "trx_qc_tabs"), "Finalize QC", timeout = timeout)
  e2e_click_input_id(driver, .e2e_trx("qc", "s4_finalize-finalize_qc"), timeout = timeout)
}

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

.uxo_table <- function(app) {
  .uxp_design_tab(app)
  Sys.sleep(3)
  .uxp_text(app, .uxp_id(app, "data_table"))
}

.uxo_rows <- function(text) regmatches(text, gregexpr("[A-Za-z0-9_]+ (KO|WT|RPMI|Sera) (KO|WT|RPMI|Sera) [0-9]+", text))[[1L]]

.uxo_file <- function(dir) {
  design <- utils::read.delim(file.path(dir, "design_matrix.tab"), colClasses = "character")
  design <- design[order(design$Run), c("Run", "group", "replicates")]
  rownames(design) <- NULL
  design
}

# Open the project's own folder, add the reverse of its comparison, save.
.uxo_reopen_own <- function(app, source_dir) {
  table <- .uxo_table(app)
  saved <- .uxo_file(source_dir)
  contrasts <- readLines(file.path(source_dir, "contrast_strings.tab"))
  e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "show_import_modal"), timeout = 120000L)
  dir_input <- e2e_input_id(app$omic, "design",
    if (identical(app$omic, "proteomics")) "import_dir_text" else "import_dir")
  e2e_wait_for_input_id(app$driver, dir_input, timeout = 120000L)
  e2e_set_input_and_idle(app$driver, dir_input, source_dir, timeout = 60000L)
  e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "confirm_import"), timeout = 120000L)
  e2e_wait_for_idle(app$driver, timeout = 180000L)
  Sys.sleep(5)
  cat("UXO", app$label, "after the import said:", substr(.uxp_said(app), 1L, 500L), "\n")
  .uxp_design_tab(app)
  .uxp_set(app, "main_tabs", "Contrasts")
  groups <- rev(strsplit(sub("^.*=", "", contrasts[[1L]]), "-", fixed = TRUE)[[1L]])
  groups <- sub("^group", "", groups)
  choices <- e2e_selectize_option_values(app$driver, .uxp_id(app, "contrast_group1"), timeout = 60000L)
  for (side in 1:2) e2e_set_selectize_values(app$driver, .uxp_id(app, paste0("contrast_group", side)),
    e2e_match_available_values(groups[[side]], choices), timeout = 60000L, multiple = FALSE)
  .uxp_click(app, "add_contrast")
  .uxp_click(app, "save_results")
  e2e_wait_for_idle(app$driver, timeout = 180000L)
  Sys.sleep(5)
  cat("UXO", app$label, "after Save said:", substr(.uxp_said(app), 1L, 500L), "\n")
  after <- e2e_read_until(function() .uxo_table(app), function(x) identical(.uxo_rows(x), .uxo_rows(table)))
  cat("UXO", app$label, "page before:", substr(table, 1L, 400L), "\n")
  cat("UXO", app$label, "page after: ", substr(after, 1L, 400L), "\n")
  written <- .uxo_file(source_dir)
  cat("UXO", app$label, "file after:", paste(written$Run, written$group, sep = "=", collapse = " "), "\n")
  # After Save the table also lists the column the save works out (tech_rep_group); each row's name, group and
  # replicate must be as before.
  expect_identical(.uxo_rows(after), .uxo_rows(table))
  expect_identical(written, saved)
  expect_length(setdiff(readLines(file.path(source_dir, "contrast_strings.tab")), contrasts), 1L)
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

.uxo_lane <- function(lane_id, omic) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  root <- file.path(tempdir(), paste0("uxo-", lane_id, "-", Sys.getpid()))
  dir.create(root)
  app <- .uxo_start(paste0("UXO-", lane_id), omic, root)
  e2e_with_failure_artifacts(app$driver, app$label, {
    e2e_upload_lane_inputs(app$driver, lane)
    e2e_click_process_import(app$driver, omic)
    e2e_wait_for_step_status(app$driver, omic, "setup_import", "complete", timeout = 180000L)
    .uxp_first_design(app, lane)
    .uxo_reopen_own(app, app$source_dir)
    if (identical(lane_id, "prot_dia")) {
      .uxp_qc_norm(app, lane_id)
      done <- "Filtered session data exported successfully!"
      expect_match(e2e_read_until(function() .uxp_said(app), done, 240000L), done, fixed = TRUE)
    }
  })
}

test_that("UXO DIA: the project's own design folder keeps every sample", {
  .uxo_lane("prot_dia", "proteomics")
})
test_that("UXO MaxQuant LFQ: the project's own design folder keeps every sample", {
  .uxo_lane("prot_lfq", "proteomics")
})
test_that("UXO TMT: the project's own design folder keeps every sample", {
  .uxo_lane("prot_tmt", "proteomics")
})
test_that("UXO lipidomics: the project's own design folder keeps every sample", {
  .uxo_lane("lipid_canonical", "lipidomics")
})
test_that("UXO metabolomics: the project's own design folder keeps every sample", {
  .uxo_lane("metab_lc", "metabolomics")
})

test_that("UXO RNA: the project's own design folder keeps every sample", {
  skip_if_no_e2e_browser()
  skipWithoutTrxDeclReference()
  reference <- trxDeclReference("trx_edge_12")
  design <- utils::read.delim(file.path(reference$dir, "design_matrix.tab"), stringsAsFactors = FALSE)
  root <- file.path(tempdir(), paste0("uxo-trx-", Sys.getpid()))
  dir.create(root)
  app <- .uxo_start("UXO-trx", "transcriptomics", root)
  timeout <- 300000L
  e2e_with_failure_artifacts(app$driver, app$label, {
    .e2e_trx_import(app$driver, file.path(reference$dir, "counts.tsv"), timeout)
    e2e_wait_for_step_status(app$driver, "transcriptomics", "setup_import", "complete", timeout = timeout)
    .e2e_trx_design(app$driver, design, timeout)
    e2e_wait_for_step_status(app$driver, "transcriptomics", "design_matrix", "complete", timeout = timeout)
    .uxo_reopen_own(app, app$source_dir)
    .e2e_trx_qc(app$driver, timeout)
    e2e_wait_for_step_status(app$driver, "transcriptomics", "quality_control", "complete", timeout = timeout)
    e2e_switch_workflow_tab(app$driver, "transcriptomics", "norm", timeout = timeout)
    e2e_choose_ruv_design(app$driver, "transcriptomics", "groups_all_features", timeout = timeout)
    e2e_click_testid(app$driver, "trx-norm-run", timeout = timeout)
    e2e_wait_for_step_status(app$driver, "transcriptomics", "normalization", "complete", timeout = timeout)
  })
})
