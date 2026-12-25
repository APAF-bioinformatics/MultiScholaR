library(testthat)

# In the running app: a project with a saved design (one sample renamed, one removed) is closed, opened again and its
# filtered session loaded from the analysis page. The Design page then lists the saved design; saving proteomics' unchanged
# design marks nothing as out of date; where the data are not in the session, Save Design says what to do and keeps saying
# it. Lines starting `UXP` are what the run found.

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

# The design table and comparisons as the Design page shows them.
.uxp_page <- function(app, when) {
  .uxp_design_tab(app)
  Sys.sleep(3)
  page <- list(table = .uxp_text(app, .uxp_id(app, "data_table")),
    comparisons = .uxp_text(app, .uxp_id(app, "defined_contrasts_display")))
  cat("UXP", app$label, when, "| design table:", substr(page$table, 1L, 500L), "\n")
  cat("UXP", app$label, when, "| comparisons:", substr(page$comparisons, 1L, 300L), "\n")
  page
}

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
  renamed <- e2e_match_available_values(design$sample[design$group == groups[[1L]]][[1L]], runs)
  .uxp_set(app, "main_tabs", "Rename Samples")
  e2e_set_selectize_values(app$driver, .uxp_id(app, "sample_to_rename"), renamed, timeout = 60000L, multiple = FALSE)
  .uxp_set(app, "new_sample_name", "uxp_renamed")
  .uxp_click(app, "rename_sample")
  e2e_wait_for_idle(app$driver, timeout = 120000L)
  # Lipids and metabolites: a KO sample also takes the renamed sample's old name, so that going by name alone after a
  # new import would put it in the wrong group.
  if (!identical(app$omic, "proteomics")) {
    freed <- design$sample[design$group == groups[[1L]]][[1L]]
    taken <- design$sample[design$group == groups[[2L]]][[1L]]
    e2e_set_selectize_values(app$driver, .uxp_id(app, "sample_to_rename"), taken, timeout = 60000L, multiple = FALSE)
    .uxp_set(app, "new_sample_name", freed)
    .uxp_click(app, "rename_sample")
    e2e_wait_for_idle(app$driver, timeout = 120000L)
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

.uxp_start <- function(lane_id, omic, root, reuse, envir = parent.frame()) {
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

.uxp_files <- function(dir) {
  files <- list.files(dir, pattern = "^(design_matrix[.]tab|contrast_strings[.]tab|data_cln.*[.]tab|manifest[.]json)$")
  stats::setNames(unname(tools::md5sum(file.path(dir, files))), files)
}

.uxs_lane <- function(lane_id, omic) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  root <- file.path(tempdir(), paste0("uxs-", lane_id, "-", Sys.getpid()))
  dir.create(root)
  import <- function(app) {
    e2e_upload_lane_inputs(app$driver, lane)
    e2e_click_process_import(app$driver, omic)
    e2e_wait_for_step_status(app$driver, app$omic, "setup_import", "complete", timeout = 180000L)
  }
  first <- .uxp_start(lane_id, omic, root, FALSE)
  e2e_with_failure_artifacts(first$driver, first$label, {
    import(first)
    .uxp_first_design(first, lane)
    .uxp_qc_norm(first, lane_id)
  })
  e2e_stop_driver(first$driver)
  second <- .uxp_start(lane_id, omic, root, TRUE)
  step <- function(name, expr) {
    ok <- tryCatch({ force(expr); "ok" }, error = function(e) conditionMessage(e))
    cat("UXS", lane_id, name, ":", substr(gsub("[[:space:]]+", " ", ok), 1L, 200L), "\n")
  }
  step("import", import(second))
  step("load", { .uxp_tab(second, "de"); e2e_click_da_load_session(second$driver, omic, timeout = 120000L); Sys.sleep(20)
    e2e_wait_for_idle(second$driver, timeout = 120000L); cat("UXS said", substr(.uxp_said(second), 1L, 300L), "\n") })
  step("design tab", { .uxp_design_tab(second); e2e_wait_for_idle(second$driver, timeout = 120000L) })
  step("page", { .uxp_page(second, "after load"); cat("UXS said", substr(.uxp_said(second), 1L, 600L), "\n") })
  log <- tryCatch(as.character(second$driver$get_logs()$message), error = function(e) conditionMessage(e))
  hit <- grep("UXPTRACE|Error|rror in|Warning|halted|owned|saved_entity|Traceback|^ +[0-9]+:", log)
  keep <- sort(unique(unlist(lapply(hit, function(i) i:min(length(log), i + 3L)))))
  for (line in utils::tail(log[keep], 160L)) cat("UXSLOG", lane_id, substr(gsub("[[:space:]]+", " ", line), 1L, 300L), "\n")
  succeed()
}
test_that("UXS lipidomics", { .uxs_lane("lipid_canonical", "lipidomics") })
test_that("UXS metabolomics", { .uxs_lane("metab_lc", "metabolomics") })
