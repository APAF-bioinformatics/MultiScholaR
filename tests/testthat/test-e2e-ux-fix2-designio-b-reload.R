library(testthat)

# In the running app: after a differential analysis, and one with an edited formula, the project is closed, opened again
# and its filtered session loaded. It loads, and the analysis page holds the formula run last. A run with an unchanged
# formula writes nothing to config.ini. Lines starting `UXR` are what the run found.

# The project and design helpers of the Design page's app test.
for (.uxr_call in parse(testthat::test_path("test-e2e-ux-fix2-designio-b.R"))) {
  if (is.call(.uxr_call) && identical(.uxr_call[[1L]], as.name("<-"))) eval(.uxr_call)
}

.uxr_edited <- "~ 0 + group + replicates"

.uxr_js <- function(app, script) app$driver$get_js(script)

.uxr_box <- function(app) .uxr_js(app, sprintf("(document.getElementById(%s)||{}).value || ''",
  jsonlite::toJSON(e2e_input_id(app$omic, "da", "formula_string"), auto_unbox = TRUE)))

.uxr_said <- function(app) gsub("[[:space:]]+", " ", .uxr_js(app,
  "Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' | ')"))

.uxr_go_da <- function(app) {
  e2e_switch_workflow_tab(app$driver, app$omic, if (identical(app$omic, "proteomics")) "differential_expression" else "de",
    timeout = 120000L)
  e2e_wait_for_idle(app$driver, timeout = 120000L)
}

.uxr_recorded <- function(app) readOmicsDesignFolderFormula(app$source_dir)

# Runs the analysis with the box's formula and waits until the run has been delivered.
.uxr_run <- function(app, formula) {
  e2e_click_da_run(app$driver, app$omic, timeout = 120000L)
  if (identical(app$omic, "proteomics")) e2e_click_optional_input_id(app$driver,
    e2e_input_id("proteomics", "da", "acknowledge_qvalue_warning"), timeout = 20000L)
  e2e_wait_for_step_status(app$driver, app$omic,
    if (identical(app$omic, "proteomics")) "differential_expression" else "differential_analysis", "complete",
    timeout = 600000L)
  for (attempt in 1:120) {
    if (identical(.uxr_recorded(app), formula)) break
    Sys.sleep(2)
  }
  e2e_wait_for_idle(app$driver, timeout = 600000L)
  Sys.sleep(5)
  cat("UXR", app$label, "after the run of", formula, "page says:", substr(.uxr_said(app), 1L, 600L), "\n")
}

.uxr_qc_norm <- function(app, lane_id) {
  driver <- app$driver
  if (identical(app$omic, "proteomics")) {
    if (lane_id == "prot_dia_limpa") {
      e2e_run_prot_dia_limpa_qc(driver, timeout = 300000L)
      e2e_run_prot_dia_limpa_normalization_export(driver, timeout = 300000L)
    } else {
      if (lane_id == "prot_dia") e2e_run_prot_dia_qc(driver, timeout = 300000L, replicate_column = app$replicate_column,
        protein_min_groups = if (is.null(app$protein_min_groups)) 1 else app$protein_min_groups) else
        e2e_run_prot_protein_qc(driver, timeout = 180000L)
      e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
      e2e_run_prot_normalization_export(driver, timeout = 240000L)
    }
  } else if (identical(app$omic, "lipidomics")) {
    e2e_run_lipid_qc_finalize(driver, timeout = 240000L)
    e2e_wait_for_step_status(driver, app$omic, "quality_control", "complete", timeout = 240000L)
    e2e_run_lipid_normalization_export(driver, timeout = 240000L)
  } else {
    e2e_run_metab_qc_finalize(driver, timeout = 240000L)
    e2e_wait_for_step_status(driver, app$omic, "quality_control", "complete", timeout = 240000L)
    e2e_run_metab_normalization_export(driver, timeout = 240000L)
  }
  e2e_wait_for_idle(driver, timeout = 240000L)
}

.uxr_qc_norm_again <- function(app, lane_id) {
  if (lane_id == "prot_dia_limpa") e2e_run_prot_dia_limpa_normalization_export(app$driver, timeout = 300000L) else
    e2e_run_prot_normalization_export(app$driver, timeout = 240000L)
  # an export notice of the first normalisation can satisfy the helper before this export is done
  Sys.sleep(30)
  e2e_wait_for_idle(app$driver, timeout = 300000L)
}

.uxr_lane <- function(lane_id, omic) {
  skip_if_no_e2e_browser()
  if (identical(lane_id, "prot_dia_limpa")) skip_if_not_installed("limpa")
  lane <- read_e2e_manifest()[[lane_id]]
  root <- file.path(tempdir(), paste0("uxr-", lane_id, "-", Sys.getpid()))
  dir.create(root)
  start <- function(reuse, envir = parent.frame()) {
    driver <- e2e_new_app_driver(case_id = paste0("UXR", if (reuse) "B", "-", lane_id), launch_surface = "run_app",
      timeout = 90000L, load_timeout = 180000L)
    withr::defer(e2e_stop_driver(driver), envir = envir)
    e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
    e2e_select_omics(driver, omic, assert_digest = TRUE, timeout = 60000L)
    e2e_complete_project_setup(driver, "uxr", root, timeout = 60000L)
    if (reuse) {
      Sys.sleep(2)
      e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
    }
    Sys.sleep(3)
    list(driver = driver, omic = omic, label = lane_id,
      source_dir = file.path(e2e_project_base_dir(root, "uxr"), "scripts", omic))
  }
  cache <- function() if (identical(omic, "proteomics"))
    guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, "uxr"))

  first <- start(FALSE)
  e2e_with_failure_artifacts(first$driver, first$label, {
    if (identical(omic, "proteomics")) {
      cache()
      e2e_wait_for_selector(first$driver, "prot-import-process", timeout = 180000L)
      e2e_wait_for_idle(first$driver, timeout = 180000L)
    }
    e2e_upload_lane_inputs(first$driver, lane)
    if (identical(lane_id, "prot_dia_limpa")) e2e_set_input_and_idle(first$driver,
      e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(first$driver, omic)
    e2e_wait_for_step_status(first$driver, omic, "setup_import", "complete", timeout = 180000L)
    .uxd_design(first, lane)
    .uxr_qc_norm(first, lane_id)
    .uxr_go_da(first)
    saved <- .uxr_box(first)
    config <- file.path(first$source_dir, "config.ini")
    before <- readBin(config, "raw", file.size(config))
    .uxr_run(first, saved)
    expect_identical(readBin(config, "raw", file.size(config)), before)
    e2e_set_input_and_idle(first$driver, e2e_input_id(omic, "da", "formula_string"), .uxr_edited, timeout = 60000L)
    .uxr_run(first, .uxr_edited)
    expect_identical(.uxr_recorded(first), .uxr_edited)
  })
  e2e_stop_driver(first$driver)

  second <- start(TRUE)
  e2e_with_failure_artifacts(second$driver, second$label, {
    cache()
    .uxr_go_da(second)
    e2e_click_da_load_session(second$driver, omic, timeout = 120000L)
    said <- ""
    for (attempt in 1:90) {
      # the load may ask first
      second$driver$get_js(paste0("document.querySelectorAll('[id$=confirm_load_session], ",
        "[id$=confirm_replace_session]').forEach(function(b){b.click();}); true"))
      said <- .uxr_said(second)
      if (grepl("Session (of [^\n]*)?loaded|Error loading session", said)) break
      Sys.sleep(2)
    }
    e2e_wait_for_idle(second$driver, timeout = 240000L)
    Sys.sleep(3)
    cat("UXR", second$label, "load says:", substr(said, 1L, 600L), "| box:", .uxr_box(second), "\n")
    expect_match(said, "Session (of [^\n]*)?loaded")
    expect_identical(.uxr_box(second), .uxr_edited)
    numbers <- "'replicates' holds numbers and is used as labels"
    lines <- e2e_read_until(function() gsub("[[:space:]]+", " ", .uxr_js(second,
      "Array.from(document.querySelectorAll('[id$=\"-da_residual_df_lines\"]')).map(function(e){return e.innerText}).join(' ')")),
      numbers)
    cat("UXR", second$label, "analysis page before Run:", substr(lines, 1L, 600L), "\n")
    expect_match(lines, "'replicates' holds numbers and is used as labels", fixed = TRUE)
  })
}

# A formula-only save, then the normalisation again: the session exported afterwards restores the saved formula, not the
# one the normalised data still holds from the first design save.
.uxr_saved_formula <- function(lane_id) {
  skip_if_no_e2e_browser()
  if (identical(lane_id, "prot_dia_limpa")) skip_if_not_installed("limpa")
  lane <- read_e2e_manifest()[[lane_id]]
  root <- file.path(tempdir(), paste0("uxrf-", lane_id, "-", Sys.getpid()))
  dir.create(root)
  driver <- e2e_new_app_driver(case_id = paste0("UXRF-", lane_id), launch_surface = "run_app", timeout = 90000L,
    load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
  e2e_select_omics(driver, "proteomics", assert_digest = TRUE, timeout = 60000L)
  e2e_complete_project_setup(driver, "uxrf", root, timeout = 60000L)
  app <- list(driver = driver, omic = "proteomics", label = paste(lane_id, "saved formula"),
    source_dir = file.path(e2e_project_base_dir(root, "uxrf"), "scripts", "proteomics"))
  first <- "~ 0 + group + replicates"
  e2e_with_failure_artifacts(driver, app$label, {
    guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, "uxrf"))
    e2e_wait_for_selector(driver, "prot-import-process", timeout = 180000L)
    e2e_wait_for_idle(driver, timeout = 180000L)
    e2e_upload_lane_inputs(driver, lane)
    if (identical(lane_id, "prot_dia_limpa")) e2e_set_input_and_idle(driver,
      e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
    .uxd_design(app, lane)
    .uxd_set(app, "main_tabs", "Formula")
    .uxd_set(app, "formula_string", first)
    .uxd_save(app)
    .uxr_qc_norm(app, lane_id)
    # only the formula changes
    .uxd_tab(app)
    .uxd_set(app, "main_tabs", "Formula")
    .uxd_set(app, "formula_string", "~ 0 + group")
    .uxd_click(app, "save_results")
    e2e_wait_for_idle(driver, timeout = 120000L)
    e2e_click_optional_input_id(driver, e2e_input_id("proteomics", "design", "confirm_design_resave"), timeout = 20000L)
    e2e_wait_for_idle(driver, timeout = 180000L)
    expect_identical(.uxr_recorded(app), "~ 0 + group")
    # the whole normalisation again, as the first time (limpa's includes its RUV covariates step), and its export
    .uxr_qc_norm_again(app, lane_id)
    .uxr_go_da(app)
    e2e_click_da_load_session(driver, "proteomics", timeout = 120000L)
    said <- ""
    for (attempt in 1:90) {
      # the load may ask first
      driver$get_js(paste0("document.querySelectorAll('[id$=confirm_load_session], ",
        "[id$=confirm_replace_session]').forEach(function(b){b.click();}); true"))
      said <- .uxr_said(app)
      if (grepl("Session (of [^\n]*)?loaded|Error loading session", said)) break
      Sys.sleep(2)
    }
    e2e_wait_for_idle(driver, timeout = 240000L)
    Sys.sleep(3)
    cat("UXR", app$label, "load says:", substr(said, 1L, 900L), "| box:", .uxr_box(app), "\n")
    expect_match(said, "Session (of [^\n]*)?loaded")
    expect_identical(.uxr_box(app), "~ 0 + group")
    .uxr_run(app, "~ 0 + group")
    expect_identical(.uxr_recorded(app), "~ 0 + group")
  })
}

for (lane_id in c("prot_dia", "prot_dia_limpa", "prot_tmt", "prot_lfq")) local({
  lane_id <- lane_id
  test_that(sprintf("UXR %s: a formula saved before normalising again is the one the loaded session holds", lane_id), {
    .uxr_saved_formula(lane_id)
  })
})

test_that("UXR DIA: the session loads after an analysis with an edited formula", {
  .uxr_lane("prot_dia", "proteomics")
})

test_that("UXR DIA with limpa: the session loads after an analysis with an edited formula", {
  .uxr_lane("prot_dia_limpa", "proteomics")
})

test_that("UXR TMT: the session loads after an analysis with an edited formula", {
  .uxr_lane("prot_tmt", "proteomics")
})

test_that("UXR MaxQuant LFQ: the session loads after an analysis with an edited formula", {
  .uxr_lane("prot_lfq", "proteomics")
})

test_that("UXR lipidomics: the session loads after an analysis with an edited formula", {
  .uxr_lane("lipid_canonical", "lipidomics")
})

test_that("UXR metabolomics: the session loads after an analysis with an edited formula", {
  .uxr_lane("metab_lc", "metabolomics")
})
