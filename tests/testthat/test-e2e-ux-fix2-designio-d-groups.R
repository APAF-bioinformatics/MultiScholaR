library(testthat)

# In the running app: a proteomics project is opened again and its filtered session loaded from the analysis page. What
# the Design page then shows is printed on lines starting `UXG`, and it must list the project's two groups.

# The project, design and reload helpers of the Design page's app tests.
for (.uxg_file in c("test-e2e-ux-fix2-designio-b.R", "test-e2e-ux-fix2-designio-b-reload.R")) {
  for (.uxg_call in parse(testthat::test_path(.uxg_file))) {
    if (is.call(.uxg_call) && identical(.uxg_call[[1L]], as.name("<-"))) eval(.uxg_call)
  }
}

.uxg_design_page <- function(app, when) {
  e2e_switch_workflow_tab(app$driver, "proteomics", "design_matrix", timeout = 120000L)
  e2e_wait_for_idle(app$driver, timeout = 120000L)
  app$driver$get_js(paste0("Array.from(document.querySelectorAll('a[data-value=\"Contrasts\"]'))",
    ".forEach(function(a){ a.click(); })"))
  Sys.sleep(5)
  e2e_wait_for_idle(app$driver, timeout = 120000L)
  id <- jsonlite::toJSON(e2e_input_id("proteomics", "design", "builder-contrast_group1"), auto_unbox = TRUE)
  offered <- app$driver$get_js(sprintf(paste0("(function(){var e=document.getElementById(%s);",
    "return e && e.selectize ? Object.keys(e.selectize.options).join(',') : (e ? 'no list' : 'no box');})()"), id))
  page <- app$driver$get_js("Array.from(document.querySelectorAll('.tab-pane.active')).map(function(e){return e.innerText;}).join(' | ')")
  text <- function(output) {
    shown <- app$driver$get_js(sprintf("(function(){var e=document.getElementById(%s); return e ? e.innerText : 'absent';})()",
      jsonlite::toJSON(e2e_input_id("proteomics", "design", paste0("builder-", output)), auto_unbox = TRUE)))
    substr(gsub("[[:space:]]+", " ", shown), 1L, 500L)
  }
  cat("UXG", app$label, when, "| groups offered:", offered, "\n")
  cat("UXG", app$label, when, "| group labels:", text("available_factors_display"), "\n")
  cat("UXG", app$label, when, "| comparisons:", text("defined_contrasts_display"), "\n")
  table <- text("data_table")
  cat("UXG", app$label, when, "| design table:", table, "\n")
  list(offered = offered, table = table)
}

.uxg_lane <- function(lane_id) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  root <- file.path(tempdir(), paste0("uxg-", lane_id, "-", Sys.getpid()))
  dir.create(root)
  start <- function(reuse, envir = parent.frame()) {
    driver <- e2e_new_app_driver(case_id = paste0("UXG", if (reuse) "B", "-", lane_id), launch_surface = "run_app",
      timeout = 90000L, load_timeout = 180000L)
    withr::defer(e2e_stop_driver(driver), envir = envir)
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", assert_digest = TRUE, timeout = 60000L)
    e2e_complete_project_setup(driver, "uxg", root, timeout = 60000L)
    if (reuse) {
      Sys.sleep(2)
      e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
    }
    Sys.sleep(3)
    list(driver = driver, omic = "proteomics", label = lane_id,
      source_dir = file.path(e2e_project_base_dir(root, "uxg"), "scripts", "proteomics"))
  }
  cache <- function() guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, "uxg"))

  first <- start(FALSE)
  e2e_with_failure_artifacts(first$driver, first$label, {
    cache()
    e2e_wait_for_selector(first$driver, "prot-import-process", timeout = 180000L)
    e2e_wait_for_idle(first$driver, timeout = 180000L)
    e2e_upload_lane_inputs(first$driver, lane)
    e2e_click_process_import(first$driver, "proteomics")
    e2e_wait_for_step_status(first$driver, "proteomics", "setup_import", "complete", timeout = 180000L)
    .uxd_design(first, lane)
    .uxg_design_page(first, "control, after the save")
    .uxr_qc_norm(first, lane_id)
  })
  e2e_stop_driver(first$driver)

  second <- start(TRUE)
  e2e_with_failure_artifacts(second$driver, second$label, {
    cache()
    .uxg_design_page(second, "before the session is loaded")
    .uxr_go_da(second)
    e2e_click_da_load_session(second$driver, "proteomics", timeout = 120000L)
    said <- ""
    for (attempt in 1:90) {
      said <- .uxr_said(second)
      if (grepl("Session loaded successfully|Error loading session", said)) break
      Sys.sleep(2)
    }
    e2e_wait_for_idle(second$driver, timeout = 240000L)
    Sys.sleep(3)
    expect_match(said, "Session loaded successfully", fixed = TRUE)
    shown <- .uxg_design_page(second, "after the session is loaded")
    expect_match(shown$table, "KO", fixed = TRUE)
    expect_match(shown$table, "WT", fixed = TRUE)
  })
}

test_that("UXG MaxQuant LFQ: the Design page lists the groups after Load Filtered Session", {
  .uxg_lane("prot_lfq")
})

test_that("UXG DIA: the Design page lists the groups after Load Filtered Session", {
  .uxg_lane("prot_dia")
})
