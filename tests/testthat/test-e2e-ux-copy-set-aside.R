library(testthat)

# The app, in every omic: analyse, save another list of comparisons, analyse, Copy. Copy refuses the older results files,
# lists them and offers one button; the button moves exactly those files into a new folder of the project's scripts
# folder and then copies.

source(testthat::test_path("uxn-newdata-body.R"), local = TRUE)

# Press Copy, expect the refusal with its list, press the button, expect the move and the copy.
.uxca_move <- function(driver, label, source_dir, press_copy, timeout = 600000L) {
  text_of <- function(selector) as.character(driver$get_js(sprintf(
    "Array.from(document.querySelectorAll(%s)).map(function(e){return e.innerText;}).join('\\n')",
    jsonlite::toJSON(selector, auto_unbox = TRUE))))
  .uxn_watch(driver)
  press_copy()
  e2e_wait_for_idle(driver, timeout = timeout)
  Sys.sleep(2)
  asked <- text_of(".modal-content")
  message(sprintf("---- %s dialog:\n%s", label, asked))
  listed <- strsplit(text_of(".modal-body pre"), "\n", fixed = TRUE)[[1L]]
  listed <- listed[nzchar(listed)]
  expect_match(asked, "Move these files and copy", fixed = TRUE)
  expect_true(length(listed) > 0L && all(file.exists(listed)))
  expect_match(text_of("[id$='copy_status']"), "Error: The results folder", fixed = TRUE)
  contents <- unname(tools::md5sum(listed))
  driver$get_js("var b=document.querySelector('[id$=set_aside_unmade]'); if (b) b.click(); true")
  Sys.sleep(3)
  e2e_wait_for_idle(driver, timeout = timeout)
  Sys.sleep(2)
  said <- paste(unlist(driver$get_js("window.__seen")), collapse = " | ")
  status <- text_of("[id$='copy_status']")
  message(sprintf("---- %s said: %s\n---- %s copy status: %s", label, said, label, status))
  folder <- list.files(source_dir, "^set_aside_before_copy_", full.names = TRUE)
  expect_length(folder, 1L)
  expect_false(any(file.exists(listed)))
  moved <- list.files(folder, recursive = TRUE, full.names = TRUE)
  moved <- moved[basename(moved) != "moved_files.txt"]
  expect_identical(sort(unname(tools::md5sum(moved))), sort(contents))
  expect_identical(readLines(file.path(folder, "moved_files.txt")), listed)
  expect_match(said, sprintf("Moved %d file", length(listed)), fixed = TRUE)
  expect_false(grepl("Error:", status, fixed = TRUE), info = status)
  expect_match(status, "[[:alpha:]]")
}

.uxca_omics <- function(omic, family, tag, prefix) {
  skip_if_no_e2e_browser()
  timeout <- 300000L
  label <- paste0("UXCA-", tag)
  root <- file.path(tempdir(), paste0("E2E-", label, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- family$paths(root, label)
  builder <- function(x) e2e_input_id(omic, "design", paste0("builder-", x))
  run_da <- function(driver) {
    e2e_switch_workflow_tab(driver, omic, "de", timeout = timeout)
    e2e_click_testid(driver, paste0(prefix, "-da-run"), timeout = timeout)
    Sys.sleep(3)
    e2e_wait_for_step_status(driver, omic, "differential_analysis", "complete", timeout = 600000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
  }
  driver <- .uxn_start(omic, label, root)
  tryCatch(e2e_with_failure_artifacts(driver, label, {
    family$analyse(driver, family$seed, paths)
    listed <- readLines(file.path(paths$source_dir, "contrast_strings.tab"), warn = FALSE)
    e2e_switch_workflow_tab(driver, omic, "design", timeout = timeout)
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = timeout)
    pair <- regmatches(listed[[1L]], gregexpr("group[A-Za-z0-9.]+", listed[[1L]]))[[1L]]
    pair <- utils::tail(sub("^group", "", pair), 2L)
    for (i in 1:6) {
      driver$get_js(sprintf("var e=document.getElementById(%s); var b=e&&e.querySelector('button'); if(b) b.click(); true",
        jsonlite::toJSON(builder("defined_contrasts_display"), auto_unbox = TRUE)))
      e2e_wait_for_idle(driver, timeout = timeout)
    }
    # the other direction of the first comparison
    choices <- e2e_selectize_option_values(driver, builder("contrast_group1"), timeout = timeout)
    for (i in 1:2) e2e_set_selectize_values(driver, builder(paste0("contrast_group", i)),
      e2e_match_available_values(rev(pair)[[i]], choices), timeout = timeout, multiple = FALSE)
    e2e_click_input_id(driver, builder("add_contrast"), timeout = timeout)
    e2e_wait_for_idle(driver, timeout = timeout)
    e2e_click_input_id(driver, builder("save_results"), timeout = timeout)
    e2e_wait_for_idle(driver, timeout = 600000L)
    e2e_click_optional_input_id(driver, e2e_input_id(omic, "design", "confirm_design_resave"), timeout = 30000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
    run_da(driver)
    e2e_switch_workflow_tab(driver, omic, "summary", timeout = timeout)
    .uxca_move(driver, label, paths$source_dir,
      function() e2e_click_testid(driver, paste0(prefix, "-summary-copy-publication"), timeout = timeout))
  }), finally = e2e_stop_driver(driver))
}

test_that("E2E lipidomics: older results files are moved aside from the dialog, then copied", {
  .uxca_omics("lipidomics", .uxn_wide("lipidomics"), "lipid", "lipid")
})
test_that("E2E metabolomics: older results files are moved aside from the dialog, then copied", {
  .uxca_omics("metabolomics", .uxn_wide("metabolomics"), "metab", "metab")
})
test_that("E2E transcriptomics: older results files are moved aside from the dialog, then copied", {
  .uxca_omics("transcriptomics", .uxn_rna(), "rna", "trx")
})

test_that("E2E proteomics: older results files are moved aside from the dialog, then copied", {
  skip_if_no_e2e_browser()
  case_id <- "UXCA-prot"
  lane <- read_e2e_manifest()[["prot_dia"]]
  design_id <- function(input) e2e_input_id("proteomics", "design", paste0("builder-", input))
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- e2e_proteomics_project_paths(root, case_id)
  run_da <- function(driver) {
    e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
    e2e_click_da_run(driver, "proteomics")
    e2e_click_optional_input_id(driver, e2e_input_id("proteomics", "da", "acknowledge_qvalue_warning"), timeout = 240000L)
    e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 600000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
  }
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  tryCatch(e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
    .uxr_design(driver, lane, "KO_vs_WT")
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 180000L)
    e2e_run_prot_dia_qc(driver, timeout = 180000L)
    e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
    e2e_run_prot_normalization_export(driver, timeout = 900000L)
    e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 900000L)
    run_da(driver)
    e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
    e2e_set_input_and_idle(driver, design_id("main_tabs"), "Contrasts", timeout = 180000L)
    for (i in 1:4) {
      driver$get_js(sprintf("var e=document.getElementById(%s); var b=e&&e.querySelector('button'); if(b) b.click(); true",
        jsonlite::toJSON(design_id("defined_contrasts_display"), auto_unbox = TRUE)))
      e2e_wait_for_idle(driver, timeout = 180000L)
    }
    .uxr_add(driver, "WT_vs_KO")
    e2e_click_input_id(driver, design_id("save_results"), timeout = 180000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
    driver$get_js(sprintf("var b=document.getElementById(%s); if (b) b.click(); true",
      jsonlite::toJSON(e2e_input_id("proteomics", "design", "confirm_design_resave"), auto_unbox = TRUE)))
    Sys.sleep(3)
    e2e_wait_for_idle(driver, timeout = 600000L)
    run_da(driver)
    e2e_switch_workflow_tab(driver, "proteomics", "session_summary")
    .uxca_move(driver, case_id, paths$source_dir,
      function() e2e_click_summary_action(driver, "proteomics", "copy_publication"))
  }), finally = e2e_stop_driver(driver))
})
