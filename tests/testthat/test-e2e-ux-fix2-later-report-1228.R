library(testthat)

# The app: after the comparisons are changed on the Design page, the analysis page says so and Copy writes the run's
# comparisons; a Copy stopped by older files is reached again from Generate Report. DIA with limpa: the Accession
# Cleanup record and the correlation filter's figure reach the files. RUV: skipped with the page's own control.

source(testthat::test_path("uxn-newdata-body.R"), local = TRUE)

test_that("E2E lipidomics: pages and Copy describe the run after the comparisons are changed", {
  skip_if_no_e2e_browser()
  omic <- "lipidomics"
  timeout <- 300000L
  family <- .uxn_wide(omic)
  label <- "UXL-lipid"
  root <- file.path(tempdir(), paste0("E2E-", label, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- family$paths(root, label)
  builder <- function(x) e2e_input_id(omic, "design", paste0("builder-", x))
  driver <- .uxn_start(omic, label, root)
  text_of <- function(selector) as.character(driver$get_js(sprintf(
    "Array.from(document.querySelectorAll(%s)).map(function(e){return e.closest('details:not([open])') || e.querySelector('details:not([open])') ? e.textContent : e.innerText;}).join('\\n')",
    jsonlite::toJSON(selector, auto_unbox = TRUE))))
  page <- function(x) text_of(sprintf("[id='%s']", e2e_input_id(omic, "da", x)))
  click_id <- function(part) {
    driver$get_js(sprintf("var b=document.querySelector('[id$=%s]'); if (b) b.click(); true", part))
    Sys.sleep(3)
    e2e_wait_for_idle(driver, timeout = 600000L)
    Sys.sleep(2)
  }
  press <- function(testid) {
    e2e_click_testid(driver, testid, timeout = timeout)
    e2e_wait_for_idle(driver, timeout = 600000L)
    Sys.sleep(2)
  }
  copied_contrasts <- function() {
    found <- list.files(paths$results_summary_dir, "^contrasts_tbl[.]tab$", recursive = TRUE, full.names = TRUE)
    expect_length(found, 1L)
    readLines(found)
  }
  tryCatch(e2e_with_failure_artifacts(driver, label, {
    family$analyse(driver, family$seed, paths)
    run <- readLines(file.path(paths$source_dir, "contrast_strings.tab"), warn = FALSE)
    e2e_switch_workflow_tab(driver, omic, "summary", timeout = timeout)
    press("lipid-summary-copy-publication")
    before <- copied_contrasts()
    message("---- copy of the run:\n", paste(before, collapse = "\n"))

    e2e_switch_workflow_tab(driver, omic, "design", timeout = timeout)
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = timeout)
    pair <- regmatches(run[[1L]], gregexpr("group[A-Za-z0-9.]+", run[[1L]]))[[1L]]
    pair <- utils::tail(sub("^group", "", pair), 2L)
    for (i in 1:6) {
      driver$get_js(sprintf("var e=document.getElementById(%s); var b=e&&e.querySelector('button'); if(b) b.click(); true",
        jsonlite::toJSON(builder("defined_contrasts_display"), auto_unbox = TRUE)))
      e2e_wait_for_idle(driver, timeout = timeout)
    }
    choices <- e2e_selectize_option_values(driver, builder("contrast_group1"), timeout = timeout)
    for (i in 1:2) e2e_set_selectize_values(driver, builder(paste0("contrast_group", i)),
      e2e_match_available_values(rev(pair)[[i]], choices), timeout = timeout, multiple = FALSE)
    e2e_click_input_id(driver, builder("add_contrast"), timeout = timeout)
    e2e_wait_for_idle(driver, timeout = timeout)
    e2e_click_input_id(driver, builder("save_results"), timeout = timeout)
    e2e_wait_for_idle(driver, timeout = 600000L)
    e2e_click_optional_input_id(driver, e2e_input_id(omic, "design", "confirm_design_resave"), timeout = 30000L)
    e2e_wait_for_idle(driver, timeout = 600000L)

    e2e_switch_workflow_tab(driver, omic, "de", timeout = timeout)
    Sys.sleep(3)
    message("---- contrasts box:\n", page("contrasts_display"), "\n---- status:\n", page("da_status"))
    expect_match(page("contrasts_display"), "For the next run:", fixed = TRUE)
    expect_match(page("da_status"), "Analysis Complete", fixed = TRUE)
    expect_match(page("da_status"), "comparisons were changed after this run", fixed = TRUE)

    e2e_switch_workflow_tab(driver, omic, "summary", timeout = timeout)
    press("lipid-summary-copy-publication")
    message("---- copy status:\n", text_of("[id$='copy_status']"))
    # the run's comparisons; after a design change the table is written from the run, without the design's extra column
    pairs <- function(lines) vapply(strsplit(lines, "\t"), function(x) paste(x[1:2], collapse = "\t"), "")
    expect_identical(pairs(copied_contrasts()), pairs(before))

    e2e_switch_workflow_tab(driver, omic, "de", timeout = timeout)
    e2e_click_testid(driver, "lipid-da-run", timeout = timeout)
    Sys.sleep(3)
    e2e_wait_for_step_status(driver, omic, "differential_analysis", "complete", timeout = 600000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
    # the step was already "complete" before this press, so the new run's end is what takes the heading away
    end <- Sys.time() + 180
    while (grepl("For the next run:", page("contrasts_display"), fixed = TRUE) && Sys.time() < end) Sys.sleep(5)
    message("---- after the new run:\n", page("contrasts_display"), "\n", page("da_status"), "\n",
      paste(readLines(file.path(paths$source_dir, "contrast_strings.tab"), warn = FALSE), collapse = " "))
    expect_false(grepl("For the next run:", page("contrasts_display"), fixed = TRUE))
    expect_false(grepl("comparisons were changed", page("da_status"), fixed = TRUE))

    e2e_switch_workflow_tab(driver, omic, "summary", timeout = timeout)
    press("lipid-summary-copy-publication")
    expect_match(text_of(".modal-content"), "Move these files and copy", fixed = TRUE)
    click_id("set_aside_cancel")
    .uxn_watch(driver)
    press("lipid-summary-generate-report")
    asked <- text_of(".modal-content")
    message("---- Generate Report after the stopped copy:\n",
      paste(unlist(driver$get_js("window.__seen")), collapse = " | "), "\n", asked)
    expect_match(asked, "Move these files and copy", fixed = TRUE)
    click_id("set_aside_unmade")
    status <- text_of("[id$='copy_status']")
    message("---- copy status after the move:\n", status)
    expect_false(grepl("Error:", status, fixed = TRUE))
    expect_false(identical(copied_contrasts(), before))
  }), finally = e2e_stop_driver(driver))
})

test_that("E2E DIA limpa: the cleanup record, the correlation figure and the report", {
  skip_if_no_e2e_browser()
  case_id <- "UXL-limpa"
  lane <- read_e2e_manifest()[["prot_dia_limpa"]]
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- e2e_proteomics_project_paths(root, case_id)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  tryCatch(e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(driver, lane)
    e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
    e2e_complete_prot_design_from_manifest(driver, lane, timeout = 180000L)
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 180000L)
    e2e_run_prot_dia_limpa_qc(driver, timeout = 240000L)
    e2e_run_prot_dia_limpa_normalization_export(driver, timeout = 600000L)
    e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 600000L)
    e2e_run_prot_da(driver, timeout = 600000L)
    e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 600000L)
    e2e_run_prot_summary_report(driver, lane = lane,
      project_base_dir = e2e_project_base_dir(root, case_id), experiment_label = case_id, case_id = paste0(case_id, "-r"),
      description = "cleanup record and correlation figure", timeout = 600000L)

    parameters <- readLines(file.path(paths$source_dir, "study_parameters.txt"), warn = FALSE)
    cleanup <- grep("Full UniProt Metadata", parameters, value = TRUE, fixed = TRUE)
    message("---- ", paste(cleanup, collapse = " | "))
    expect_length(cleanup, 1L)
    expect_match(cleanup, "TRUE|FALSE")
    expect_true(file.exists(file.path(paths$source_dir, "accession_cleanup_results.RDS")))
    figures <- list.files(paths$results_summary_dir, "_filtered_combined_plots[.]png$", recursive = TRUE)
    message("---- copied: ", paste(figures, collapse = " | "))
    expect_true("12_samplecorr_filtered_combined_plots.png" %in% basename(figures))
    # the report as the run left it in the results folder (this lane renders a stub template, so its text is not the
    # package's: the enrichment sentence is checked on rendered package templates in the report tests)
    written <- list.files(paths$results_summary_dir, pattern = "^DIANN_limpa_report_proteomics_.*[.]docx$",
      recursive = TRUE, full.names = TRUE)
    expect_gt(length(written), 0L)
  }), finally = e2e_stop_driver(driver))
})

test_that("E2E lipidomics: Copy and Generate Report ask first before a differential analysis", {
  skip_if_no_e2e_browser()
  omic <- "lipidomics"
  family <- .uxn_wide(omic)
  label <- "UXL-noda"
  root <- file.path(tempdir(), paste0("E2E-", label, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- family$paths(root, label)
  driver <- .uxn_start(omic, label, root)
  text_of <- function(selector) as.character(driver$get_js(sprintf(
    "Array.from(document.querySelectorAll(%s)).map(function(e){return e.closest('details:not([open])') || e.querySelector('details:not([open])') ? e.textContent : e.innerText;}).join('\\n')",
    jsonlite::toJSON(selector, auto_unbox = TRUE))))
  settle <- function() {
    Sys.sleep(3)
    e2e_wait_for_idle(driver, timeout = 600000L)
    Sys.sleep(2)
  }
  click <- function(testid) {
    e2e_click_testid(driver, testid, timeout = 300000L)
    settle()
  }
  answer <- function(part, times = 1L) {
    for (i in seq_len(times)) driver$get_js(sprintf("var b=document.querySelector('[id$=%s]'); if (b) b.click(); true", part))
    settle()
  }
  tryCatch(e2e_with_failure_artifacts(driver, label, {
    # the project up to the normalised table, without the differential analysis
    stop_before_da <- family$analyse
    environment(stop_before_da) <- list2env(list(e2e_click_da_run = function(...) NULL,
      e2e_wait_for_step_status = function(driver, omic, step, ...) if (step != "differential_analysis")
        e2e_wait_for_step_status(driver, omic, step, ...)), parent = environment(family$analyse))
    stop_before_da(driver, family$seed, paths)
    e2e_switch_workflow_tab(driver, omic, "summary", timeout = 300000L)
    # an empty experiment label: said under the field, nothing done
    label_box <- e2e_input_id(omic, "summary", "experiment_label")
    e2e_set_input_and_idle(driver, label_box, "", timeout = 60000L)
    # a page that greys the buttons without a label says so itself: there is no press to answer then
    off <- isTRUE(driver$get_js(sprintf("!!document.querySelector(%s).disabled",
      jsonlite::toJSON(e2e_selector("lipid-summary-save-args"), auto_unbox = TRUE))))
    presses <- if (off) list() else list(c("lipid-summary-save-args", "saved"), c("lipid-summary-copy-publication", "copied"))
    for (press in presses) {
      click(press[[1L]])
      said <- text_of("[id$='experiment_label_missing']")
      message("---- empty label: ", said)
      expect_match(said, paste0("Enter an experiment label first. Nothing was ", press[[2L]], "."), fixed = TRUE)
    }
    e2e_set_input_and_idle(driver, label_box, label, timeout = 60000L)
    expect_identical(trimws(text_of("[id$='experiment_label_missing']")), "")
    click("lipid-summary-copy-publication")
    asked <- text_of(".modal-content")
    message("---- Copy asked:\n", asked)
    expect_match(asked, "so the copied results will have no differential results", fixed = TRUE)
    # Escape means Cancel
    driver$get_js("document.dispatchEvent(new KeyboardEvent('keydown', {key: 'Escape', bubbles: true})); true")
    settle()
    expect_identical(trimws(text_of(".modal-content")), "")
    expect_identical(trimws(text_of("[id$='copy_status']")), "")
    click("lipid-summary-copy-publication")
    answer("without_da_go", 2L)
    status <- text_of("[id$='copy_status']")
    message("---- copy status:\n", status)
    expect_match(status, "No differential analysis has been run", fixed = TRUE)
    expect_identical(trimws(text_of(".modal-content")), "")
    click("lipid-summary-generate-report")
    asked <- text_of(".modal-content")
    message("---- Report asked:\n", asked)
    expect_match(asked, "so the report will have no differential results", fixed = TRUE)
    .uxn_watch(driver)
    answer("without_da_go")
    said <- paste(unlist(driver$get_js("window.__seen")), collapse = " | ")
    message("---- said: ", said)
    expect_match(said, "made without differential results", fixed = TRUE)
  }), finally = e2e_stop_driver(driver))
})
