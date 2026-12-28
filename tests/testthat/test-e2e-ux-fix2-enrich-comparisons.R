# Proteomics in the real app: a comparison the model cannot test, and one saved after the differential analysis, are
# named on the Enrichment page, which runs on the comparisons the analysis tested. The enrichment terms are the app's
# test-mode stand-ins: no web service is asked.
library(testthat)

test_that("E2E proteomics: enrichment runs on the tested comparisons and names the ones left out", {
  skip_if_no_e2e_browser()
  case_id <- "UX-enrich-comparisons"
  lane <- read_e2e_manifest()[["prot_dia"]]
  design <- e2e_read_lane_design(lane)
  builder <- function(input) e2e_input_id("proteomics", "design", paste0("builder-", input))
  enrich <- function(input) e2e_input_id("proteomics", "enrich", input)
  # HT takes one sample of each group and is alone in batch 2, so HT against WT cannot be told from the batch.
  taken <- c(utils::tail(design$sample[design$group == "WT"], 1L), utils::tail(design$sample[design$group == "KO"], 1L))
  design$group[design$sample %in% taken] <- "HT"
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- e2e_proteomics_project_paths(root, case_id)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  step <- function(tab, what, timeout = 600000L) {
    e2e_wait_for_step_status(driver, "proteomics", what, "complete", timeout = timeout)
    e2e_wait_for_idle(driver, timeout = timeout)
  }
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(driver, lane)
    # The press is lost when it arrives while the uploads are still being taken in.
    e2e_wait_for_idle(driver, timeout = 180000L)
    Sys.sleep(3)
    e2e_wait_for_idle(driver, timeout = 180000L)
    e2e_click_process_import(driver, "proteomics")
    step("setup_import", "setup_import", 180000L)
    # before any differential analysis the download of all comparisons holds the summary that says what is missing
    # the page is opened first: a hidden page's download link has no address yet
    e2e_switch_workflow_tab(driver, "proteomics", "enrichment_analysis")
    e2e_wait_for_idle(driver, timeout = 180000L)
    Sys.sleep(3)
    early <- driver$get_download(enrich("download_all_comparisons"))
    expect_identical(zip::zip_list(early)$filename, "enrichment_analysis_summary.txt")
    out <- tempfile("early-zip-")
    zip::unzip(early, exdir = out)
    said <- paste(readLines(file.path(out, "enrichment_analysis_summary.txt")), collapse = "\n")
    message("---- summary before any analysis:\n", said)
    expect_match(said, "There is no differential analysis to test yet", fixed = TRUE)
    e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
    e2e_wait_for_selector(driver, "prot-tab-design", timeout = 180000L)
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Factors", timeout = 180000L)
    for (group in unique(design$group)) {
      e2e_set_input_and_idle(driver, builder("new_factor"), group, timeout = 180000L)
      e2e_click_input_id(driver, builder("add_factor"), timeout = 180000L)
    }
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = 180000L)
    runs <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = 180000L)
    select <- function(samples) e2e_set_selectize_values(driver, builder("selected_runs"),
      e2e_match_available_values(samples, runs), timeout = 180000L)
    for (group in unique(design$group)) {
      select(design$sample[design$group == group])
      e2e_wait_for_input_id(driver, builder("replicate_start"), timeout = 180000L)
      e2e_set_selectize_values(driver, builder("factor1_select"), group, timeout = 180000L, multiple = FALSE)
      e2e_click_input_id(driver, builder("assign_metadata"), timeout = 180000L)
    }
    for (batch in c("1", "2")) {
      select(design$sample[(design$group == "HT") == (batch == "2")])
      e2e_set_input_and_idle(driver, builder("batch_value"), batch, timeout = 180000L)
      e2e_click_input_id(driver, builder("assign_batch"), timeout = 180000L)
      e2e_wait_for_idle(driver, timeout = 180000L)
    }
    .uxr_add(driver, c("KO_vs_WT", "HT_vs_WT"))
    e2e_set_input_and_idle(driver, builder("formula_string"), "~ 0 + group + batch", timeout = 180000L)
    e2e_click_input_id(driver, builder("save_results"), timeout = 180000L)
    step("design", "design_matrix", 180000L)
    e2e_run_prot_dia_qc(driver, timeout = 180000L)
    step("qc", "quality_control", 180000L)
    e2e_run_prot_normalization_export(driver, timeout = 900000L)
    step("norm", "normalization", 900000L)
    e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
    e2e_click_da_run(driver, "proteomics")
    e2e_click_optional_input_id(driver, e2e_input_id("proteomics", "da", "acknowledge_qvalue_warning"), timeout = 240000L)
    step("da", "differential_expression")

    # a third comparison saved after the analysis
    e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = 180000L)
    .uxr_add(driver, "WT_vs_KO")
    e2e_click_input_id(driver, builder("save_results"), timeout = 180000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
    driver$get_js(sprintf("var b=document.getElementById(%s); if (b) b.click(); true",
      jsonlite::toJSON(e2e_input_id("proteomics", "design", "confirm_design_resave"), auto_unbox = TRUE)))
    Sys.sleep(3)
    e2e_wait_for_idle(driver, timeout = 600000L)

    e2e_switch_workflow_tab(driver, "proteomics", "enrichment_analysis")
    e2e_wait_for_idle(driver, timeout = 600000L)
    status <- function() paste(driver$get_value(output = enrich("enrichment_status")), collapse = "\n")
    before <- status()
    message("---- status before Run:\n", before)
    expect_match(before, "Not included: HT_vs_WT. The model cannot test it: ", fixed = TRUE)
    expect_match(before, "Not included: WT_vs_KO. It has not been analysed yet", fixed = TRUE)
    e2e_click_input_id(driver, enrich("run_enrichment_analysis"), timeout = 180000L)
    until <- Sys.time() + 300
    while (!grepl("Not included", after <- status()) || identical(after, before)) {
      if (Sys.time() > until) break
      Sys.sleep(3)
    }
    e2e_wait_for_idle(driver, timeout = 600000L)
    message("---- status after Run:\n", status())
    zip_path <- driver$get_download(enrich("download_all_comparisons"))
    names_in <- zip::zip_list(zip_path)$filename
    message("---- zip:\n", paste(names_in, collapse = "\n"))
    expect_true(any(startsWith(names_in, "KO_vs_WT/") & grepl("[.]tsv$", names_in)))
    expect_false(any(startsWith(names_in, "HT_vs_WT/") | startsWith(names_in, "WT_vs_KO/")))
  })
})
