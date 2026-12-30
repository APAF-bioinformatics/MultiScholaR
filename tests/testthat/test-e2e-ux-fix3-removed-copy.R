library(testthat)

# Items 3 and layout: an analysed project whose comparisons are all removed on the Design page and saved. The earlier
# results stay, are said to be for the earlier list, and Copy to Publication Directory copies them or says what it did
# not copy: it never says "Copied" with files of the run missing. One route (MaxQuant LFQ).

test_that("E2E LFQ: every comparison removed after a run, then Copy: the earlier run is copied whole and said to be earlier", {
  skip_if_no_e2e_browser()
  for (call in parse(testthat::test_path("helper-e2e-ux-reopen.R"))) eval(call, environment())
  lane <- read_e2e_manifest()[["prot_lfq"]]
  case_id <- "E2E-REMOVED-COPY"
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- e2e_proteomics_project_paths(root, case_id)
  note <- function(what, value) message(sprintf("---- %s %s: %s", case_id, what, paste(value, collapse = " ")))
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  text_of <- function(id) as.character(driver$get_js(sprintf(
    "var e=document.getElementById(%s); e ? e.textContent.trim() : ''", jsonlite::toJSON(id, auto_unbox = TRUE))))
  design_id <- function(input) e2e_input_id("proteomics", "design", paste0("builder-", input))
  summary_id <- function(input) e2e_input_id("proteomics", "summary", input)
  watch <- function() driver$get_js(paste0("window.__seen=[]; if (!window.__watch) { window.__watch=new MutationObserver(",
    "function(){document.querySelectorAll('.shiny-notification, .modal-body').forEach(function(e){",
    "var t=e.textContent.trim(); if(t && window.__seen.indexOf(t)<0) window.__seen.push(t);});});",
    "window.__watch.observe(document.body,{childList:true,subtree:true,characterData:true}); } true"))
  seen <- function() paste(as.character(driver$get_js("window.__seen.join(' | ')")), collapse = " ")
  e2e_with_failure_artifacts(driver, case_id, {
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
    e2e_run_prot_protein_qc(driver, timeout = 120000L)
    e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
    e2e_run_prot_normalization_export(driver, timeout = 900000L)
    e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 900000L)
    e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
    e2e_click_da_run(driver, "proteomics")
    e2e_click_optional_input_id(driver, e2e_input_id("proteomics", "da", "acknowledge_qvalue_warning"), timeout = 240000L)
    e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 600000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
    results <- file.path(dirname(dirname(paths$source_dir)), "results", "proteomics", "da_proteins")
    made <- list.files(results, recursive = TRUE)
    note("result files of the run", made)
    expect_true(length(made) > 0L)

    e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
    e2e_set_input_and_idle(driver, design_id("main_tabs"), "Contrasts", timeout = 180000L)
    list_id <- jsonlite::toJSON(design_id("defined_contrasts_display"), auto_unbox = TRUE)
    for (i in 1:4) {
      driver$get_js(sprintf("var e=document.getElementById(%s); var b=e&&e.querySelector('button'); if(b) b.click(); true",
        list_id))
      e2e_wait_for_idle(driver, timeout = 180000L)
    }
    watch()
    e2e_click_input_id(driver, design_id("save_results"), timeout = 180000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
    driver$get_js(sprintf("var b=document.getElementById(%s); if (b) b.click(); true",
      jsonlite::toJSON(e2e_input_id("proteomics", "design", "confirm_design_resave"), auto_unbox = TRUE)))
    Sys.sleep(3)
    e2e_wait_for_idle(driver, timeout = 600000L)
    note("save said", seen())
    note("design page list", text_of(design_id("defined_contrasts_display")))

    e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
    e2e_wait_for_idle(driver, timeout = 600000L)
    status <- text_of(e2e_input_id("proteomics", "da", "da_status"))
    note("analysis status", status)
    expect_match(status, "these results are for the earlier list", fixed = TRUE)

    e2e_switch_workflow_tab(driver, "proteomics", "session_summary")
    e2e_wait_for_idle(driver, timeout = 600000L)
    earlier <- text_of(summary_id("comparisons_note"))
    note("summary page note", earlier)
    expect_match(earlier, "these results are for the earlier list", fixed = TRUE)
    watch()
    e2e_click_summary_action(driver, "proteomics", "copy_publication")
    e2e_wait_for_idle(driver, timeout = 600000L)
    deadline <- Sys.time() + 300
    while (!nzchar(text_of(summary_id("copy_status"))) && Sys.time() < deadline) {
      # a question asked on the way is printed and answered
      driver$get_js("var b=document.querySelector('.modal-footer .btn-primary'); if (b) b.click(); true")
      Sys.sleep(2)
    }
    e2e_wait_for_idle(driver, timeout = 600000L)
    said <- text_of(summary_id("copy_status"))
    note("copy status", said)
    note("copy notices and questions", seen())
    copied <- list.files(paths$results_summary_dir, recursive = TRUE)
    note("files in the publication folder", copied)
    table <- list.files(paths$results_summary_dir, "^contrasts_tbl[.]tab$", recursive = TRUE, full.names = TRUE)
    lines <- unlist(lapply(table, readLines, warn = FALSE))
    note("copied contrasts_tbl.tab", lines)
    expect_match(said, "Copied [0-9]+ files? to ")
    expect_no_match(said, "could not be copied", fixed = TRUE)
    expect_true(any(grepl("KO_vs_WT", lines, fixed = TRUE)), info = paste(lines, collapse = " ; "))
    # Copy writes the run's result tables as sheets of one workbook: the run's own table is compared with its sheet
    book <- list.files(paths$results_summary_dir, "^DA_results_proteomics[.]xlsx$", recursive = TRUE, full.names = TRUE)
    expect_length(book, 1L)
    index <- openxlsx::read.xlsx(book, sheet = "DA_Results_Index")
    expect_identical(index$Description, "proteins_groupKO-groupWT")
    run <- utils::read.delim(file.path(results, grep("_long_annot[.]tsv$", made, value = TRUE)), check.names = FALSE,
      quote = "\"", comment.char = "")
    sheet <- openxlsx::read.xlsx(book, sheet = index$Sheet[[1L]])
    id <- names(run)[[1L]]
    values <- intersect(c("log2FC", "raw_pvalue", "fdr_qvalue", "fdr_value_bh_adjustment"), names(run))
    note("compared columns", c(id, values, "rows", nrow(run), nrow(sheet)))
    expect_true("log2FC" %in% values && any(c("fdr_qvalue", "fdr_value_bh_adjustment") %in% values))
    expect_true(all(c(id, values) %in% names(sheet)), info = paste(names(sheet), collapse = ", "))
    expect_gt(nrow(run), 0L)
    expect_identical(nrow(sheet), nrow(run))
    run <- run[order(as.character(run[[id]]), method = "radix"), , drop = FALSE]
    sheet <- sheet[order(as.character(sheet[[id]]), method = "radix"), , drop = FALSE]
    expect_identical(as.character(sheet[[id]]), as.character(run[[id]]))
    for (column in values) {
      was <- as.numeric(run[[column]])
      now <- as.numeric(sheet[[column]])
      expect_identical(is.na(now), is.na(was), info = column)
      expect_lte(max(0, abs(now - was), na.rm = TRUE), 1e-8, label = paste("largest difference in", column))
    }
  })
})
