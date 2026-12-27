library(testthat)

# In the running app: an emptied replicate number box is refused by Assign and by Technical Replicates, "Set sample
# type" with no sample picked says to pick samples first, and the saved design is unchanged by the three presses.

.uxn_lane <- function(lane_id, omic) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  root <- file.path(tempdir(), paste0("uxs-", lane_id, "-", Sys.getpid()))
  dir.create(root)
  prot <- identical(omic, "proteomics")
  driver <- e2e_new_app_driver(case_id = paste0("UXS-", lane_id), launch_surface = "run_app", timeout = 90000L,
    load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  id <- function(input) e2e_input_id(omic, "design", paste0("builder-", input))
  idle <- function() e2e_wait_for_idle(driver, timeout = 120000L)
  set <- function(input, value) e2e_set_input_and_idle(driver, id(input), value, timeout = 90000L)
  click <- function(input) {
    e2e_click_input_id(driver, id(input), timeout = 90000L)
    idle()
  }
  pick <- function(input, value, multiple = TRUE) e2e_set_selectize_values(driver, id(input), value, timeout = 60000L,
    multiple = multiple)
  # as a user's pick: no wait for the server
  now <- function(input, values) driver$run_js(sprintf("document.getElementById('%s').selectize.setValue(%s);",
    id(input), jsonlite::toJSON(values)))
  forget <- function() driver$run_js(
    "document.querySelectorAll('.shiny-notification').forEach(function(e){e.remove();});")
  said <- function() paste(unlist(driver$get_js(
    "Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' | ')")),
    collapse = "")
  # the notice of this press, waited for (it can arrive after the page is idle)
  await <- function(sentence, limit = 30) {
    end <- Sys.time() + limit
    repeat {
      text <- said()
      if (grepl(sentence, text, fixed = TRUE) || Sys.time() > end) return(text)
      Sys.sleep(0.2)
    }
  }
  source_dir <- file.path(e2e_project_base_dir(root, "uxs"), "scripts", omic)
  e2e_with_failure_artifacts(driver, lane_id, {
    e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
    e2e_select_omics(driver, omic, assert_digest = TRUE, timeout = 60000L)
    e2e_complete_project_setup(driver, "uxs", root, timeout = 60000L)
    Sys.sleep(3)
    if (prot) {
      guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, "uxs"))
      e2e_wait_for_selector(driver, "prot-import-process", timeout = 180000L)
      idle()
    }
    if (identical(omic, "transcriptomics")) {
      e2e_upload_file(driver, e2e_input_id(omic, "import", "assay1_file_std"), e2e_lane_seed_path(lane))
      idle()
      e2e_click_testid(driver, "trx-import-process", timeout = 120000L)
    } else {
      e2e_upload_lane_inputs(driver, lane)
      e2e_click_process_import(driver, omic)
    }
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 180000L)
    design <- e2e_read_lane_design(lane)
    name_column <- intersect(c("sample", "Run"), names(design))[[1L]]
    e2e_switch_workflow_tab(driver, omic, if (prot) "design_matrix" else "design", timeout = 120000L)
    e2e_wait_for_input_id(driver, id("set_sample_role"), timeout = 120000L)
    idle()
    groups <- unique(design$group)[1:2]
    set("main_tabs", "Factors")
    for (group in groups) {
      set("new_factor", group)
      click("add_factor")
    }
    set("main_tabs", "Assign Metadata")
    runs <- e2e_selectize_option_values(driver, id("selected_runs"), timeout = 60000L)
    of_group <- lapply(stats::setNames(groups, groups),
      function(group) e2e_match_available_values(design[[name_column]][design$group == group], runs))
    assign <- function(sample, group, replicate = NULL) {
      pick("selected_runs", sample)
      e2e_wait_for_input_id(driver, id("replicate_start"), timeout = 60000L)
      pick("factor1_select", group, multiple = FALSE)
      if (!is.null(replicate)) set("replicate_start", replicate)
      click("assign_metadata")
    }
    for (group in groups) assign(of_group[[group]], group)
    set("main_tabs", "Contrasts")
    pick("contrast_group1", groups[[1L]], multiple = FALSE)
    pick("contrast_group2", groups[[2L]], multiple = FALSE)
    click("add_contrast")

    set("main_tabs", "Assign Metadata")
    click("save_results")
    idle()
    e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
    written <- function() utils::read.delim(file.path(source_dir, "design_matrix.tab"))
    before <- written()
    expect_false(anyNA(before$replicates))
    empty <- function(input) {
      driver$run_js(sprintf("$('#%s').val('').trigger('change');", id(input)))
      Sys.sleep(1)
      idle()
    }
    press <- function(input, sentence) {
      forget()
      click(input)
      text <- await(sentence)
      held <- grepl(sentence, text, fixed = TRUE)
      if (!held) cat("UXN", lane_id, input, "said:", gsub("[[:space:]]+", " ", text), "\n")
      expect_true(held, info = paste(lane_id, input))
    }
    set("main_tabs", "Assign Metadata")
    pick("selected_runs", of_group[[1L]])
    e2e_wait_for_input_id(driver, id("replicate_start"), timeout = 60000L)
    pick("factor1_select", groups[[1L]], multiple = FALSE)
    empty("replicate_start")
    press("assign_metadata", "Starting replicate number must be a whole number of 1 or more, so nothing was assigned.")
    press("set_sample_role", "Pick one or more samples first")
    set("main_tabs", "Technical Replicates")
    pick("tech_rep_samples", of_group[[1L]][1:2])
    driver$run_js(sprintf("$('input[name=\\'%s\\'][value=\\'manual\\']').prop('checked', true).trigger('change');",
      id("tech_rep_assignment_mode")))
    idle()
    empty("manual_replicate_number")
    press("assign_tech_reps", "Replicate number must be a whole number of 1 or more, so nothing was changed.")
    forget()
    click("save_results")
    idle()
    Sys.sleep(3)
    idle()
    expect_identical(written(), before)
    cat("UXN", lane_id, "saved design unchanged, rows", nrow(before), "\n")
  })
}

test_that("UXN DIA: unusable replicate numbers and an empty sample pick are refused", {
  .uxn_lane("prot_dia", "proteomics")
})

test_that("UXN lipidomics: unusable replicate numbers and an empty sample pick are refused", {
  .uxn_lane("lipid_canonical", "lipidomics")
})

test_that("UXN transcriptomics: unusable replicate numbers and an empty sample pick are refused", {
  .uxn_lane("trx_screen", "transcriptomics")
})
