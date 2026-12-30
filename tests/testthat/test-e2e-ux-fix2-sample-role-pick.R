library(testthat)

# In the running app: two samples are picked for "Set sample type" right after an Assign. Both are set, and the saved
# design holds them. The order is first forced (the second sample is picked at the moment the browser applies the
# Assign's refresh, so the server cannot have seen it) and then left to random timing.

.uxs_lane <- function(lane_id, omic, tries = 30L) {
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
  # the types the design holds, read from the design table (every row on one page)
  types <- function() {
    table <- sprintf("$('#%s table.dataTable').last().DataTable()", e2e_input_id(omic, "design", "builder-data_table"))
    driver$run_js(paste0(table, ".page.len(100).draw();"))
    Sys.sleep(0.5)
    idle()
    rows <- driver$get_js(paste0("(function(){var t = ", table, "; var h = t.columns().header().toArray().map(function(x){",
      "return x.innerText.trim();}); return t.rows().data().toArray().map(function(x){return [x[h.indexOf('Sample')], ",
      "x[h.indexOf('Sample type')]];});})()"))
    stats::setNames(vapply(rows, function(row) as.character(row[[2L]] %||% NA), character(1)),
      vapply(rows, function(row) as.character(row[[1L]]), character(1)))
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
    two <- c(of_group[[1L]][[1L]], of_group[[2L]][[1L]])
    third <- of_group[[1L]][[2L]]
    set_two <- function(role, label) {
      click("set_sample_role")
      sentence <- sprintf("\"%s\" set for 2 samples", label)
      text <- await(sentence)
      stored <- types()[two]
      held <- grepl(sentence, text, fixed = TRUE) && all(vapply(two, grepl, logical(1), x = text, fixed = TRUE)) &&
        identical(unname(stored), rep(role, 2L))
      if (!held) cat("UXS", lane_id, "said:", gsub("[[:space:]]+", " ", text), "| held:", paste(two, stored, sep = "="), "\n")
      held
    }
    # forced
    e2e_set_input_and_idle(driver, id("sample_role_type"), "pooled", timeout = 90000L)
    pick("selected_runs", third)
    e2e_wait_for_input_id(driver, id("replicate_start"), timeout = 60000L)
    pick("factor1_select", groups[[1L]], multiple = FALSE)
    set("replicate_start", 40L)
    pick("sample_role_runs", two[[1L]])
    driver$run_js(sprintf("$(document.getElementById('%s')).one('shiny:updateinput', function(){
      this.selectize.setValue(%s); });", id("sample_role_runs"), jsonlite::toJSON(two)))
    forget()
    click("assign_metadata")
    Sys.sleep(1)
    idle()
    forget()
    forced <- set_two("pooled", "Pooled")
    cat("UXS", lane_id, "forced: both set:", forced, "\n")
    expect_true(forced)

    # random timing
    set.seed(1227)
    right <- 0L
    for (try in seq_len(tries)) {
      role <- if (try %% 2L) "qc" else "pooled"
      set("sample_role_type", role)
      pick("selected_runs", third)
      e2e_wait_for_input_id(driver, id("replicate_start"), timeout = 60000L)
      pick("factor1_select", groups[[1L]], multiple = FALSE)
      set("replicate_start", 40L + try)
      now("sample_role_runs", two[1L])
      forget()
      e2e_click_input_id(driver, id("assign_metadata"), timeout = 90000L)
      Sys.sleep(stats::runif(1L, 0, 0.6))
      now("sample_role_runs", two)
      Sys.sleep(stats::runif(1L, 0, 0.4))
      idle()
      forget()
      right <- right + set_two(role, if (role == "qc") "QC" else "Pooled")
    }
    cat("UXS", lane_id, "random timing: both set in", right, "of", tries, "tries\n")
    expect_identical(right, tries)

    click("save_results")
    idle()
    e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
    written <- utils::read.delim(file.path(source_dir, "design_matrix.tab"))
    types <- stats::setNames(as.character(written$sample_role), as.character(written$Run))
    cat("UXS", lane_id, "saved sample types:", paste(names(types), types, sep = "=", collapse = " "), "\n")
    expect_identical(unname(types[two]), rep(if (tries %% 2L) "qc" else "pooled", 2L))
  })
}

test_that("UXS DIA: both picked samples get the sample type, and the saved design holds it", {
  .uxs_lane("prot_dia", "proteomics")
})

test_that("UXS lipidomics: both picked samples get the sample type, and the saved design holds it", {
  .uxs_lane("lipid_canonical", "lipidomics")
})

test_that("UXS transcriptomics: both picked samples get the sample type, and the saved design holds it", {
  .uxs_lane("trx_screen", "transcriptomics")
})
