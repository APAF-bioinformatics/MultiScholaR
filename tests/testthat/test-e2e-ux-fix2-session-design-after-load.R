library(testthat)

# The real app, lipid and metabolite: an older `.rds` session loaded in the window that made another list of comparisons.
# The Design page lists the session's comparisons, a save there is no error, and after a new import the design saves.
# Made-up data only.

.after_load_journey <- function(omic) {
  skip_if_no_e2e_browser()
  lipid <- identical(omic, "lipidomics")
  lane <- read_e2e_manifest()[[if (lipid) "lipid_canonical" else "metab_gc"]]
  prefix <- if (lipid) "lipid" else "metab"
  input <- function(tab, id) e2e_input_id(omic, tab, id)
  builder <- function(id) input("design", paste0("builder-", id))
  label <- paste0("AFTERLOAD-", prefix)
  root <- file.path(tempdir(), paste0(label, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- (if (lipid) e2e_lipidomics_project_paths else e2e_metabolomics_project_paths)(root, label)
  driver <- e2e_new_app_driver(case_id = label, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  text_of <- function(id) as.character(driver$get_js(sprintf(
    "var e=document.getElementById(%s); e ? e.textContent.trim() : ''", jsonlite::toJSON(id, auto_unbox = TRUE))))
  said <- function() as.character(driver$get_js(paste0("Array.from(document.querySelectorAll(",
    "'.shiny-notification, .modal-body, .alert')).map(function(e){return e.innerText;}).join(' | ')")))
  listed <- function() {
    e2e_switch_workflow_tab(driver, omic, "design", timeout = 240000L)
    e2e_wait_for_idle(driver, timeout = 240000L)
    text_of(builder("defined_contrasts_display"))
  }
  saved_list <- function() gsub('"', "", readLines(file.path(paths$source_dir, "contrast_strings.tab"), warn = FALSE))
  press_save <- function() {
    driver$get_js("document.querySelectorAll('.shiny-notification-close').forEach(function(e){e.click();}); true")
    e2e_click_input_id(driver, builder("save_results"), timeout = 180000L)
    Sys.sleep(3)
    e2e_wait_for_idle(driver, timeout = 240000L)
    driver$get_js(sprintf("var b=document.getElementById(%s); if (b) b.click(); true",
      jsonlite::toJSON(input("design", "confirm_design_resave"), auto_unbox = TRUE)))
    Sys.sleep(5)
    e2e_wait_for_idle(driver, timeout = 240000L)
  }
  import <- function() {
    e2e_switch_workflow_tab(driver, omic, "import", timeout = 240000L)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, omic)
    e2e_answer_start_again(driver)
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 180000L)
  }
  e2e_with_failure_artifacts(driver, label, {
    e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
    e2e_select_omics(driver, omic, timeout = 60000L)
    e2e_complete_project_setup(driver, label, root, timeout = 60000L)
    e2e_wait_for_idle(driver, timeout = 240000L)
    import()
    (if (lipid) e2e_complete_lipid_design_from_manifest else e2e_complete_metab_design_from_manifest)(driver, lane,
      timeout = 180000L)
    e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
    (if (lipid) e2e_run_lipid_qc_finalize else e2e_run_metab_qc_finalize)(driver, timeout = 180000L)
    e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 180000L)
    (if (lipid) e2e_run_lipid_normalization_export else e2e_run_metab_normalization_export)(driver, timeout = 600000L)
    e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = 600000L)
    e2e_wait_for_idle(driver, timeout = 240000L)
    session_list <- saved_list()
    older <- file.path(root, "older.rds")
    expect_true(file.copy(file.path(paths$source_dir, paste0(prefix, "_filtered_session_data_latest.rds")), older))

    # another list: the other direction of the same comparison
    listed()
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = 180000L)
    driver$get_js(sprintf("var e=document.getElementById(%s); var b=e&&e.querySelector('button'); if(b) b.click(); true",
      jsonlite::toJSON(builder("defined_contrasts_display"), auto_unbox = TRUE)))
    e2e_wait_for_idle(driver, timeout = 180000L)
    parts <- rev(strsplit(lane$expected_contrasts[[1]], "_vs_", fixed = TRUE)[[1]])
    choices <- e2e_selectize_option_values(driver, builder("contrast_group1"), timeout = 180000L)
    for (i in 1:2) e2e_set_selectize_values(driver, builder(paste0("contrast_group", i)),
      e2e_match_available_values(parts[[i]], choices), timeout = 180000L, multiple = FALSE)
    e2e_click_input_id(driver, builder("add_contrast"), timeout = 180000L)
    e2e_wait_for_idle(driver, timeout = 180000L)
    press_save()
    changed_list <- saved_list()
    expect_false(identical(changed_list, session_list))
    changed_page <- listed()

    # the older file, in the same window
    e2e_switch_workflow_tab(driver, omic, "de", timeout = 240000L)
    e2e_upload_file(driver, input("da", "session_archive_standard"), older)
    until <- Sys.time() + 120
    while (!identical(driver$get_value(input = input("da", "session_archive_standard"))$name, "older.rds")) {
      if (Sys.time() > until) stop("Timed out waiting for the chosen session file to arrive", call. = FALSE)
      Sys.sleep(0.5)
    }
    e2e_click_testid(driver, paste0(prefix, "-da-load-session"), timeout = 240000L)
    until <- Sys.time() + 180
    heard <- ""
    while (!grepl("loaded[.]", heard) && Sys.time() < until) {
      Sys.sleep(2)
      for (button in c("confirm_load_session", "confirm_replace_session")) driver$get_js(sprintf(
        "var b=document.getElementById(%s); if (b) b.click(); true",
        jsonlite::toJSON(input("da", button), auto_unbox = TRUE)))
      heard <- said()
    }
    expect_match(heard, "loaded.", fixed = TRUE)
    e2e_wait_for_idle(driver, timeout = 240000L)
    expect_identical(saved_list(), session_list)
    page <- listed()
    cat("\n---- design page: after the change {", changed_page, "}; after the load {", page, "}\n")
    expect_false(identical(page, changed_page), info = page)

    # A save without imported data says that nothing was saved or changed and what to do, and is no error.
    # The project's files and results; the logs and the session's own working store are not the user's work.
    written <- function() {
      base <- e2e_project_base_dir(root, label)
      found <- list.files(base, recursive = TRUE)
      found <- found[!grepl("[.]log$|duckdb|(^|/)[.]", found)]
      tools::md5sum(file.path(base, found))
    }
    before <- written()
    # Save Design is off, and says why
    element <- function(id, what) driver$get_js(sprintf("var e = document.getElementById(%s); e ? e.%s : null",
      jsonlite::toJSON(id, auto_unbox = TRUE), what))
    why <- e2e_read_until(function() element(paste0(builder("save_results"), "_why"), "textContent"),
      "holds no imported")
    cat("\n---- Save Design after the load says: ", why, "\n")
    expect_match(why, "Save Design is off.", fixed = TRUE)
    expect_match(why, "holds no imported", fixed = TRUE)
    expect_true(element(builder("save_results"), "disabled"))
    expect_identical(written(), before)
    log <- as.character(as.data.frame(driver$get_logs())$message)
    expect_false(any(grepl("invalid hydration reference", log, fixed = TRUE)),
      info = paste(utils::tail(grep("rror", log, value = TRUE), 5), collapse = " || "))
    expect_identical(saved_list(), session_list)

    # After a new import the design saves.
    import()
    (if (lipid) e2e_complete_lipid_design_from_manifest else e2e_complete_metab_design_from_manifest)(driver, lane,
      timeout = 180000L)
    Sys.sleep(3)
    e2e_wait_for_idle(driver, timeout = 240000L)
    driver$get_js(sprintf("var b=document.getElementById(%s); if (b) b.click(); true",
      jsonlite::toJSON(input("design", "confirm_design_resave"), auto_unbox = TRUE)))
    Sys.sleep(5)
    e2e_wait_for_idle(driver, timeout = 240000L)
    e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
    cat("\n---- save after the new import said: ", said(), "\n")
    log <- as.character(as.data.frame(driver$get_logs())$message)
    expect_false(any(grepl("invalid hydration reference", log, fixed = TRUE)))
    expect_identical(sort(saved_list()), sort(session_list))
  })
}

test_that("lipid: after an older .rds load in the same window the Design page lists the session's comparisons", {
  .after_load_journey("lipidomics")
})

test_that("metab: after an older .rds load in the same window the Design page lists the session's comparisons", {
  .after_load_journey("metabolomics")
})
