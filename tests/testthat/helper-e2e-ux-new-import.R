# G1-41 in the real app: a finished project is opened again with "Use Existing Project" and a file is imported. Which files
# the import and the later steps replace is printed. Made-up data only.
.uxe_project_files <- function(app) {
  project <- dirname(dirname(app$source_dir))
  files <- list.files(project, recursive = TRUE)
  stats::setNames(unname(tools::md5sum(file.path(project, files))), files)
}

.uxe_report_files <- function(title, before, after) {
  both <- intersect(names(before), names(after))
  changed <- both[before[both] != after[both]]
  cat("\n---- ", title, ": replaced ", length(changed), ": ", paste(changed, collapse = " "),
    "\n---- ", title, ": removed: ", paste(setdiff(names(before), names(after)), collapse = " "),
    "\n---- ", title, ": new ", length(setdiff(names(after), names(before))), "\n", sep = "")
}

.uxe_watch_questions <- function(driver) driver$get_js(paste0(
  "window.__asked=[]; new MutationObserver(function(){document.querySelectorAll('.modal-body').forEach(function(e){",
  "var t=e.textContent.trim(); if (t && window.__asked.indexOf(t)<0) window.__asked.push(t);});})",
  ".observe(document.body,{childList:true,subtree:true}); true"))

.uxe_questions <- function(driver) as.character(driver$get_js("window.__asked.join(' | ')"))

.uxe_new_import_journey <- function(omic) {
  skip_if_no_e2e_browser()
  if (identical(omic, "transcriptomics")) skipWithoutTrxDeclReference()
  family <- .uxe_family(omic)
  label <- paste0("NEWIMP-", .uxe_prefix[[omic]])
  app <- .uxe_window(omic, label)
  earlier <- "This project already holds results"
  e2e_with_failure_artifacts(app$driver, paste0("newimport-", omic), {
    .uxe_watch_questions(app$driver)
    family$analyse(app)
    expect_false(grepl(earlier, .uxe_questions(app$driver), fixed = TRUE)) # a new project is not asked
  })
  e2e_stop_driver(app$driver)

  driver <- e2e_new_app_driver(case_id = paste0(label, "-2"), launch_surface = "run_app", timeout = 60000L,
    load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  # The window's own functions (`app$tab`, `app$cancel`) drive the second window from here on.
  app$driver <- driver
  assign("driver", driver, environment(app$tab))
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, timeout = 60000L)
  e2e_complete_project_setup(driver, label, app$root, timeout = 60000L)
  e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
  Sys.sleep(6)
  e2e_wait_for_idle(driver, timeout = 600000L)
  e2e_with_failure_artifacts(driver, paste0("newimport2-", omic), {
    opened <- .uxe_project_files(app)
    app$tab("import")
    .uxe_watch_questions(driver)
    press <- if (identical(omic, "transcriptomics")) {
      e2e_upload_file(driver, app$input("import", "assay1_file_std"), family$seed)
      e2e_wait_for_idle(driver, timeout = 300000L)
      function() e2e_click_testid(driver, "trx-import-process", timeout = 300000L)
    } else {
      lane_id <- c(proteomics = "prot_lfq", lipidomics = "lipid_canonical", metabolomics = "metab_gc")[[omic]]
      e2e_upload_lane_inputs(driver, read_e2e_manifest()[[lane_id]])
      function() e2e_click_process_import(driver, omic)
    }
    press()
    Sys.sleep(8)
    e2e_wait_for_idle(driver, timeout = 600000L)
    asked <- .uxe_questions(driver)
    cat("\n---- ", omic, " asked at the import: ", asked, "\n", sep = "")
    app$cancel()
    cancelled <- .uxe_project_files(app)
    .uxe_report_files(paste(omic, "after Cancel"), opened, cancelled)
    press()
    e2e_answer_start_again(driver)
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 300000L)
    imported <- .uxe_project_files(app)
    .uxe_report_files(paste(omic, "after the import"), cancelled, imported)
    family$analyse(app)
    .uxe_report_files(paste(omic, "after the later steps"), imported, .uxe_project_files(app))
    expect_match(asked, earlier, fixed = TRUE)
    expect_identical(cancelled, opened)
  })
}
