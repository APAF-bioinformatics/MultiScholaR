# The Differential abundance page in the running app: the lines under the number boxes, the run button off for a value
# the run cannot use, the link that skips the interactive volcano, the volcano's save menu inside its frame, and the
# RUV warning beside Run; in a phone-sized window the settings under that bar can be reached and read.
library(testthat)

test_that("the DA page's number boxes, skip link and volcano save menu work in the app at narrow and wide windows", {
  skip_if_no_e2e_browser()

  lane <- read_e2e_manifest()[["lipid_canonical"]]
  case_id <- "UX-DA-page"
  project_root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(project_root, recursive = TRUE, showWarnings = FALSE)
  e2e_lipidomics_project_paths(project_root, case_id)

  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  on.exit(e2e_stop_driver(driver), add = TRUE)

  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "tile-lipidomics", timeout = 60000L)
    e2e_select_omics(driver, "lipidomics", assert_digest = TRUE, timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, project_root, timeout = 60000L)
    e2e_wait_for_selector(driver, "lipid-tab-import", timeout = 60000L)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, "lipidomics")
    e2e_wait_for_step_status(driver, "lipidomics", "setup_import", "complete", timeout = 120000L)
    e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
    e2e_wait_for_step_status(driver, "lipidomics", "design_matrix", "complete", timeout = 180000L)
    e2e_run_lipid_qc_finalize(driver, timeout = 120000L)
    e2e_wait_for_step_status(driver, "lipidomics", "quality_control", "complete", timeout = 120000L)
    e2e_run_lipid_normalization_export(driver, timeout = 240000L)
    e2e_wait_for_step_status(driver, "lipidomics", "normalization", "complete", timeout = 240000L)
    e2e_run_lipid_da(driver, expected_assays = unlist(lane$assays), timeout = 240000L)
    e2e_wait_for_step_status(driver, "lipidomics", "differential_analysis", "complete", timeout = 240000L)

    id <- function(name) e2e_input_id("lipidomics", "da", name)
    wait <- function(script) e2e_wait_for_js(driver, script, timeout = 120000L)
    text <- function(name) sprintf("document.getElementById('%s').innerText", id(name))

    # The RUV warning and Run in one window at 1024x768. A run that raises the warning is not part of this lane, so the
    # page's own warning block, with a line for each assay, is put into its output.
    texts <- omicGuiRuvTexts("features")
    lines <- paste("Assay", unlist(lane$assays), "-", sprintf(texts[["association_detectable"]], "0.210", "0.089"))
    driver$get_chromote_session()$Emulation$setDeviceMetricsOverride(width = 1024L, height = 768L,
      deviceScaleFactor = 1, mobile = FALSE)
    Sys.sleep(1)
    driver$run_js(sprintf("window.scrollTo(0, 0); document.getElementById('%s').innerHTML = %s;",
      id("ruv_association_warning"), jsonlite::toJSON(as.character(omicDaRuvAssociationTags(lines)), auto_unbox = TRUE)))
    for (name in c("run_da_analysis", "ruv_association_warning")) {
      box <- as.numeric(unlist(driver$get_js(sprintf(paste("(function() { var r = document.getElementById('%s')",
        ".getBoundingClientRect(); return [r.top, r.left, r.bottom, r.right, r.height]; })()"), id(name)))))
      cat("UXDA", name, "at 1024x768:", box, "\n")
      expect_gt(box[[5L]], 0)
      expect_gte(box[[1L]], 0)
      expect_gte(box[[2L]], 0)
      expect_lte(box[[3L]], 768)
      expect_lte(box[[4L]], 1024)
    }

    # 400 x 800 with the same two lines: each setting is brought into view and nothing lies over it
    driver$get_chromote_session()$Emulation$setDeviceMetricsOverride(width = 400L, height = 800L,
      deviceScaleFactor = 1, mobile = FALSE)
    Sys.sleep(1)
    for (name in c("da_q_val_thresh", "treat_lfc_cutoff", "contrasts_display")) {
      seen <- as.numeric(unlist(driver$get_js(sprintf(paste("(function() { var e = document.getElementById('%s');",
        "e.scrollIntoView({block: 'center'}); var r = e.getBoundingClientRect(),",
        "top = document.elementFromPoint(r.left + r.width / 2, r.top + Math.min(r.height, 30) / 2);",
        "return [e === top || e.contains(top) ? 1 : 0, r.top, r.left, r.right, r.height]; })()"), id(name)))))
      cat("UXDA", name, "at 400x800:", seen, "\n")
      expect_identical(seen[[1L]], 1, info = name)
      expect_gte(seen[[3L]], 0)
      expect_lte(seen[[4L]], 400)
      expect_gt(seen[[5L]], 0)
    }

    # the line under a box, then the refusal
    wait(sprintf("%s.indexOf('Usual range 0.001 to 0.2.') >= 0", text("da_q_val_thresh_line")))
    driver$run_js(sprintf("var box = document.getElementById('%s'); box.value = ''; $(box).trigger('change');",
      id("treat_lfc_cutoff")))
    wait(sprintf("%s.indexOf('You entered: nothing.') >= 0", text("treat_lfc_cutoff_line")))
    wait(sprintf("document.getElementById('%s').disabled", id("run_da_analysis")))
    e2e_set_input(driver, id("treat_lfc_cutoff"), 0)
    wait(sprintf("!document.getElementById('%s').disabled", id("run_da_analysis")))

    # the skip link opens the results table and puts the focus there
    link <- "Array.from(document.querySelectorAll('a.omic-skip-volcano')).filter(function(a) { return a.closest('.tab-pane.active'); })[0]"
    driver$run_js(sprintf("%s.focus();", link))
    expect_gt(driver$get_js(sprintf("%s.getBoundingClientRect().left", link)), 0)
    driver$run_js(sprintf("%s.click();", link))
    wait(sprintf("document.activeElement.id === '%s'", id("da_results_table")))

    # the save menus of the interactive volcano, at each width (640 is 1280 at 200% zoom)
    driver$run_js(sprintf("var t = document.getElementById('%s'); $('a[href=\"#' + t.closest('.tab-pane').id + '\"]').closest('ul').find('a').first().tab('show');",
      id("da_results_table")))
    assay <- unlist(lane$assays)[[1L]]
    e2e_set_input(driver, id("volcano_assay"), assay)
    frame <- sprintf("document.querySelector('#%s iframe')", id("volcano_glimma"))
    wait(sprintf("!!(%s) && !!%s.contentDocument.querySelector('.dataDropdown')", frame, frame))
    for (width in c(1024L, 1280L, 1920L, 640L)) {
      driver$get_chromote_session()$Emulation$setDeviceMetricsOverride(width = width, height = 768L,
        deviceScaleFactor = 1, mobile = FALSE)
      Sys.sleep(2)
      driver$run_js(sprintf("%s.contentDocument.querySelector('button.saveSubset').click();", frame))
      Sys.sleep(1)
      sides <- driver$get_js(sprintf(paste("(function() { var doc = %s.contentDocument,",
        "r = doc.querySelector('.dataDropdown').getBoundingClientRect();",
        "return [r.left, r.right, r.width, doc.documentElement.clientWidth]; })()"), frame))
      sides <- as.numeric(unlist(sides))
      cat("UXDA menu at", width, ":", sides, "\n")
      expect_gt(sides[[3L]], 0)
      expect_gte(sides[[1L]], -1)
      expect_lte(sides[[2L]], sides[[4L]] + 1)
      driver$run_js(sprintf("%s.contentDocument.body.click();", frame))
    }
  })
})
