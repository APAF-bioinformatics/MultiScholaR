library(testthat)
source(testthat::test_path("uxn-newdata-body.R"), local = TRUE)

# In the real app: a run whose correlation filter was skipped (the slider left at 0.3) is exported, then the filter is
# applied at 0 and exported again. Loading the first shows 0.5 on the slider and in its number box; loading the second
# shows 0.

uxt_journey <- function(family, tag) {
  skip_if_no_e2e_browser()
  omic <- family$omic
  root <- file.path(tempdir(), paste0("E2E-UXT-", tag, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  run <- function(label, code, reopen = FALSE) {
    driver <- .uxn_start(omic, label, root, reopen)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, label, code(driver))
  }
  slider <- e2e_input_id(omic, family$norm_tab_id, "min_pearson_correlation_threshold")
  to_filter <- function(driver) {
    e2e_switch_workflow_tab(driver, omic, family$norm_tab, timeout = 240000L)
    e2e_set_input_and_idle(driver, e2e_input_id(omic, family$norm_tab_id, "norm_qc_tabs"), "Correlation Filtering",
      timeout = 240000L)
    Sys.sleep(5)
    e2e_wait_for_idle(driver, timeout = 240000L)
  }
  shown <- function(driver) {
    to_filter(driver)
    unlist(jsonlite::fromJSON(driver$get_js(sprintf(paste0("(function(){var id=%s; return JSON.stringify({",
      "slider: $(document.getElementById(id)).data('ionRangeSlider').result.from, ",
      "box: parseFloat($('input.slider-number[data-slider=\"'+id+'\"]').val())});})()"),
      jsonlite::toJSON(slider, auto_unbox = TRUE)))))
  }
  # Run DA on the loaded session and save the record files afresh: do they say the filter was skipped or applied?
  record <- function(driver, paths, case) {
    prot <- identical(omic, "proteomics")
    e2e_switch_workflow_tab(driver, omic, family$da_tab, timeout = 240000L)
    e2e_click_da_run(driver, omic, timeout = 240000L)
    if (prot) e2e_click_optional_input_id(driver, e2e_input_id(omic, "da", "acknowledge_qvalue_warning"), timeout = 240000L)
    e2e_wait_for_step_status(driver, omic, if (prot) "differential_expression" else "differential_analysis", "complete",
      timeout = 600000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
    files <- file.path(paths$source_dir, c("analysis_record.json", "study_parameters.txt"))
    unlink(files)
    e2e_switch_workflow_tab(driver, omic, if (prot) "session_summary" else "summary", timeout = 240000L)
    e2e_set_input_and_idle(driver, e2e_input_id(omic, "summary", "experiment_label"), paste0("uxt-", case), timeout = 60000L)
    e2e_click_summary_action(driver, omic, "save_workflow_args")
    until <- Sys.time() + 600
    while (!all(file.exists(files)) && Sys.time() < until) Sys.sleep(1)
    e2e_wait_for_idle(driver, timeout = 600000L)
    expect_true(all(file.exists(files)))
    states <- reportStepFacts(paths$source_dir)$states
    state <- paste0(if (!prot) paste0(tag, "_"), "correlation_filtered")
    cat("\nRECORD |", tag, "|", case, "|", states, "\n")
    cat(paste("\nSTUDY |", tag, "|", case, "|", grep("correlation", readLines(files[[2L]]), ignore.case = TRUE, value = TRUE)),
      "\n")
    expect_gt(length(states), 0L)
    if (prot) expect_identical(reportFilterSkipped(paths$source_dir), case == "skipped") else
      expect_identical(state %in% states, case == "applied")
  }
  # the session file just written, with the pointer that names it, kept aside
  keep <- function(paths, label) {
    folder <- file.path(root, label)
    dir.create(folder)
    archives <- .uxn_archives(paths)
    archive <- archives[[which.max(as.numeric(file.mtime(archives)))]]
    stopifnot(all(file.copy(c(archive, file.path(paths$source_dir, "filtered_session_latest.json")), folder)))
    file.path(folder, basename(archive))
  }
  paths <- family$paths(root, "UXT-a")
  kept <- new.env()
  run("UXT-a", function(driver) {
    family$analyse(driver, family$seed, paths, ready = function(driver) {
      e2e_set_input_and_idle(driver, slider, 0.3, timeout = 240000L)
    })
    .uxn_export_again(driver, omic, paths, family$export)
    kept$skipped <- keep(paths, "skipped")
    to_filter(driver)
    e2e_set_input_and_idle(driver, slider, 0, timeout = 240000L)
    e2e_click_input_id(driver, e2e_input_id(omic, family$norm_tab_id, "apply_correlation_filter"), timeout = 240000L)
    Sys.sleep(5)
    e2e_wait_for_idle(driver, timeout = 600000L)
    .uxn_export_again(driver, omic, paths, family$export)
    kept$applied <- keep(paths, "applied")
  })
  seen <- list()
  for (case in c("skipped", "applied")) {
    archive <- kept[[case]]
    if (isTRUE(family$empty_project)) {
      second <- family$paths(root, paste0("UXT-", case))
      run(paste0("UXT-", case), function(driver) {
        dir.create(second$source_dir, recursive = TRUE, showWarnings = FALSE)
        stopifnot(all(file.copy(c(archive, file.path(dirname(archive), "filtered_session_latest.json")),
          second$source_dir)))
        guiEntryInstallUniprotCache(second)
        # "applied" was exported after the filter was applied again and before a new run: the results it holds are of the
        # earlier step, so its load, card, next line and step list must all say out of date; "skipped" holds current ones.
        if (identical(case, "applied")) {
          family$load(driver, archive, paste0("Its differential abundance results are out of date: ", omicDaOutdatedReason(),
            "[.] Next: press 'Run differential abundance' again[.]"))
          said <- driver$get_js(paste0("(function(){var p=document.querySelector('#proteomics_workflow-differential_expression-da_card'),",
            "seen=function(q){return Array.from(document.querySelectorAll(q)).find(function(x){return x.offsetParent!==null;});},",
            "n=seen('.omic-next'), f=seen('.omic-frame');",
            "return JSON.stringify({card: p ? p.innerText : '', next: n ? n.innerText : '',",
            "steps: f ? f.getAttribute('data-steps') : ''});})()"))
          cat("\nOUTDATED |", said, "\n")
          said <- jsonlite::fromJSON(said)
          expect_match(said$card, "Out of date", fixed = TRUE)
          expect_match(said[["next"]], "press Run differential abundance again", fixed = TRUE)
          steps <- jsonlite::fromJSON(said$steps)
          expect_identical(steps$word[steps$key == "differential_expression"], "Out of date")
        } else family$load(driver, archive)
        seen[[case]] <<- shown(driver)
        cat("\nTHRESHOLD |", tag, "|", case, "| slider:", seen[[case]][["slider"]], "| box:", seen[[case]][["box"]], "\n")
        record(driver, second, case)
      })
    } else {
      run("UXT-a", reopen = TRUE, function(driver) {
        family$load(driver, archive)
        seen[[case]] <<- shown(driver)
        cat("\nTHRESHOLD |", tag, "|", case, "| slider:", seen[[case]][["slider"]], "| box:", seen[[case]][["box"]], "\n")
        record(driver, paths, case)
      })
    }
  }
  expect_equal(seen$skipped, c(slider = 0.5, box = 0.5))
  expect_equal(seen$applied, c(slider = 0, box = 0))
}

for (tag in c("prot", "lipid", "metab")) {
  test_that(sprintf("E2E-UXT %s: a loaded session shows the threshold only when the filter was applied", tag), {
    withr::local_envvar(MULTISCHOLAR_E2E_RUV_PANEL = "1")
    family <- if (tag == "prot") .uxn_prot("prot_dia") else
      .uxn_wide(c(lipid = "lipidomics", metab = "metabolomics")[[tag]])
    family$norm_tab_id <- "norm"
    uxt_journey(family, tag)
  })
}
