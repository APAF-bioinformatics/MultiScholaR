source(testthat::test_path("aud-lreport-body.R"), local = TRUE)
for (omic in names(.audl_prefix)) local({
  omic <- omic
  test_that(paste("AUD", omic, "without comparisons: Copy and Generate Report after the question"), {
    skip_if_no_e2e_browser()
    label <- paste0("AUDL-nc-", .audl_prefix[[omic]])
    family <- .audl_family(omic)
    root <- file.path(tempdir(), paste0("E2E-", label)); dir.create(root)
    paths <- family$paths(root, label)
    driver <- .uxn_start(omic, label, root)
    t <- .audl_tools(driver, omic)
    builder <- function(x) e2e_input_id(omic, "design", paste0("builder-", x))
    tryCatch(e2e_with_failure_artifacts(driver, label, {
      analyse <- family$analyse
      environment(analyse) <- list2env(list(e2e_click_da_run = function(...) NULL,
        e2e_click_testid = function(driver, testid, ...) if (testid != "trx-da-run") e2e_click_testid(driver, testid, ...),
        e2e_wait_for_step_status = function(driver, omic, step, ...) if (step != "differential_analysis")
          e2e_wait_for_step_status(driver, omic, step, ...)), parent = environment(family$analyse))
      analyse(driver, family$seed, paths)
      e2e_switch_workflow_tab(driver, omic, "design", timeout = 300000L)
      e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = 300000L)
      for (i in 1:6) {
        driver$get_js(sprintf("var e=document.getElementById(%s); var b=e&&e.querySelector('button'); if(b) b.click(); true",
          jsonlite::toJSON(builder("defined_contrasts_display"), auto_unbox = TRUE)))
        e2e_wait_for_idle(driver, timeout = 300000L)
      }
      e2e_click_input_id(driver, builder("save_results"), timeout = 300000L)
      e2e_wait_for_idle(driver, timeout = 600000L)
      e2e_click_optional_input_id(driver, e2e_input_id(omic, "design", "confirm_design_resave"), timeout = 30000L)
      t$settle()
      message("---- ", omic, " contrast_strings.tab left: ", file.exists(file.path(paths$source_dir, "contrast_strings.tab")))
      e2e_switch_workflow_tab(driver, omic, "summary", timeout = 300000L)
      t$press("copy-publication")
      message("---- asked:\n", t$text_of(".modal-content"))
      expect_length(list.files(paths$results_summary_dir, recursive = TRUE), 0L)
      t$answer("without_da_go")
      status <- t$text_of("[id$='copy_status']")
      message("---- copy status:\n", status, "\n---- copied contrasts:\n", paste(.audl_contrasts(paths), collapse = "\n"))
      expect_false(grepl("Error|incomplete", status))
      .uxn_watch(driver)
      t$press("generate-report")
      t$answer("without_da_go")
      message("---- said: ", paste(unlist(driver$get_js("window.__seen")), collapse = " | "))
      text <- .audl_docx(root)
      expect_false(is.na(text))
      message("---- report:\n", substr(text, 1L, 9000L))
      expect_false(grepl("Pathway Enrichment", text, fixed = TRUE))
    }), finally = e2e_stop_driver(driver))
  })
})
