source(testthat::test_path("aud-lreport-body.R"), local = TRUE)
test_that("AUD DIA limpa: the shipped report template's text after a run without enrichment", {
  skip_if_no_e2e_browser()
  omic <- "proteomics"; label <- "AUDL-limpa"
  family <- .uxn_prot("prot_dia_limpa")
  root <- file.path(tempdir(), paste0("E2E-", label)); dir.create(root)
  paths <- family$paths(root, label)
  driver <- .uxn_start(omic, label, root)
  t <- .audl_tools(driver, omic)
  tryCatch(e2e_with_failure_artifacts(driver, label, {
    family$analyse(driver, family$seed, paths)
    report <- e2e_run_prot_summary_report
    environment(report) <- list2env(list(e2e_seed_report_template = function(...) invisible(NULL)), # the shipped template
      parent = environment(report))
    report(driver, lane = read_e2e_manifest()[["prot_dia_limpa"]], project_base_dir = e2e_project_base_dir(root, label),
      experiment_label = label, case_id = paste0(label, "-r"), description = "shipped template", timeout = 900000L)
    message("---- study_parameters.txt:\n", paste(readLines(file.path(paths$source_dir, "study_parameters.txt"),
      warn = FALSE), collapse = "\n"))
    text <- .audl_docx(root)
    message("---- report:\n", substr(text, 1L, 16000L))
    expect_match(text, "no enrichment run of that analysis is recorded", fixed = TRUE)
  }), finally = e2e_stop_driver(driver))
})
