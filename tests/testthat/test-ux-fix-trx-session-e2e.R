library(testthat)

# VAL-1254: the transcriptomics session in the real app. App one runs the journey to the end of normalisation, exports,
# runs the differential analysis and makes the report. It is closed. App two (a new R process) makes a new project,
# chooses the exported file, loads it, runs the differential analysis and makes the report. The result tables must be
# the same bytes; the page, the record and the report are read.

.trx_session_journey_helpers <- function() {
  helpers <- new.env(parent = environment())
  for (e in parse(testthat::test_path("test-e2e-trx-journey.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, helpers)
  }
  helpers
}

.trx_session_text <- function(driver, selector) {
  script <- sprintf("Array.from(document.querySelectorAll(%s)).map(function(e){return e.innerText;}).join('\\n')",
    jsonlite::toJSON(selector, auto_unbox = TRUE))
  as.character(driver$get_js(script))
}

.trx_session_wait_for <- function(ready, seconds, what) {
  until <- Sys.time() + seconds
  while (!ready()) {
    if (Sys.time() > until) stop("Timed out waiting for ", what, call. = FALSE)
    Sys.sleep(1)
  }
}

.trx_session_report_lines <- function(path, labels) {
  body <- officer::docx_summary(officer::read_docx(path))
  lines <- trimws(body$text[!is.na(body$text) & nzchar(trimws(body$text))])
  for (label in labels) lines <- gsub(label, "<project>", lines, fixed = TRUE)
  lines <- gsub("[0-9]{4}-[0-9]{2}-[0-9]{2}([ T][0-9:]+)?", "<date>", lines)
  lines <- gsub("[0-9]{1,2} [A-Z][a-z]+ [0-9]{4}", "<date>", lines)
  gsub("/[^ ]*/", "<dir>/", lines)
}

.trx_session_tables <- function(directory) {
  files <- list.files(directory, pattern = "[.](csv|tsv)$", recursive = TRUE)
  stats::setNames(tools::md5sum(file.path(directory, files)), files)
}

# `shipped`: the journey leaves the RUV choice as the app ships it; the other chooses all genes as controls with 2 factors.
.trx_session_journey <- function(shipped = FALSE) {
  skip_if_no_e2e_browser()
  skipWithoutTrxDeclReference()
  testthat::skip_if_not_installed("officer")
  # The RUV options panel on, as users see it.
  withr::local_envvar(MULTISCHOLAR_E2E_RUV_PANEL = "1")
  h <- .trx_session_journey_helpers()
  reference <- trxDeclReference("trx_edge_12")
  design <- utils::read.delim(file.path(reference$dir, "design_matrix.tab"), stringsAsFactors = FALSE)
  root <- file.path(tempdir(), paste0("E2E-VAL1254-", if (shipped) "shipped-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  timeout <- 300000L
  labels <- paste0("VAL1254-", if (shipped) "shipped-", c("first", "second"))
  names(labels) <- c("first", "second")
  paths <- lapply(labels, function(label) h$.e2e_trx_project_paths(root, label))
  reports <- list()

  start <- function(label) {
    driver <- e2e_new_app_driver(case_id = label, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    e2e_wait_for_selector(driver, "tile-transcriptomics", timeout = 60000L)
    e2e_select_omics(driver, "transcriptomics", timeout = 60000L)
    e2e_complete_project_setup(driver, label, root, timeout = 60000L)
    driver
  }
  finish <- function(driver, label, choose_test = FALSE) {
    e2e_switch_workflow_tab(driver, "transcriptomics", "de", timeout = timeout)
    if (choose_test) e2e_set_input_and_idle(driver, h$.e2e_trx("da", "da_test"), "limma_voom", timeout = timeout)
    e2e_click_testid(driver, "trx-da-run", timeout = timeout)
    e2e_wait_for_step_status(driver, "transcriptomics", "differential_analysis", "complete", timeout = timeout)
    report <- h$.e2e_trx_summary(driver, label, label, timeout, ruv = !shipped)
    e2e_assert_file_nonempty(report)
    cat("\n---- summary page,", label, "----\n", .trx_session_text(driver, ".shiny-text-output"), "\n")
    report
  }

  first <- start(labels[["first"]])
  on.exit(e2e_stop_driver(first), add = TRUE)
  e2e_with_failure_artifacts(first, labels[["first"]], {
    h$.e2e_trx_import(first, file.path(reference$dir, "counts.tsv"), timeout)
    e2e_wait_for_step_status(first, "transcriptomics", "setup_import", "complete", timeout = timeout)
    h$.e2e_trx_design(first, design, timeout)
    e2e_wait_for_step_status(first, "transcriptomics", "design_matrix", "complete", timeout = timeout)
    h$.e2e_trx_qc(first, timeout)
    e2e_wait_for_step_status(first, "transcriptomics", "quality_control", "complete", timeout = timeout)
    e2e_switch_workflow_tab(first, "transcriptomics", "norm", timeout = timeout)
    norm <- function(id) h$.e2e_trx("norm", id)
    if (!shipped) {
      e2e_choose_ruv_design(first, "transcriptomics", "groups_all_features", timeout = timeout)
      e2e_set_input_and_idle(first, norm("ruv_k_rule"), "user", timeout = timeout)
      e2e_set_input_and_idle(first, norm("ruv_k_user"), 2, timeout = timeout)
    }
    e2e_click_testid(first, "trx-norm-run", timeout = timeout)
    e2e_wait_for_step_status(first, "transcriptomics", "normalization", "complete", timeout = timeout)
    e2e_click_testid(first, "trx-norm-export-session", timeout = timeout)
    pointer <- file.path(paths$first$source_dir, "filtered_session_latest.json")
    .trx_session_wait_for(function() file.exists(pointer), 300, "the session file")
    e2e_wait_for_idle(first, timeout = timeout)
    cat("\n---- after export ----\n", .trx_session_text(first, ".shiny-notification"), "\n")
    seen_summary <- .trx_session_text(first, paste0("#", norm("ruv_design_summary")))
    seen_inputs <- lapply(c(ruv_design = "ruv_design", ruv_k_rule = "ruv_k_rule", ruv_k_user = "ruv_k_user"),
      function(id) first$get_value(input = norm(id)))
    reports$first <- finish(first, labels[["first"]], choose_test = TRUE)
    # Exported again after the differential analysis, so that the session holds it.
    e2e_switch_workflow_tab(first, "transcriptomics", "norm", timeout = timeout)
    e2e_click_testid(first, "trx-norm-export-session", timeout = timeout)
    .trx_session_wait_for(function() length(list.files(paths$first$source_dir, pattern = "[.]msdia[.]tar$")) == 2L, 300,
      "the second session file")
    e2e_wait_for_idle(first, timeout = timeout)
    e2e_assert_no_error_notifications(first)
  })
  e2e_stop_driver(first)

  archive <- list.files(paths$first$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)
  expect_length(archive, 2L)
  archive <- archive[[which.max(file.mtime(archive))]]
  cat("\nSession file bytes:", file.size(archive), "\n")

  second <- start(labels[["second"]])
  on.exit(e2e_stop_driver(second), add = TRUE)
  e2e_with_failure_artifacts(second, labels[["second"]], {
    e2e_switch_workflow_tab(second, "transcriptomics", "de", timeout = timeout)
    e2e_upload_file(second, h$.e2e_trx("da", "session_archive_standard"), archive)
    e2e_wait_for_idle(second, timeout = timeout)
    # Load takes the chosen file only once it has arrived.
    .trx_session_wait_for(function() identical(second$get_value(input = h$.e2e_trx("da", "session_archive_standard"))$name,
      basename(archive)), 120, "the chosen session file to arrive")
    e2e_click_testid(second, "trx-da-load-session", timeout = timeout)
    e2e_wait_for_idle(second, timeout = timeout)
    # Another project's saved data is asked about first.
    question <- e2e_read_until(function() .trx_session_text(second, ".modal-body"),
      function(x) any(grepl(labels[["first"]], x, fixed = TRUE)))
    expect_match(question, sprintf("records the project name '%s'", labels[["first"]]), fixed = TRUE)
    e2e_click_input_id(second, h$.e2e_trx("da", "confirm_load_session"), timeout = timeout)
    e2e_wait_for_step_status(second, "transcriptomics", "normalization", "complete", timeout = timeout)
    e2e_wait_for_idle(second, timeout = timeout)
    notes <- e2e_read_until(function() .trx_session_text(second, ".shiny-notification"),
      function(x) any(grepl("loaded. Next: press 'Run Differential Expression'", x)))
    cat("\n---- after load ----\n", notes, "\n")
    expect_match(notes, "loaded. Next: press 'Run Differential Expression'")
    expect_match(notes, sprintf("Session of project '%s', saved ", labels[["first"]]), fixed = TRUE)
    cat("\n---- differential tab ----\n", .trx_session_text(second, ".tab-pane.active"), "\n")
    e2e_switch_workflow_tab(second, "transcriptomics", "norm", timeout = timeout)
    e2e_wait_for_idle(second, timeout = timeout)
    panel <- .trx_session_text(second, ".tab-pane.active")
    cat("\n---- normalisation tab ----\n", panel, "\n")
    # The options of the run and the test of the saved analysis are back on the page, after the tabs have settled.
    Sys.sleep(5)
    e2e_wait_for_idle(second, timeout = timeout)
    value <- function(step, id) second$get_value(input = h$.e2e_trx(step, id))
    restored <- e2e_read_until(function() list(ruv_design = value("norm", "ruv_design"),
      ruv_k_rule = value("norm", "ruv_k_rule"), ruv_k_user = value("norm", "ruv_k_user"), da_test = value("da", "da_test")),
      function(x) identical(x[names(seen_inputs)], seen_inputs) && identical(x$da_test, "limma_voom"))
    cat("\n---- restored inputs ----\n", paste(names(restored), restored, sep = " = "), "\n")
    expect_identical(restored[names(seen_inputs)], seen_inputs)
    if (!shipped) {
      expect_identical(restored$ruv_design, "groups_all_features")
      expect_identical(restored$ruv_k_rule, "user")
      expect_equal(as.numeric(restored$ruv_k_user), 2)
    }
    expect_identical(restored$da_test, "limma_voom")
    # What the run did is on the loaded tab as the exporting window showed it.
    expect_identical(e2e_read_until(function() .trx_session_text(second, paste0("#", h$.e2e_trx("norm", "ruv_design_summary"))),
      function(x) identical(x, seen_summary)), seen_summary)
    expect_match(notes, "limma-voom")
    reports$second <- finish(second, labels[["second"]])
    e2e_assert_no_error_notifications(second)
    # Compared before the second load below, which moves these files out of the project.
    loaded <- list(
      integration = unname(tools::md5sum(file.path(paths$second$integration_dir, "transcriptomics_normalized_data.tsv"))),
      record = jsonlite::read_json(file.path(paths$second$source_dir, "analysis_record.json"), simplifyVector = FALSE),
      tables = .trx_session_tables(paths$second$da_output_dir),
      summary = lapply(c(QC_figures = "QC_figures", Publication_tables = "Publication_tables"),
        function(name) sort(list.files(file.path(paths$second$results_summary_dir, name), recursive = TRUE))))
    # Load again over the finished analysis: asked first; the window stays alive and the step can be run again.
    e2e_switch_workflow_tab(second, "transcriptomics", "de", timeout = timeout)
    e2e_click_testid(second, "trx-da-load-session", timeout = timeout)
    e2e_wait_for_idle(second, timeout = timeout)
    question <- e2e_read_until(function() .trx_session_text(second, ".modal-dialog"),
      function(x) any(grepl("Replace this project's files?", x, fixed = TRUE)))
    cat("\n---- question ----\n", question, "\n")
    expect_match(question, "Replace this project's files?", fixed = TRUE)
    e2e_click_input_id(second, h$.e2e_trx("da", "confirm_replace_session"), timeout = timeout)
    e2e_wait_for_step_status(second, "transcriptomics", "differential_analysis", "pending", timeout = timeout)
    e2e_wait_for_idle(second, timeout = timeout)
    again <- e2e_read_until(function() .trx_session_text(second, ".shiny-notification"),
      function(x) any(grepl("when you press 'Save Workflow Arguments'", x, fixed = TRUE)))
    cat("\n---- loaded again ----\n", again, "\n")
    expect_match(again, "Session Summary tab writes them when you press 'Save Workflow Arguments'", fixed = TRUE)
    e2e_click_testid(second, "trx-da-run", timeout = timeout)
    e2e_wait_for_step_status(second, "transcriptomics", "differential_analysis", "complete", timeout = timeout)
    e2e_assert_no_error_notifications(second)
  })

  tables <- list(first = .trx_session_tables(paths$first$da_output_dir), second = loaded$tables)
  expect_true(length(tables$first) > 0L)
  expect_identical(unname(tables$second), unname(tables$first))
  expect_identical(names(tables$second), names(tables$first))
  expect_identical(loaded$integration,
    unname(tools::md5sum(file.path(paths$first$integration_dir, "transcriptomics_normalized_data.tsv"))))

  records <- list(first = jsonlite::read_json(file.path(paths$first$source_dir, "analysis_record.json"),
    simplifyVector = FALSE), second = loaded$record)
  operations <- lapply(records, function(record) vapply(record$steps, function(step) step$operation, ""))
  expect_identical(operations$second, operations$first)
  expect_true(all(c("trx_expression_filter", "trx_qc_finalize", if (!shipped) "trx_ruvs") %in% operations$second))
  expect_identical(records$second$design$rows, records$first$design$rows)

  text <- lapply(reports, .trx_session_report_lines, labels = unname(labels))
  cat("\n---- report lines only in the first ----\n", setdiff(text$first, text$second), sep = "\n")
  cat("\n---- report lines only in the loaded ----\n", setdiff(text$second, text$first), sep = "\n")
  expect_identical(text$second, text$first)

  for (name in c("QC_figures", "Publication_tables")) {
    expect_identical(loaded$summary[[name]], sort(list.files(file.path(paths$first$results_summary_dir, name),
      recursive = TRUE)), info = name)
  }
}

test_that("E2E-VAL1254 transcriptomics: export, close, load into a new project, run: same tables, told in the report", {
  .trx_session_journey()
})

test_that("E2E-VAL1254 transcriptomics with the shipped RUV choice: export, close, load into a new project, run", {
  .trx_session_journey(shipped = TRUE)
})
