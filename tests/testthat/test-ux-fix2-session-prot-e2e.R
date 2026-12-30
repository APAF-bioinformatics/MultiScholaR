library(testthat)

# VAL-1254, the app: a proteomics project that has exported its session, normalised again, run the differential analysis
# three times and written its summary is closed and opened again. 'Load Filtered Session' loads its own session (asking
# first where files differ), and the differential analysis gives the same tables as the one run before normalising again.

.uxp_da_tables <- function(paths) {
  directory <- file.path(dirname(paths$results_summary_dir), "..", "results", "proteomics", "da_proteins")
  files <- list.files(normalizePath(directory), pattern = "[.](tsv|csv)$", recursive = TRUE)
  stats::setNames(unname(tools::md5sum(file.path(directory, files))), files)
}

.uxp_wait_note <- function(driver, text, timeout = 240000L) {
  e2e_wait_for_js(driver, sprintf(
    "Array.from(document.querySelectorAll('.shiny-notification')).some(function(n){return (n.textContent||'').indexOf(%s)!==-1;})",
    jsonlite::toJSON(text, auto_unbox = TRUE)), timeout = timeout)
}

# `shipped`: the journey leaves the RUV choice as the app ships it (the others choose it).
.uxp_journey <- function(lane_id, shipped = FALSE) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  case_id <- paste0("E2E-V1254-", lane_id, if (shipped) "-shipped")
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- e2e_proteomics_project_paths(root, case_id)
  base <- e2e_project_base_dir(root, case_id)
  limpa <- identical(lane_id, "prot_dia_limpa")
  # DIA with limpa runs RUV (factors as covariates, all proteins as controls); the other routes run none.
  ruv_design <- if (shipped) NULL else if (limpa) "groups_all_features" else "none"
  norm <- function(input) e2e_input_id("proteomics", "norm", input)
  da <- function(input) e2e_input_id("proteomics", "da", input)
  start <- function(reopen = FALSE) {
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    if (reopen) e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    driver
  }
  normalise_again <- function(driver) {
    e2e_switch_workflow_tab(driver, "proteomics", "normalization")
    e2e_choose_ruv_design(driver, "proteomics", ruv_design, timeout = 240000L)
    e2e_set_input_and_idle(driver, norm("norm_qc_tabs"), "Normalisation", timeout = 240000L)
    e2e_note_notices(driver)
    e2e_click_testid(driver, "prot-norm-run", timeout = 240000L)
    e2e_wait_for_noted(driver, .E2E_PROT_NORMALISED)
    e2e_wait_for_idle(driver, timeout = 240000L)
    e2e_set_input_and_idle(driver, norm("norm_qc_tabs"), "Correlation Filtering", timeout = 240000L)
    if (limpa) {
      e2e_click_input_id(driver, norm("apply_correlation_filter"), timeout = 240000L)
      e2e_wait_for_noted(driver, "Correlation filtering completed")
      e2e_wait_for_idle(driver, timeout = 240000L)
      e2e_note_notices(driver)
      e2e_click_input_id(driver, norm("apply_ruv_covariates"), timeout = 240000L)
      e2e_wait_for_noted(driver, "RUV-III.*Ready for differential (abundance|expression)")
    } else {
      e2e_click_input_id(driver, norm("skip_correlation_filter"), timeout = 240000L)
      e2e_wait_for_noted(driver, .E2E_PROT_FILTER_SKIPPED)
    }
    e2e_wait_for_idle(driver, timeout = 240000L)
  }
  run_da <- function(driver) {
    e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
    e2e_click_da_run(driver, "proteomics")
    e2e_click_optional_input_id(driver, da("acknowledge_qvalue_warning"), timeout = 240000L)
    e2e_wait_for_idle(driver, timeout = 240000L)
  }

  first <- start()
  tables <- tryCatch(e2e_with_failure_artifacts(first, case_id, {
    e2e_assert_project_dirs_exist(paths)
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(first, lane)
    if (limpa) e2e_set_input_and_idle(first, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(first, "proteomics")
    e2e_wait_for_step_status(first, "proteomics", "setup_import", "complete", timeout = 120000L)
    e2e_complete_prot_design_from_manifest(first, lane, timeout = 120000L)
    e2e_wait_for_step_status(first, "proteomics", "design_matrix", "complete", timeout = 120000L)
    if (limpa) {
      e2e_run_prot_dia_limpa_qc(first, timeout = 180000L)
      e2e_wait_for_r6_state(first, "proteomics", "peptide_count_filtered", timeout = 60000L)
      e2e_run_prot_dia_limpa_normalization_export(first, timeout = 900000L, ruv_design = ruv_design)
    } else {
      if (identical(lane_id, "prot_dia")) e2e_run_prot_dia_qc(first, timeout = 180000L) else
        e2e_run_prot_protein_qc(first, timeout = 120000L)
      e2e_wait_for_step_status(first, "proteomics", "quality_control", "complete", timeout = 180000L)
      e2e_run_prot_normalization_export(first, timeout = 900000L, ruv_design = ruv_design)
    }
    e2e_wait_for_step_status(first, "proteomics", "normalization", "complete", timeout = 900000L)
    e2e_run_prot_da(first, timeout = 240000L)
    e2e_wait_for_step_status(first, "proteomics", "differential_expression", "complete", timeout = 240000L)
    tables <- .uxp_da_tables(paths)
    normalise_again(first)
    run_da(first)
    run_da(first)
    e2e_run_prot_summary_report(first, lane = lane, project_base_dir = base, experiment_label = case_id,
      case_id = paste0(case_id, "-report"), description = "VAL-1254 session journey", timeout = 240000L)
    # a copy and a report made after the newest session only add to it
    for (action in c("copy_publication", "generate_report")) e2e_click_summary_action(first, "proteomics", action)
    e2e_wait_for_idle(first, timeout = 600000L)
    # loading a session leaves no report link and no copy status of before the load
    shown <- function() first$get_js(sprintf(paste("var a=document.getElementById(%s), s=document.getElementById(%s);",
      "({link: !!(a && a.offsetParent), status: s ? s.textContent.trim() : ''})"),
      jsonlite::toJSON(e2e_input_id("proteomics", "summary", "download_report"), auto_unbox = TRUE),
      jsonlite::toJSON(e2e_input_id("proteomics", "summary", "copy_status"), auto_unbox = TRUE)))
    expect_true(shown()$link)
    expect_true(nzchar(shown()$status))
    e2e_switch_workflow_tab(first, "proteomics", "differential_expression")
    e2e_click_da_load_session(first, "proteomics")
    until <- Sys.time() + 240
    loaded <- FALSE
    while (!loaded && Sys.time() < until) {
      Sys.sleep(3)
      for (button in c("confirm_load_session", "confirm_replace_session")) first$get_js(sprintf(
        "var b=document.getElementById(%s); if (b) b.click(); true", jsonlite::toJSON(da(button), auto_unbox = TRUE)))
      loaded <- isTRUE(first$get_js(paste("Array.from(document.querySelectorAll('.shiny-notification')).some(",
        "function(n){return /Next: (press 'Run differential abundance'|open 'Summary and report')/.test(n.textContent||'');})")))
    }
    expect_true(loaded)
    e2e_wait_for_idle(first, timeout = 600000L)
    e2e_switch_workflow_tab(first, "proteomics", "session_summary")
    e2e_wait_for_idle(first, timeout = 600000L)
    left <- shown()
    ready <- first$get_js(sprintf("String(window.Shiny.shinyapp.$values[%s])",
      jsonlite::toJSON(e2e_input_id("proteomics", "summary", "report_ready"), auto_unbox = TRUE)))
    message(sprintf("%s after the load: link=%s ready=%s status=[%s]", case_id, left$link, ready, left$status))
    expect_false(left$link, info = ready)
    expect_identical(left$status, "")
    tables
  }), finally = e2e_stop_driver(first))
  expect_gt(length(tables), 0L)

  second <- start(reopen = TRUE)
  on.exit(e2e_stop_driver(second), add = TRUE)
  e2e_with_failure_artifacts(second, paste0(case_id, "-reopened"), {
    e2e_switch_workflow_tab(second, "proteomics", "differential_expression")
    e2e_wait_for_selector(second, "prot-tab-da", timeout = 240000L)
    e2e_click_da_load_session(second, "proteomics")
    # until the load has finished, or a question stands
    state <- function() as.character(second$get_js(paste(
      "Array.from(document.querySelectorAll('.modal-body,.shiny-notification')).map(function(e){return e.innerText;})",
      ".join(' | ')")))
    until <- Sys.time() + 600
    question <- state()
    while (!grepl("Next: (press 'Run differential abundance'|open 'Summary and report')|Load it\\?|Load error", question) && Sys.time() < until) {
      Sys.sleep(2)
      question <- state()
    }
    cat("\n---- ", lane_id, " after Load ----\n", question, "\n")
    if (grepl("Load it?", question, fixed = TRUE)) cat("\n", substr(grep("The session load asks first",
      as.character(unlist(second$get_logs()$message)), value = TRUE), 1L, 2000L), sep = "\n")
    # its own newest session: no question about files, nothing moved. DIA with limpa asks: its two RUV tables are not
    # in the session file. Nothing is said to come from a later analysis.
    ruv_tables <- file.path(paths$results_dir, "protein_qc",
      # A declared rule gives the number of factors, so there is no search table (ruv_covariates_optimization.tsv).
      c("ruv_adjusted_protein_matrix.tsv", "ruv_covariates_design.tsv"))
    if (limpa) {
      expect_true(all(file.exists(ruv_tables)))
      expect_match(question, "not part of the data saved .*Load it\\?")
      expect_false(grepl("come from a later analysis", question, fixed = TRUE), info = question)
    } else expect_false(grepl("replaced_by_session_load|Load it\\?", question), info = question)
    second$get_js(sprintf("var b=document.getElementById(%s); if (b) b.click(); true",
      jsonlite::toJSON(da("confirm_replace_session"), auto_unbox = TRUE)))
    .uxp_wait_note(second, "Data Summary:")
    e2e_wait_for_idle(second, timeout = 600000L)
    e2e_click_da_run(second, "proteomics")
    e2e_click_optional_input_id(second, da("acknowledge_qvalue_warning"), timeout = 240000L)
    tryCatch(e2e_wait_for_step_status(second, "proteomics", "differential_expression", "complete", timeout = 600000L),
      error = function(e) {
        log <- as.character(unlist(second$get_logs()$message))
        cat("\n---- app log ----", substr(utils::tail(grep("DA|LOAD|[Ee]rror|[Ww]arn", log, value = TRUE), 80), 1L, 400L),
          "---- page ----", state(), sep = "\n")
        stop(e)
      })
    again <- .uxp_da_tables(paths)
    cat("\n---- files set aside ----\n", list.files(paths$source_dir, "^replaced_by_session_load_"), "\n")
    expect_identical(again[names(tables)], tables)
    expect_length(list.files(paths$source_dir, "^replaced_by_session_load_"), if (limpa) 1L else 0L)
    if (limpa) expect_true(all(file.exists(ruv_tables)))
    # A later analysis (another fold-change cutoff), not saved by the Summary: loading asks and says so. It differs in
    # the tables, except on DIA with limpa, whose test takes no cutoff: there the cutoff marks results on the page only,
    # so the tables are the same and what differs is the marked set and the run's recorded cutoff.
    stats <- function() as.character(second$get_js(sprintf("(document.getElementById(%s)||{}).textContent || ''",
      jsonlite::toJSON(da("da_summary_stats"), auto_unbox = TRUE))))
    marked <- function(text) grep("^(Significant|Up-regulated|Down-regulated)", strsplit(text, "\n")[[1]], value = TRUE)
    if (limpa) {
      label <- as.character(second$get_js(sprintf("(document.querySelector('label[for=\"%s\"]')||{}).textContent || ''",
        da("treat_lfc_cutoff"))))
      expect_identical(trimws(label), "Fold-change cutoff (marks results; not part of limpa's test):")
    }
    e2e_set_input_and_idle(second, da("treat_lfc_cutoff"), 0.5, timeout = 60000L)
    e2e_click_da_run(second, "proteomics")
    e2e_click_optional_input_id(second, da("acknowledge_qvalue_warning"), timeout = 240000L)
    e2e_wait_for_idle(second, timeout = 600000L)
    if (limpa) {
      e2e_set_input_and_idle(second, da("da_results_tabs"), "Differential abundance results", timeout = 240000L)
      # the run is over when the page no longer says the box differs from the cutoff the analysis ran at
      ran <- e2e_read_until(stats, function(text) grepl("Fold-change cutoff: 0.50", text, fixed = TRUE) &&
        !grepl("differs from the cutoff", text, fixed = TRUE), timeout = 240000L)
      expect_false(grepl("differs from the cutoff", ran, fixed = TRUE), info = ran)
      # The same run's results with the box at 10: other results are marked. (At 0 and 0.5 the same ones are: every
      # significant protein of this data changes by more than 0.5.)
      e2e_set_input_and_idle(second, da("treat_lfc_cutoff"), 10, timeout = 60000L)
      unmarked <- e2e_read_until(stats, "Fold-change cutoff: 10.00")
      expect_false(identical(marked(ran), marked(unmarked)), info = paste(ran, unmarked, sep = "\n---\n"))
      cat("\n---- ", lane_id, " marked at 0.5 and at 10 ----\n", ran, "\n---\n", unmarked, "\n", sep = "")
    } else {
      # The app can be idle before the run has rewritten its tables: wait for the change, then for the run to end.
      e2e_read_until(function() .uxp_da_tables(paths), function(x) !identical(x[names(tables)], tables), timeout = 240000L)
      e2e_wait_for_idle(second, timeout = 600000L)
    }
    later <- .uxp_da_tables(paths)
    if (limpa) expect_identical(later[names(tables)], tables) else expect_false(identical(later[names(tables)], tables))
    e2e_click_da_load_session(second, "proteomics")
    modal <- function() as.character(second$get_js(
      "Array.from(document.querySelectorAll('.modal-body')).map(function(e){return e.innerText;}).join(' | ')"))
    until <- Sys.time() + 240
    while (!grepl("replaced_by_session_load", modal()) && Sys.time() < until) {
      second$get_js(sprintf("var b=document.getElementById(%s); if (b) b.click(); true",
        jsonlite::toJSON(da("confirm_load_session"), auto_unbox = TRUE)))
      Sys.sleep(3)
    }
    cat("\n---- ", lane_id, " after a later analysis ----\n", modal(), "\n")
    expect_match(modal(), "come from a later analysis", fixed = TRUE)
    expect_identical(.uxp_da_tables(paths), later)
    if (limpa) {
      # The run's requested cutoff is in the analysis record.
      second$get_js("var b=document.querySelector('.modal [data-dismiss=modal], .modal [data-bs-dismiss=modal]'); if (b) b.click(); true")
      e2e_wait_for_idle(second, timeout = 60000L)
      e2e_switch_workflow_tab(second, "proteomics", "session_summary")
      e2e_click_summary_action(second, "proteomics", "save_workflow_args")
      model <- function() {
        path <- file.path(paths$source_dir, "analysis_record.json")
        tryCatch(jsonlite::read_json(path)$analyses$differential_abundance$model, error = function(e) NULL)
      }
      saved <- e2e_read_until(model, function(m) isTRUE(m$treat_lfc_cutoff_requested == 0.5), timeout = 240000L)
      expect_equal(saved$treat_lfc_cutoff_requested, 0.5)
      expect_false(isTRUE(saved$treat_applied))
    }
  })
}

test_that("E2E-V1254 DIA: a project reopens its own session", { .uxp_journey("prot_dia") })
test_that("E2E-V1254 DIA with limpa: a project reopens its own session", { .uxp_journey("prot_dia_limpa") })
test_that("E2E-V1254 TMT: a project reopens its own session", { .uxp_journey("prot_tmt") })
test_that("E2E-V1254 LFQ: a project reopens its own session", { .uxp_journey("prot_lfq") })
for (lane_id in c("prot_dia", "prot_dia_limpa", "prot_tmt", "prot_lfq")) local({
  lane <- lane_id
  test_that(paste("E2E-V1254", lane, "with the shipped RUV choice: a project reopens its own session"), {
    .uxp_journey(lane, shipped = TRUE)
  })
})
