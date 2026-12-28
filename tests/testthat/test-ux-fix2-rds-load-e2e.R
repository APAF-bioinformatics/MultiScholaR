library(testthat)

# VAL-1254, re-audit of the `.rds` route, in the real app with the shipped report template: project A runs the journey and
# the report; a new, empty project B loads A's `.rds`, runs the differential analysis and the report; A, reopened, loads
# its own `.rds`; B loads A's `.rds` again. The tables, the settings the export records and what the report says must be
# those without a load. A new import after a load is another analysis: its report and study_parameters.txt are those of
# the same analysis made without a load.

.rds_text <- function(driver, selector) as.character(driver$get_js(sprintf(
  "Array.from(document.querySelectorAll(%s)).map(function(e){return e.innerText;}).join('\\n')",
  jsonlite::toJSON(selector, auto_unbox = TRUE))))

# A load may ask first, after a while: answer until it says it has loaded.
.rds_answer_load <- function(driver, input) {
  until <- Sys.time() + 180
  said <- ""
  while (!grepl("loaded[.]", said) && Sys.time() < until) {
    Sys.sleep(2)
    for (button in c("confirm_load_session", "confirm_replace_session")) driver$get_js(sprintf(
      "var b=document.getElementById(%s); if (b) b.click(); true", jsonlite::toJSON(input("da", button), auto_unbox = TRUE)))
    said <- .rds_text(driver, ".shiny-notification")
  }
}

.rds_journey <- function(omic, lane_id, ruv, reimport = FALSE) {
  skip_if_no_e2e_browser()
  testthat::skip_if_not_installed("officer")
  if (ruv) withr::local_envvar(MULTISCHOLAR_E2E_RUV_PANEL = "1")
  lane <- read_e2e_manifest()[[lane_id]]
  prefix <- c(lipidomics = "lipid", metabolomics = "metab")[[omic]]
  qc_finalize <- list(lipidomics = e2e_run_lipid_qc_finalize, metabolomics = e2e_run_metab_qc_finalize)[[omic]]
  normalise <- list(lipidomics = e2e_run_lipid_normalization_export, metabolomics = e2e_run_metab_normalization_export)[[omic]]
  design <- list(lipidomics = e2e_complete_lipid_design_from_manifest,
    metabolomics = e2e_complete_metab_design_from_manifest)[[omic]]
  project_paths <- list(lipidomics = e2e_lipidomics_project_paths, metabolomics = e2e_metabolomics_project_paths)[[omic]]
  report <- list(lipidomics = e2e_run_lipid_summary_report, metabolomics = e2e_run_metab_summary_report)[[omic]]
  # The shipped report template, not the tests' short one.
  environment(report) <- list2env(list(e2e_seed_report_template = function(...) invisible(NULL)),
    parent = environment(report))
  input <- function(tab, id) e2e_input_id(omic, tab, id)
  tag <- paste0(prefix, if (ruv) "-ruv")
  root <- file.path(tempdir(), paste0("E2E-RDS-", tag, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  if (reimport) tag <- paste0(tag, "-new")
  labels <- c(a = paste0("RDS-", tag, "-a"), b = paste0("RDS-", tag, "-b"), n = paste0("RDS-", tag, "-n"),
    m = paste0("RDS-", tag, "-m"))
  # A loaded Normalization tab keeps the run's RUV options: the plain run chooses no RUV itself.
  usual <- normalise
  plain <- function(driver, timeout) {
    e2e_switch_workflow_tab(driver, omic, "norm", timeout = timeout)
    e2e_set_input_and_idle(driver, input("norm", "ruv_design"), "none", timeout = timeout)
    usual(driver, timeout = timeout)
  }
  paths <- lapply(labels, function(label) project_paths(root, label))
  if (ruv) {
    normalise <- function(driver, timeout) {
      e2e_switch_workflow_tab(driver, omic, "norm", timeout = timeout)
      e2e_set_input_and_idle(driver, input("norm", "apply_itsd"), FALSE, timeout = timeout)
      e2e_set_input_and_idle(driver, input("norm", "ruv_design"), "groups_all_features", timeout = timeout)
      e2e_set_input_and_idle(driver, input("norm", "ruv_k_rule"), "user", timeout = timeout)
      e2e_set_input_and_idle(driver, input("norm", "ruv_k_user"), 1, timeout = timeout)
      e2e_click_testid(driver, paste0(prefix, "-norm-run"), timeout = timeout)
      e2e_wait_for_norm_step(driver, omic, 1L, timeout)
      e2e_set_input_and_idle(driver, input("norm", "norm_qc_tabs"), "Correlation Filtering", timeout = timeout)
      e2e_click_input_id(driver, input("norm", "skip_correlation_filter"), timeout = timeout)
      e2e_wait_for_norm_step(driver, omic, 2L, timeout)
      e2e_click_norm_export(driver, omic)
    }
  }
  start <- function(label, reopen = FALSE) {
    driver <- e2e_new_app_driver(case_id = paste0(label, if (reopen) "-again"), launch_surface = "run_app",
      timeout = 60000L, load_timeout = 180000L)
    e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
    e2e_select_omics(driver, omic, timeout = 60000L)
    e2e_complete_project_setup(driver, label, root, timeout = 60000L)
    if (reopen) e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
    e2e_wait_for_idle(driver, timeout = 240000L)
    driver
  }
  # The differential analysis and the report: the report's lines and the result tables.
  finish <- function(driver, label) {
    e2e_switch_workflow_tab(driver, omic, "de", timeout = 240000L)
    e2e_click_da_run(driver, omic, timeout = 240000L)
    e2e_wait_for_step_status(driver, omic, "differential_analysis", "complete", timeout = 240000L)
    # A report that fails says why only in the window's log.
    tryCatch(report(driver, lane = lane, project_base_dir = e2e_project_base_dir(root, label),
      experiment_label = label, case_id = paste0(label, "-report"), description = "rds journey", timeout = 240000L),
      error = function(error) {
        cat("\n---- window log after a failed report ----",
          utils::tail(utils::capture.output(print(driver$get_logs())), 150), sep = "\n")
        stop(error)
      })
    # The report the app wrote (the download's own file carries no .docx ending).
    found <- list.files(file.path(e2e_project_base_dir(root, label), "results_summary", omic), "report.*[.]docx$",
      full.names = TRUE, recursive = TRUE)
    if (!length(found)) found <- list.files(root, "[.]docx$", full.names = TRUE, recursive = TRUE)
    file <- found[grepl(label, found, fixed = TRUE)][which.max(file.mtime(found[grepl(label, found, fixed = TRUE)]))]
    body <- officer::docx_summary(officer::read_docx(file))
    lines <- trimws(body$text[!is.na(body$text) & nzchar(trimws(body$text))])
    lines <- gsub(paste(labels, collapse = "|"), "<project>", lines)
    lines <- gsub("[0-9]{4}-[0-9]{2}-[0-9]{2}([ T][0-9:]+)?", "<date>", lines)
    p <- paths[[names(labels)[labels == label]]]
    files <- list.files(p$da_output_dir, pattern = "[.]tsv$", recursive = TRUE)
    parameters <- readLines(file.path(p$source_dir, "study_parameters.txt"), warn = FALSE)
    list(lines = gsub("/[^ ]*/", "<dir>/", lines), tables = stats::setNames(unname(tools::md5sum(file.path(p$da_output_dir, files))), files),
      ruv = grep("RUV|nwanted", parameters, value = TRUE),
      # Without the step numbers ("[2. ...]"), which count the steps recorded by the session that wrote the file.
      parameters = gsub("^\\[[0-9]+[.] ", "[", gsub("[0-9]{4}-[0-9]{2}-[0-9]{2}([ T][0-9:]+)?", "<date>",
        gsub("/[^ ]*/", "<dir>/", gsub(paste(labels, collapse = "|"), "<project>", parameters)))))
  }
  # Choose a file, press Load and answer the question.
  load_rds <- function(driver, file) {
    e2e_switch_workflow_tab(driver, omic, "de", timeout = 240000L)
    driver$get_js("document.querySelectorAll('.shiny-notification-close').forEach(function(e){e.click();}); true")
    e2e_upload_file(driver, input("da", "session_archive_standard"), file)
    until <- Sys.time() + 120
    while (!identical(driver$get_value(input = input("da", "session_archive_standard"))$name, basename(file))) {
      if (Sys.time() > until) stop("Timed out waiting for the chosen session file to arrive", call. = FALSE)
      Sys.sleep(0.5)
    }
    e2e_click_testid(driver, paste0(prefix, "-da-load-session"), timeout = 240000L)
    question <- ""
    said <- ""
    until <- Sys.time() + 120
    while (!nzchar(trimws(question)) && !grepl("loaded[.]", said) && Sys.time() < until) {
      Sys.sleep(1)
      question <- .rds_text(driver, ".modal-body")
      said <- .rds_text(driver, ".shiny-notification")
    }
    cat("\n---- question ----\n", question, "\n")
    for (button in c("confirm_load_session", "confirm_replace_session")) {
      driver$get_js(sprintf("var b=document.getElementById(%s); if (b) b.click(); true",
        jsonlite::toJSON(input("da", button), auto_unbox = TRUE)))
    }
    e2e_wait_for_step_status(driver, omic, "differential_analysis", "pending", timeout = 240000L)
    e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = 240000L)
    e2e_wait_for_idle(driver, timeout = 240000L)
    cat("\n---- said ----\n", .rds_text(driver, ".shiny-notification"), "\n")
    question
  }
  # Each comparison is counted as it is made and judged when every window has run, so that one difference hides no other.
  differences <- character()
  judge <- function(what, same) if (!isTRUE(same)) differences <<- c(differences, what)
  compare <- function(run, without, what) {
    cat("\n---- ", what, ": report lines ", length(run$lines), " (without a load ", length(without$lines), ") ----\n", sep = "")
    cat("only without a load:", utils::head(setdiff(without$lines, run$lines), 30), sep = "\n  ")
    cat("\nonly after the load:", utils::head(setdiff(run$lines, without$lines), 30), sep = "\n  ")
    cat("\nstudy parameters:", run$ruv, sep = "\n  ")
    judge(paste(what, "result tables"), identical(run$tables, without$tables))
    judge(paste(what, "design file missing in the report"), !any(grepl("Design matrix file not found|design_matrix[.]tab", run$lines)))
    # The report's own sentences; each must be there without a load and be the same after it.
    parts <- c("RUV sentence" = "^Batch Effect Correction|RUV-III batch correction|Unwanted variation was estimated",
      formula = "using the formula", "degrees of freedom" = "Residual degrees of freedom",
      cutoff = "Differentially abundant .* were those", "software version" = "performed with MultiScholaR")
    for (part in names(parts)) {
      said <- function(x) sort(unique(grep(parts[[part]], x$lines, value = TRUE)))
      same <- identical(said(run), said(without))
      cat("\nCOMPARED |", what, "|", part, "| lines without a load:", length(said(without)), "| identical:", same, "\n")
      if (!same) {
        cat("  without:", setdiff(said(without), said(run)), "  after:", setdiff(said(run), said(without)), sep = "\n  ")
      } else cat("  ", substr(said(run), 1L, 400L), sep = "\n  ")
      judge(paste(what, part), same && length(said(without)) > 0L)
    }
    cat("\nCOMPARED |", what, "| result tables | files:", length(without$tables), "| identical:",
      identical(run$tables, without$tables), "\n")
  }
  settings <- function(p) {
    value <- readRDS(file.path(p$source_dir, paste0(prefix, "_filtered_session_data_latest.rds")))
    value[c("normalization_method", "itsd_applied", "itsd_aggregation", "ruv_mode", "log_offset", "correlation_threshold",
      "ruv_grouping_variable")]
  }

  # Import, design, quality control and normalisation in an open window.
  analyse <- function(driver, normalise) {
    e2e_switch_workflow_tab(driver, omic, "import", timeout = 240000L)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, omic)
    e2e_answer_start_again(driver)
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 120000L)
    design(driver, lane, timeout = 180000L)
    e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
    qc_finalize(driver, timeout = 120000L)
    e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 120000L)
    normalise(driver, timeout = 240000L)
    e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = 240000L)
    e2e_wait_for_idle(driver, timeout = 240000L)
  }
  # One window: opened, used and closed.
  window <- function(label, reopen, use) {
    driver <- start(label, reopen)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, paste0(label, if (reopen) "-again"), use(driver))
  }
  same_analysis <- function(run, without, what) {
    for (part in c("lines", "parameters", "tables")) {
      same <- identical(run[[part]], without[[part]])
      cat("\nCOMPARED |", what, "|", part, "| without a load:", length(without[[part]]), "| identical:", same, "\n")
      if (!same) cat("  only without:", setdiff(without[[part]], run[[part]]), "  only after:",
        setdiff(run[[part]], without[[part]]), sep = "\n  ")
      judge(paste(what, part), same)
    }
  }
  if (reimport) {
    exported <- file.path(root, "from-a.rds")
    window(labels[["a"]], FALSE, function(driver) {
      analyse(driver, normalise)
      file.copy(file.path(paths$a$source_dir, paste0(prefix, "_filtered_session_data_latest.rds")), exported)
    })
    without <- NULL
    window(labels[["n"]], FALSE, function(driver) {
      analyse(driver, plain)
      without <<- finish(driver, labels[["n"]])
    })
    window(labels[["b"]], FALSE, function(driver) {
      load_rds(driver, exported)
      analyse(driver, plain)
      same_analysis(finish(driver, labels[["b"]]), without, "load, then a new import")
    })
    window(labels[["b"]], TRUE, function(driver) {
      # A reopened project holds no data until its latest session is loaded.
      e2e_switch_workflow_tab(driver, omic, "de", timeout = 240000L)
      e2e_click_testid(driver, paste0(prefix, "-da-load-session"), timeout = 240000L)
      .rds_answer_load(driver, input)
      e2e_wait_for_step_status(driver, omic, "differential_analysis", "pending", timeout = 240000L)
      e2e_wait_for_idle(driver, timeout = 240000L)
      same_analysis(finish(driver, labels[["b"]]), without, "load, new import, closed and opened again")
    })
    window(labels[["a"]], TRUE, function(driver) {
      load_rds(driver, file.path(paths$a$source_dir, paste0(prefix, "_filtered_session_data_latest.rds")))
      analyse(driver, plain)
      same_analysis(finish(driver, labels[["a"]]), without, "own .rds, then a new import")
    })
    # The normalisation changed after a load, with no new import: the run is refused and the report stays that of the
    # loaded analysis, or it runs and the report and study_parameters.txt name the new method and not the file's.
    window(labels[["m"]], FALSE, function(driver) {
      load_rds(driver, exported)
      loaded <- finish(driver, labels[["m"]])
      e2e_switch_workflow_tab(driver, omic, "norm", timeout = 240000L)
      e2e_set_input_and_idle(driver, input("norm", "norm_method"), "quantile", timeout = 240000L)
      driver$get_js("document.querySelectorAll('.shiny-notification-close').forEach(function(e){e.click();}); true")
      e2e_click_testid(driver, paste0(prefix, "-norm-run"), timeout = 240000L)
      e2e_wait_for_idle(driver, timeout = 240000L)
      said <- e2e_read_until(function() .rds_text(driver, ".shiny-notification"),
        function(x) any(grepl("Normalization pipeline complete|[Rr]efused|was not |[Ee]rror", x)))
      cat("\n---- normalisation run after a load ----\n", said, "\n")
      after <- finish(driver, labels[["m"]])
      if (any(grepl("Normalization pipeline complete", said, fixed = TRUE))) {
        cat("\nCOMPARED | new normalisation after a load | parameters |", after$parameters, sep = "\n  ")
        judge("new method in study_parameters.txt", any(grepl("Method: *quantile", after$parameters)))
      } else same_analysis(after, loaded, "refused normalisation after a load")
    })
    expect_identical(differences, character())
    return(invisible(NULL))
  }

  first <- start(labels[["a"]])
  on.exit(e2e_stop_driver(first), add = TRUE)
  e2e_with_failure_artifacts(first, labels[["a"]], {
    e2e_upload_lane_inputs(first, lane)
    e2e_click_process_import(first, omic)
    e2e_answer_start_again(first)
    e2e_wait_for_step_status(first, omic, "setup_import", "complete", timeout = 120000L)
    design(first, lane, timeout = 180000L)
    e2e_wait_for_step_status(first, omic, "design_matrix", "complete", timeout = 180000L)
    qc_finalize(first, timeout = 120000L)
    e2e_wait_for_step_status(first, omic, "quality_control", "complete", timeout = 120000L)
    normalise(first, timeout = 240000L)
    e2e_wait_for_step_status(first, omic, "normalization", "complete", timeout = 240000L)
    e2e_wait_for_idle(first, timeout = 240000L)
    without <- finish(first, labels[["a"]])
  })
  e2e_stop_driver(first)
  old <- file.path(root, "from-a.rds")
  latest <- file.path(paths$a$source_dir, paste0(prefix, "_filtered_session_data_latest.rds"))
  file.copy(latest, old)
  recorded <- settings(paths$a)
  cat("\n---- settings recorded by A ----\n", paste(names(recorded), vapply(recorded, function(x) paste(format(x), collapse = ","), ""), sep = "="), sep = "\n")

  second <- start(labels[["b"]])
  on.exit(e2e_stop_driver(second), add = TRUE)
  e2e_with_failure_artifacts(second, labels[["b"]], {
    load_rds(second, old)
    e2e_switch_workflow_tab(second, omic, "design", timeout = 240000L)
    Sys.sleep(3)
    e2e_wait_for_idle(second, timeout = 240000L)
    # The notes the page shows; a hidden one still has a text.
    note <- e2e_read_until(function() as.character(second$get_js(paste0("Array.from(document.querySelectorAll('.tab-pane.active .alert-warning'))",
      ".filter(function(e){return e.offsetParent !== null;}).map(function(e){return e.innerText;}).join('\\n')"))),
      function(x) any(grepl("opened from a saved .rds file", x, fixed = TRUE)))
    cat("\n---- Design tab after the load ----\n", note, "\n")
    compare(finish(second, labels[["b"]]), without, "empty project")
    e2e_click_norm_export(second, omic)
    until <- Sys.time() + 300
    while (!file.exists(file.path(paths$b$source_dir, "filtered_session_latest.json"))) {
      if (Sys.time() > until) stop("Timed out waiting for the loaded tab's export", call. = FALSE)
      Sys.sleep(1)
    }
    e2e_wait_for_idle(second, timeout = 240000L)
    again <- settings(paths$b)
    cat("\n---- settings recorded after the load ----\n", paste(names(again), vapply(again, function(x) paste(format(x), collapse = ","), ""), sep = "="), sep = "\n")
    # A's file again, from outside B's session folder, over the finished analysis: refused, saying what is known.
    e2e_switch_workflow_tab(second, omic, "de", timeout = 240000L)
    driver <- second
    driver$get_js("document.querySelectorAll('.shiny-notification-close').forEach(function(e){e.click();}); true")
    e2e_upload_file(driver, input("da", "session_archive_standard"), old)
    Sys.sleep(5)
    e2e_wait_for_idle(driver, timeout = 240000L)
    e2e_click_testid(driver, paste0(prefix, "-da-load-session"), timeout = 240000L)
    said <- ""
    until <- Sys.time() + 120
    while (!grepl("not loaded", said, fixed = TRUE) && Sys.time() < until) {
      Sys.sleep(0.2)
      said <- .rds_text(driver, ".shiny-notification")
    }
    cat("\n---- A's file over the finished analysis ----\n", said, "\n")
  })
  e2e_stop_driver(second)

  # The loaded project opened again: the ordinary Load takes its own exported archive.
  fourth <- start(labels[["b"]], reopen = TRUE)
  on.exit(e2e_stop_driver(fourth), add = TRUE)
  e2e_with_failure_artifacts(fourth, paste0(labels[["b"]], "-archive"), {
    e2e_switch_workflow_tab(fourth, omic, "de", timeout = 240000L)
    e2e_click_testid(fourth, paste0(prefix, "-da-load-session"), timeout = 240000L)
    .rds_answer_load(fourth, input)
    e2e_wait_for_step_status(fourth, omic, "differential_analysis", "pending", timeout = 240000L)
    e2e_wait_for_idle(fourth, timeout = 240000L)
    compare(finish(fourth, labels[["b"]]), without, "archive of the loaded project, opened again")
    before_export <- file.mtime(file.path(paths$b$source_dir, "filtered_session_latest.json"))
    e2e_click_norm_export(fourth, omic)
    until <- Sys.time() + 300
    while (!isTRUE(file.mtime(file.path(paths$b$source_dir, "filtered_session_latest.json")) > before_export)) {
      if (Sys.time() > until) stop("Timed out waiting for the second export", call. = FALSE)
      Sys.sleep(1)
    }
    e2e_wait_for_idle(fourth, timeout = 240000L)
    cat("\nCOMPARED | exported again after the archive load | settings | identical:", identical(settings(paths$b), recorded), "\n")
    judge("settings exported again after the archive load", identical(settings(paths$b), recorded))
  })
  e2e_stop_driver(fourth)

  third <- start(labels[["a"]], reopen = TRUE)
  on.exit(e2e_stop_driver(third), add = TRUE)
  e2e_with_failure_artifacts(third, labels[["a"]], {
    load_rds(third, latest)
    compare(finish(third, labels[["a"]]), without, "own project")
  })
  e2e_stop_driver(third)

  expect_match(note, "opened from a saved .rds file", fixed = TRUE)
  expect_no_match(note, "complete the 'Import' step first", fixed = TRUE)
  expect_identical(again, recorded)
  expect_match(said, "cannot tell whether it is this analysis", fixed = TRUE)
  expect_identical(differences, character())
}

test_that("E2E-RDS lipidomics: an .rds load gives the report and settings of the run", {
  .rds_journey("lipidomics", "lipid_canonical", ruv = FALSE)
})
test_that("E2E-RDS lipidomics with RUV: an .rds load gives the report and settings of the run", {
  .rds_journey("lipidomics", "lipid_canonical", ruv = TRUE)
})
test_that("E2E-RDS metabolomics: an .rds load gives the report and settings of the run", {
  .rds_journey("metabolomics", "metab_combined", ruv = FALSE)
})
test_that("E2E-RDS metabolomics with RUV: an .rds load gives the report and settings of the run", {
  .rds_journey("metabolomics", "metab_combined", ruv = TRUE)
})
test_that("E2E-RDS lipidomics: a new import after an .rds load with RUV is reported as the new analysis", {
  .rds_journey("lipidomics", "lipid_canonical", ruv = TRUE, reimport = TRUE)
})
test_that("E2E-RDS metabolomics: a new import after an .rds load with RUV is reported as the new analysis", {
  .rds_journey("metabolomics", "metab_combined", ruv = TRUE, reimport = TRUE)
})
