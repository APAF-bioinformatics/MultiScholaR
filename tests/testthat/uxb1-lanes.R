# Used by the test-e2e-ux-fix2-designio-d-b1-*.R files (sourced by them). In the running app: the model formula is run,
# or saved on the Design page, or both, the project is or is not saved from the Summary tab, and the project is closed,
# opened again and its filtered session loaded. The analysis page must hold the formula run or saved last, and running
# it must give the values the user last saw for that formula. Lines starting `UXB1` are what the run found.

# The project, design, reload and results helpers of the other app tests.
for (.uxb_file in c("test-e2e-ux-fix2-designio-b.R", "test-e2e-ux-fix2-designio-b-reload.R", "test-e2e-ux-fix-model.R")) {
  for (.uxb_call in parse(testthat::test_path(.uxb_file))) {
    if (is.call(.uxb_call) && identical(.uxb_call[[1L]], as.name("<-"))) eval(.uxb_call, globalenv())
  }
}

.uxb_first <- "~ 0 + group + replicates"
.uxb_last <- "~ 0 + group"

# One project of one proteomics type. `old` is a library holding an earlier version, for the sessions opened with it.
.uxb_project <- function(lane_id, name, old = NULL) {
  skip_if_no_e2e_browser()
  if (identical(lane_id, "prot_dia_limpa")) skip_if_not_installed("limpa")
  project <- new.env(parent = emptyenv())
  project$lane_id <- lane_id
  project$name <- name
  project$old <- old
  project$root <- file.path(tempdir(), paste0("uxb1-", name, "-", lane_id, "-", Sys.getpid()))
  dir.create(project$root)
  project$results <- list()
  project$sessions <- 0L
  project
}

.uxb_cache <- function(project) guiEntryInstallUniprotCache(e2e_proteomics_project_paths(project$root, "uxb"))

# Runs `steps(app)` in a new app session on the project, then closes it. `old`: with the earlier version's library.
.uxb_session <- function(project, steps, old = FALSE) {
  if (old) {
    if (!nzchar(Sys.getenv("UXB1_VERSION"))) stop("UXB1_VERSION is not set: the old app could not say what it is")
    unlink(Sys.getenv("UXB1_VERSION"))
    withr::local_libpaths(project$old, action = "prefix")
    withr::local_envvar(UXB1_OLD_APP_LIB = project$old)
  }
  project$sessions <- project$sessions + 1L
  reuse <- project$sessions > 1L
  driver <- e2e_new_app_driver(case_id = sprintf("UXB1-%s-%s-%d", project$name, project$lane_id, project$sessions),
    launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
  e2e_select_omics(driver, "proteomics", assert_digest = TRUE, timeout = 60000L)
  e2e_complete_project_setup(driver, "uxb", project$root, timeout = 60000L)
  if (reuse) {
    Sys.sleep(2)
    e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
  }
  Sys.sleep(3)
  app <- list(driver = driver, omic = "proteomics", label = paste(project$name, project$lane_id, project$sessions),
    source_dir = file.path(e2e_project_base_dir(project$root, "uxb"), "scripts", "proteomics"))
  if (old) {
    # first in every old session, before anything is done in it: what the app process says it loaded
    ran <- if (file.exists(Sys.getenv("UXB1_VERSION"))) readLines(Sys.getenv("UXB1_VERSION")) else character()
    cat("UXB1", app$label, "OLD APP:", if (length(ran)) ran else "nothing written", "\n")
    if (!any(grepl("^0[.]9[.]2 commit d53c93f6.*has this change: FALSE$", ran))) stop("the old app is not v0.9.2")
  }
  e2e_with_failure_artifacts(driver, app$label, {
    .uxb_cache(project)
    steps(app)
    # what the earlier version left of the filter figures, for what a later Copy says about them
    if (old) cat("UXB1", app$label, "figures of step 12 the old project holds:", paste(list.files(project$root,
      "^12_.*[.](png|pdf)$", recursive = TRUE), collapse = " | "), "\n")
  })
}

# Import, a design saved with the first formula, quality control, normalisation and its session export, a first run.
.uxb_prepare <- function(project, app) {
  lane <- read_e2e_manifest()[[project$lane_id]]
  e2e_wait_for_selector(app$driver, "prot-import-process", timeout = 180000L)
  e2e_wait_for_idle(app$driver, timeout = 180000L)
  if (is.null(project$upload)) e2e_upload_lane_inputs(app$driver, lane) else project$upload(app, lane)
  if (identical(project$lane_id, "prot_dia_limpa")) e2e_set_input_and_idle(app$driver,
    e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
  e2e_click_process_import(app$driver, "proteomics")
  # an uploaded file of the test's own can still be arriving at the first press: press once more
  if (!is.null(project$upload) && inherits(try(e2e_wait_for_step_status(app$driver, "proteomics", "setup_import",
      "complete", timeout = 90000L), silent = TRUE), "try-error")) {
    cat("UXB1", app$label, "after the first press the page says:", substr(.uxr_said(app), 1L, 600L), "\n")
    e2e_click_process_import(app$driver, "proteomics")
  }
  e2e_wait_for_step_status(app$driver, "proteomics", "setup_import", "complete", timeout = 180000L)
  .uxd_design(app, lane)
  .uxd_set(app, "main_tabs", "Formula")
  .uxd_set(app, "formula_string", .uxb_first)
  .uxd_save(app)
  if (!is.null(project$design_step)) project$design_step(app)
  .uxr_qc_norm(app, project$lane_id)
  .uxr_go_da(app)
  .uxb_run(project, app, .uxb_first)
}

.uxb_run <- function(project, app, formula) {
  .uxr_go_da(app)
  e2e_set_input_and_idle(app$driver, e2e_input_id("proteomics", "da", "formula_string"), formula, timeout = 60000L)
  .uxr_run(app, formula)
  project$results[[formula]] <- .uxm_results(app, paste0("run", project$sessions, "-", length(project$results)))
}

# A formula-only save on the Design page.
.uxb_save <- function(app, formula) {
  .uxd_tab(app)
  .uxd_set(app, "main_tabs", "Formula")
  .uxd_set(app, "formula_string", formula)
  .uxd_click(app, "save_results")
  e2e_wait_for_idle(app$driver, timeout = 180000L)
  e2e_click_optional_input_id(app$driver, e2e_input_id("proteomics", "design", "confirm_design_resave"), timeout = 20000L)
  e2e_wait_for_idle(app$driver, timeout = 240000L)
  Sys.sleep(5)
  e2e_wait_for_idle(app$driver, timeout = 240000L)
}

.uxb_summary <- function(project, app) {
  e2e_switch_workflow_tab(app$driver, "proteomics", "session_summary", timeout = 120000L)
  e2e_wait_for_idle(app$driver, timeout = 120000L)
  e2e_set_input_and_idle(app$driver, e2e_input_id("proteomics", "summary", "experiment_label"), "uxb",
    timeout = 60000L)
  e2e_click_summary_action(app$driver, "proteomics", "save_workflow_args")
  e2e_wait_for_idle(app$driver, timeout = 300000L)
  Sys.sleep(5)
  e2e_wait_for_idle(app$driver, timeout = 300000L)
  cat("UXB1", app$label, "Summary save says:", substr(.uxr_said(app), 1L, 600L), "\n")
}

# The session loaded in an opened-again project: the box, and the values of running it.
.uxb_check <- function(project, app, expected) {
  .uxr_go_da(app)
  .uxb_clear(app)
  .uxb_record(app)
  e2e_click_da_load_session(app$driver, "proteomics", timeout = 120000L)
  said <- .uxb_wait_load(app)
  e2e_wait_for_idle(app$driver, timeout = 240000L)
  Sys.sleep(3)
  box <- .uxr_box(app)
  cat("UXB1", app$label, "expected:", expected, "| box:", box, "| load says:", substr(said, 1L, 700L), "\n")
  expect_match(said, .uxb_loaded)
  expect_identical(box, expected)
  .uxr_run(app, box)
  now <- .uxm_results(app, paste0("reload", project$sessions))
  seen <- project$results[[expected]]
  if (!is.null(seen)) {
    # a column an earlier version did not download is named; every column it did download must be there and equal
    cat("UXB1", app$label, "columns added:", paste(setdiff(names(now), names(seen)), collapse = ", "), "| missing:",
      paste(setdiff(names(seen), names(now)), collapse = ", "), "\n")
    equal <- if (any(startsWith(names(seen), "raw."))) .uxb_same_as_v092(now, seen, app$label) else {
      expect_identical(setdiff(names(seen), names(now)), character(0), info = app$label)
      now <- now[, names(seen), drop = FALSE]
      expect_equal(now, seen, tolerance = 1e-6, ignore_attr = TRUE, info = app$label)
      isTRUE(all.equal(now, seen, tolerance = 1e-6, check.attributes = FALSE))
    }
    cat("UXB1", app$label, "values equal to the last results of", expected, ":", equal, "; rows", nrow(seen), "\n")
  }
}

# The results of a run now against v0.9.2's. Its `raw.<sample>` columns were a second copy of the normalised values; they
# are `log2_before_normalisation.<sample>` now and hold the values before normalisation (owner decision S-3, G1-14), so
# those are matched one to one and their values are expected to differ. Every other column is the same within 1e-8.
.uxb_same_as_v092 <- function(now, seen, label) {
  raw <- grep("^raw[.]", names(seen), value = TRUE)
  sample <- sub("^raw[.]", "", raw)
  renamed <- paste0("log2_before_normalisation.", sample)
  expect_setequal(grep("^log2_before_normalisation[.]", names(now), value = TRUE), renamed)
  others <- setdiff(names(seen), raw)
  expect_identical(setdiff(others, names(now)), character(0), info = label)
  expect_identical(nrow(now), nrow(seen), info = label)
  gap <- function(a, b) {
    if (!is.numeric(a)) return(if (identical(as.character(a), as.character(b))) 0 else Inf)
    if (!identical(is.na(a), is.na(b))) return(Inf)
    max(0, abs(a - b), na.rm = TRUE)
  }
  gaps <- vapply(others, function(column) gap(now[[column]], seen[[column]]), numeric(1))
  cat("UXB1", label, "columns compared with v0.9.2:", length(others), "; largest difference", max(gaps), "\n")
  expect_identical(others[gaps > 1e-8], character(0), info = label)
  # why the renamed columns differ: what v0.9.2 called raw. is its own normalised column of the same sample
  normalised <- paste0("log2norm.", sample)
  expect_identical(setdiff(normalised, names(seen)), character(0), info = label)
  copy <- max(vapply(seq_along(raw), function(i) gap(seen[[raw[[i]]]], seen[[normalised[[i]]]]), numeric(1)))
  apart <- max(vapply(seq_along(raw), function(i) gap(now[[renamed[[i]]]], seen[[raw[[i]]]]), numeric(1)))
  cat("UXB1", label, "v0.9.2's raw. against its normalised columns: largest difference", copy,
    "| log2_before_normalisation. against raw.: largest difference", apart, "(Inf: other missing values)\n")
  expect_lte(copy, 1e-8)
  length(others) > 0L && all(gaps <= 1e-8)
}

# How a load ends, in the words before and after the sessions' repairs.
.uxb_loaded <- "Session loaded successfully|Session of .{0,40} loaded"
.uxb_failed <- "Error loading session|The saved session could not be loaded"

# The open dialog's text, "" without one.
.uxb_dialog <- function(app) gsub("[[:space:]]+", " ", .uxr_js(app, paste0("Array.from(document.querySelectorAll(",
  "'.modal-body')).map(function(e){return e.innerText;}).join(' | ')")))

# Every notice from here on is kept in the page, also one that has gone when the test reads again: a notice stays a few
# seconds, and a press helper first waits for the page to be idle.
.uxb_record <- function(app) .uxr_js(app, paste0("window.__uxbSeen=[]; if (!window.__uxbWatch) { window.__uxbWatch=",
  "new MutationObserver(function(){document.querySelectorAll('.shiny-notification').forEach(function(e){",
  "var t=e.textContent.trim(); if (t && !window.__uxbSeen.some(function(s){return s.text===t;}))",
  " window.__uxbSeen.push({text:t, at:Date.now()});});});",
  " window.__uxbWatch.observe(document.body,{childList:true,subtree:true,characterData:true}); } ''"))

.uxb_recorded <- function(app) gsub("[[:space:]]+", " ", .uxr_js(app,
  "(window.__uxbSeen||[]).map(function(s){return s.text;}).join(' | ')"))

# For a load's notice: how long ago it appeared, and whether it is still on the page.
.uxb_notice_age <- function(app) .uxr_js(app, paste0("(window.__uxbSeen||[]).filter(function(s){return ",
  "/Session (of .{0,40} )?loaded/.test(s.text);}).map(function(s){var here=Array.from(document.querySelectorAll(",
  "'.shiny-notification')).some(function(e){return e.textContent.trim()===s.text;}); return 'appeared ' + ",
  "((Date.now()-s.at)/1000).toFixed(1) + ' s before this read; still on the page: ' + here;}).join(' | ')"))

# Waits for a load to end and answers what it asks on the way (each question is printed). When it does not end, the
# page, the dialog and the app's log are printed.
.uxb_wait_load <- function(app) {
  cat("UXB1", app$label, "at the first read after the press, the loaded notice:", .uxb_notice_age(app), "\n")
  said <- ""
  asked <- character()
  for (attempt in 1:90) {
    dialog <- .uxb_dialog(app)
    if (nzchar(trimws(dialog))) {
      if (!dialog %in% asked) cat("UXB1", app$label, "the load asks:", substr(dialog, 1L, 600L), "\n")
      asked <- c(asked, dialog)
      for (button in c("confirm_load_session", "confirm_replace_session")) .uxr_js(app, sprintf(
        "var b=document.getElementById(%s); if (b) b.click(); ''",
        jsonlite::toJSON(e2e_input_id("proteomics", "da", button), auto_unbox = TRUE)))
    }
    said <- paste(.uxb_recorded(app), .uxr_said(app))
    if (grepl(paste(.uxb_loaded, .uxb_failed, sep = "|"), said)) return(said)
    Sys.sleep(2)
  }
  cat("UXB1", app$label, "the load did not end. Notices:", substr(said, 1L, 900L), "| dialog:",
    substr(.uxb_dialog(app), 1L, 600L), "\n")
  log <- as.character(unlist(app$driver$get_logs()$message))
  cat(substr(utils::tail(grep("LOAD|[Ee]rror|[Ww]arn|refus|running", log, value = TRUE), 40L), 1L, 300L), sep = "\n")
  said
}

.uxb_clear <- function(app) .uxr_js(app,
  "document.querySelectorAll('.shiny-notification').forEach(function(e){e.remove();}); ''")

# A load that must be refused: what it says.
.uxb_refused <- function(app, words) {
  .uxr_go_da(app)
  .uxb_clear(app)
  .uxb_record(app)
  e2e_click_da_load_session(app$driver, "proteomics", timeout = 120000L)
  said <- .uxb_wait_load(app)
  cat("UXB1", app$label, "refused load says:", substr(said, 1L, 900L), "\n")
  expect_match(said, .uxb_failed)
  expect_match(said, words, fixed = TRUE)
}

# The sequences with one Save Workflow Arguments, in the same open session and reopened.
.uxb_sequences <- function(lane_id) {
  test_that(sprintf("UXB1 %s: one Summary save; loaded in the same session and reopened, run and saved again", lane_id), {
    project <- .uxb_project(lane_id, "one")
    .uxb_session(project, function(app) {
      .uxb_prepare(project, app)
      .uxb_run(project, app, .uxb_last)
      .uxb_summary(project, app)
      .uxb_check(project, app, .uxb_last)
      .uxb_run(project, app, .uxb_first)
      .uxb_check(project, app, .uxb_first)
    })
    .uxb_session(project, function(app) {
      .uxb_check(project, app, .uxb_first)
      .uxb_run(project, app, .uxb_last)
      .uxb_summary(project, app)
      .uxb_check(project, app, .uxb_last)
    })
    .uxb_session(project, function(app) .uxb_check(project, app, .uxb_last))
  })

  test_that(sprintf("UXB1 %s: the design saved again with nothing changed, then with another formula", lane_id), {
    project <- .uxb_project(lane_id, "resave")
    .uxb_session(project, function(app) {
      .uxb_prepare(project, app)
      ini <- function() readLines(file.path(app$source_dir, "config.ini"), warn = FALSE)
      before <- ini()
      .uxb_save(app, .uxb_first)
      after <- ini()
      cat("UXB1", app$label, "config.ini removed by the save:", paste(setdiff(before, after), collapse = " || "), "\n")
      cat("UXB1", app$label, "config.ini added by the save:", paste(setdiff(after, before), collapse = " || "), "\n")
      cat("UXB1", app$label, "config.ini lines before and after:", length(before), length(after), "\n")
      .uxb_check(project, app, .uxb_first)
      .uxb_save(app, .uxb_last)
      .uxb_summary(project, app)
      .uxb_check(project, app, .uxb_last)
    })
    .uxb_session(project, function(app) .uxb_check(project, app, .uxb_last))
  })

  test_that(sprintf("UXB1 %s: samples exchanged between the groups; the old session is refused with what to do", lane_id), {
    project <- .uxb_project(lane_id, "swap")
    .uxb_session(project, function(app) {
      .uxb_prepare(project, app)
      .uxd_tab(app)
      .uxd_rename_and_swap(app)
      .uxd_click(app, "save_results")
      e2e_wait_for_idle(app$driver, timeout = 180000L)
      e2e_click_optional_input_id(app$driver, e2e_input_id("proteomics", "design", "confirm_design_resave"),
        timeout = 20000L)
      e2e_wait_for_idle(app$driver, timeout = 240000L)
      Sys.sleep(5)
      e2e_wait_for_idle(app$driver, timeout = 240000L)
      cat("UXB1", app$label, "after the exchanged save the page says:", substr(.uxr_said(app), 1L, 600L), "\n")
      .uxb_refused(app, "export the session again")
    })
  })
}

.uxb_load <- function(app) {
  .uxr_go_da(app)
  .uxb_clear(app)
  .uxb_record(app)
  e2e_click_da_load_session(app$driver, "proteomics", timeout = 120000L)
  said <- .uxb_wait_load(app)
  e2e_wait_for_idle(app$driver, timeout = 240000L)
  Sys.sleep(3)
  # the success message goes away by itself; the lasting notices stay
  said <- paste(said, .uxr_said(app))
  cat("UXB1", app$label, "load says:", substr(said, 1L, 900L), "\n")
  said
}

# A load after another run: no old result on the page, and Summary refuses the copy and the report without a Run.
.uxb_without_results <- function(project, app) {
  said <- .uxb_load(app)
  expect_match(said, .uxb_loaded)
  expect_match(said, "opened without differential analysis results", fixed = TRUE)
  expect_identical(.uxr_box(app), .uxb_last)
  .uxr_go_da(app)
  expect_false(grepl("Analysis Complete", .uxr_js(app, "document.body.innerText"), fixed = TRUE))
  .uxb_summary(project, app)
  for (action in c("copy_publication", "generate_report")) {
    .uxb_clear(app)
    e2e_click_summary_action(app$driver, "proteomics", action)
    refused <- ""
    for (attempt in 1:60) {
      refused <- .uxr_said(app)
      if (grepl("holds differential analysis files|Copy error|generation failed|Please copy the results|success", refused,
          ignore.case = TRUE)) break
      Sys.sleep(2)
    }
    cat("UXB1", app$label, action, "says:", substr(refused, 1L, 600L), "\n")
    # both say that the results folder holds files no analysis of this session made
    expect_match(refused, "holds differential analysis files", fixed = TRUE, info = paste(app$label, action))
  }
  # what the message says to do, followed: the analysis, Save Workflow Arguments, the copy, the report
  .uxb_run(project, app, .uxb_last)
  .uxb_summary(project, app)
  .uxb_copy(project, app)
  .uxb_clear(app)
  e2e_click_summary_action(app$driver, "proteomics", "generate_report")
  reports <- function() list.files(file.path(e2e_project_base_dir(project$root, "uxb"), "results_summary"),
    "[.]docx$", recursive = TRUE)
  said <- ""
  for (attempt in 1:180) {
    said <- .uxr_said(app)
    if (length(reports()) || grepl("report was not made|generation failed|Please copy the results", said,
        ignore.case = TRUE)) break
    Sys.sleep(2)
  }
  cat("UXB1", app$label, "report after the way out:", substr(said, 1L, 900L), "\n")
  e2e_wait_for_idle(app$driver, timeout = 600000L)
  expect_false(grepl("report was not made|generation failed|Please copy the results", said, ignore.case = TRUE))
  cat("UXB1", app$label, "report files after the way out:", paste(basename(reports()), collapse = " "), "\n")
  expect_gt(length(reports()), 0L)
}

# Another run after the Summary save (N2), and data or design changed in the project since the export (N3).
.uxb_changed <- function(lane_id) {
  test_that(sprintf("UXB1 %s: the same run again after the Summary save keeps the results, and Copy works", lane_id), {
    project <- .uxb_project(lane_id, "n6")
    .uxb_session(project, function(app) {
      .uxb_prepare(project, app)
      .uxb_summary(project, app)
      .uxb_run(project, app, .uxb_first)
    })
    .uxb_session(project, function(app) {
      said <- .uxb_load(app)
      expect_match(said, .uxb_loaded)
      expect_false(grepl("opened without differential analysis results", said, fixed = TRUE))
      .uxb_copy(project, app)
    })
  })

  test_that(sprintf("UXB1 %s: a run after the Summary save; the session opens without the older results", lane_id), {
    project <- .uxb_project(lane_id, "n2")
    .uxb_session(project, function(app) {
      .uxb_prepare(project, app)
      .uxb_summary(project, app)
      .uxb_run(project, app, .uxb_last)
    })
    .uxb_session(project, function(app) .uxb_without_results(project, app))
  })

  test_that(sprintf("UXB1 %s: a changed data value or an added design column refuses the session", lane_id), {
    project <- .uxb_project(lane_id, "n3")
    .uxb_session(project, function(app) {
      .uxb_prepare(project, app)
      file <- function(name) file.path(app$source_dir, name)
      keep <- function(name) {
        aside <- tempfile()
        stopifnot(file.copy(file(name), aside))
        function() stopifnot(file.copy(aside, file(name), overwrite = TRUE))
      }
      table <- function(name) utils::read.delim(file(name), check.names = FALSE)
      write <- function(value, name) utils::write.table(value, file(name), sep = "\t", row.names = FALSE, quote = FALSE)

      restore <- keep("data_cln.tab")
      data <- table("data_cln.tab")
      column <- utils::tail(which(vapply(data, is.numeric, logical(1))), 1L)
      row <- which(!is.na(data[[column]]) & data[[column]] != 0)[[1L]]
      data[[column]][[row]] <- data[[column]][[row]] * 4
      write(data, "data_cln.tab")
      .uxb_refused(app, "The data table in this project")
      restore()

      restore <- keep("design_matrix.tab")
      design <- table("design_matrix.tab")
      design$age <- seq_len(nrow(design)) + 30L
      write(design, "design_matrix.tab")
      .uxb_refused(app, "The design in this project")
      restore()
    })
    .uxb_session(project, function(app) {
      .uxd_tab(app)
      .uxd_import(app, app$source_dir)
      said <- .uxb_load(app)
      expect_match(said, .uxb_loaded)
      data_file <- file.path(app$source_dir, "data_cln.tab")
      before <- unname(tools::md5sum(data_file))
      .uxb_save(app, .uxb_first)
      expect_identical(unname(tools::md5sum(data_file)), before)
      said <- .uxb_load(app)
      expect_match(said, .uxb_loaded)
    })
  })
}

# Summary: Save, then Copy; the published design table.
.uxb_copy <- function(project, app) {
  .uxb_summary(project, app)
  .uxb_clear(app)
  e2e_click_summary_action(app$driver, "proteomics", "copy_publication")
  said <- ""
  for (attempt in 1:90) {
    said <- .uxr_said(app)
    if (grepl("Copy error|copied|success", said, ignore.case = TRUE)) break
    Sys.sleep(2)
  }
  e2e_wait_for_idle(app$driver, timeout = 300000L)
  cat("UXB1", app$label, "copy says:", substr(said, 1L, 500L), "\n")
  expect_false(grepl("Copy error", said, fixed = TRUE))
  published <- list.files(project$root, pattern = "^design_matrix[.]tab$", recursive = TRUE, full.names = TRUE)
  published <- published[grepl("Study_report", published, fixed = TRUE)]
  expect_true(length(published) > 0L, info = paste(app$label, "no published design table"))
  published[order(file.mtime(published), decreasing = TRUE)][1L]
}

.uxb_variants <- function(lane_id) {
  test_that(sprintf("UXB1 %s: an edited formula is run; saved from Summary, then run again and not saved", lane_id), {
    project <- .uxb_project(lane_id, "run")
    .uxb_session(project, function(app) {
      .uxb_prepare(project, app)
      .uxb_summary(project, app)
      .uxb_run(project, app, .uxb_last)
      .uxb_summary(project, app)
    })
    .uxb_session(project, function(app) {
      .uxb_check(project, app, .uxb_last)
      .uxb_run(project, app, .uxb_first)
    })
    .uxb_session(project, function(app) .uxb_check(project, app, .uxb_first))
  })

  test_that(sprintf("UXB1 %s: an edited formula is saved on the Design page only, then from Summary", lane_id), {
    project <- .uxb_project(lane_id, "save")
    .uxb_session(project, function(app) {
      .uxb_prepare(project, app)
      .uxb_summary(project, app)
      .uxb_save(app, .uxb_last)
      .uxb_summary(project, app)
    })
    .uxb_session(project, function(app) .uxb_check(project, app, .uxb_last))
  })

  test_that(sprintf("UXB1 %s: an edited formula is saved on the Design page only, no Summary save after", lane_id), {
    project <- .uxb_project(lane_id, "saveonly")
    .uxb_session(project, function(app) {
      .uxb_prepare(project, app)
      .uxb_save(app, .uxb_last)
    })
    .uxb_session(project, function(app) .uxb_check(project, app, .uxb_last))
  })

  test_that(sprintf("UXB1 %s: a formula is run, then another saved on the Design page, then from Summary", lane_id), {
    project <- .uxb_project(lane_id, "both")
    .uxb_session(project, function(app) {
      .uxb_prepare(project, app)
      .uxb_run(project, app, .uxb_last)
      .uxb_save(app, .uxb_first)
      .uxb_summary(project, app)
    })
    .uxb_session(project, function(app) .uxb_check(project, app, .uxb_first))
  })
}
