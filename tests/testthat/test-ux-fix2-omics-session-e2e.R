library(testthat)

# G1-35 parity: the lipidomics and metabolomics sessions in the real app. App one runs the journey and the differential
# analysis without a load, and its export is kept. It is closed. App two (a new R process) makes a new project, chooses
# the exported file, loads it, runs the differential analysis and makes the report: the result tables must be the same
# bytes and the record must hold the same steps. Then the `.rds` of the same export (all that an earlier version wrote)
# is chosen and loaded.

.omics_session_text <- function(driver, selector) {
  script <- sprintf("Array.from(document.querySelectorAll(%s)).map(function(e){return e.innerText;}).join('\\n')",
    jsonlite::toJSON(selector, auto_unbox = TRUE))
  as.character(driver$get_js(script))
}

# `shipped`: the journey leaves the RUV choice as the app ships it (the others choose it).
.omics_session_journey <- function(omic, lane_id, ruv = FALSE, shipped = FALSE) {
  skip_if_no_e2e_browser()
  # The RUV case runs with the RUV options panel on, as users see it.
  if (ruv) withr::local_envvar(MULTISCHOLAR_E2E_RUV_PANEL = "1")
  restored <- c("ruv_design", "ruv_k_rule", "ruv_k_user")
  seen <- new.env()
  lane <- read_e2e_manifest()[[lane_id]]
  prefix <- c(lipidomics = "lipid", metabolomics = "metab")[[omic]]
  qc_finalize <- list(lipidomics = e2e_run_lipid_qc_finalize, metabolomics = e2e_run_metab_qc_finalize)[[omic]]
  normalise <- list(lipidomics = e2e_run_lipid_normalization_export, metabolomics = e2e_run_metab_normalization_export)[[omic]]
  design <- list(lipidomics = e2e_complete_lipid_design_from_manifest,
    metabolomics = e2e_complete_metab_design_from_manifest)[[omic]]
  project_paths <- list(lipidomics = e2e_lipidomics_project_paths, metabolomics = e2e_metabolomics_project_paths)[[omic]]
  report <- list(lipidomics = e2e_run_lipid_summary_report, metabolomics = e2e_run_metab_summary_report)[[omic]]
  if (shipped) {
    export_after_normalising <- normalise
    normalise <- function(driver, timeout) export_after_normalising(driver, timeout = timeout, ruv_design = NULL)
  }
  if (ruv) {
    normalise <- function(driver, timeout) {
      e2e_switch_workflow_tab(driver, omic, "norm", timeout = timeout)
      e2e_set_input_and_idle(driver, e2e_input_id(omic, "norm", "apply_itsd"), FALSE, timeout = timeout)
      e2e_set_input_and_idle(driver, e2e_input_id(omic, "norm", "ruv_design"), "groups_all_features", timeout = timeout)
      e2e_set_input_and_idle(driver, e2e_input_id(omic, "norm", "ruv_k_rule"), "user", timeout = timeout)
      e2e_set_input_and_idle(driver, e2e_input_id(omic, "norm", "ruv_k_user"), 1, timeout = timeout)
      e2e_click_testid(driver, paste0(prefix, "-norm-run"), timeout = timeout)
      e2e_wait_for_norm_step(driver, omic, 1L, timeout)
      e2e_set_input_and_idle(driver, e2e_input_id(omic, "norm", "norm_qc_tabs"), "Correlation Filtering", timeout = timeout)
      e2e_click_input_id(driver, e2e_input_id(omic, "norm", "skip_correlation_filter"), timeout = timeout)
      e2e_wait_for_norm_step(driver, omic, 2L, timeout)
      e2e_click_norm_export(driver, omic)
    }
  }
  tag <- paste0(prefix, if (ruv) "-ruv", if (shipped) "-shipped")
  root <- file.path(tempdir(), paste0("E2E-G135-", tag, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  labels <- c(first = paste0("G135-", tag, "-first"), second = paste0("G135-", tag, "-second"),
    third = paste0("G135-", tag, "-third"))
  paths <- lapply(labels, function(label) project_paths(root, label))
  input <- function(tab, id) e2e_input_id(omic, tab, id)

  start <- function(label) {
    driver <- e2e_new_app_driver(case_id = label, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
    e2e_select_omics(driver, omic, timeout = 60000L)
    e2e_complete_project_setup(driver, label, root, timeout = 60000L)
    driver
  }
  finish <- function(driver, label) {
    e2e_click_da_run(driver, omic, timeout = 240000L)
    e2e_wait_for_step_status(driver, omic, "differential_analysis", "complete", timeout = 240000L)
    e2e_assert_file_nonempty(report(driver, lane = lane, project_base_dir = e2e_project_base_dir(root, label),
      experiment_label = label, case_id = paste0(label, "-report"), description = "G1-35 session journey",
      timeout = 240000L))
  }
  # The factor order of the design tab and the internal-standard tables of the Normalization tab, as the page shows them.
  shown <- function(driver) {
    e2e_switch_workflow_tab(driver, omic, "design", timeout = 240000L)
    Sys.sleep(3)
    e2e_wait_for_idle(driver, timeout = 240000L)
    information <- .omics_session_text(driver, paste0("#", input("design", "builder-session_info")))
    e2e_switch_workflow_tab(driver, omic, "norm", timeout = 240000L)
    e2e_set_input_and_idle(driver, input("norm", "norm_qc_tabs"), "ITSD Selection", timeout = 240000L)
    Sys.sleep(5)
    e2e_wait_for_idle(driver, timeout = 240000L)
    list(factors = sub("(?s).*Available factors: ([^\n]*).*", "\\1", information, perl = TRUE),
      itsd = .omics_session_text(driver, paste0("#", input("norm", "itsd_selection_ui"), " tbody")))
  }
  # The request that carries a chosen file is held back (a slow line) or broken (the browser's own network throttle does
  # not slow a local upload), the file is chosen as a user does, and Load is pressed at once.
  line <- function(driver, what) driver$get_js(paste0("window.msrSend = window.msrSend || XMLHttpRequest.prototype.send;",
    switch(what,
      slow = paste0(" XMLHttpRequest.prototype.send = function(body) { var request = this; if (body instanceof Blob) {",
        " setTimeout(function() { window.msrSend.call(request, body); }, 20000); } else { window.msrSend.apply(request, arguments); } };"),
      broken = paste0(" XMLHttpRequest.prototype.send = function(body) { if (body instanceof Blob) { this.abort(); return; }",
        " window.msrSend.apply(this, arguments); };"),
      whole = " XMLHttpRequest.prototype.send = window.msrSend;"), " true"))
  press_at_once <- function(driver) {
    driver$get_js("document.querySelectorAll('.shiny-notification-close').forEach(function(e){e.click();}); true")
    driver$get_js(sprintf("document.querySelector('[data-testid=%s]').click(); true", paste0(prefix, "-da-load-session")))
    said <- ""
    until <- Sys.time() + 15
    while (!grepl("still being uploaded", said, fixed = TRUE) && Sys.time() < until) {
      Sys.sleep(0.2)
      said <- .omics_session_text(driver, ".shiny-notification")
    }
    said
  }
  load_early <- function(driver, file) {
    on.exit(line(driver, "whole"))
    choose <- function() do.call(driver$upload_file,
      c(stats::setNames(list(file), input("da", "session_archive_standard")), list(wait_ = FALSE)))
    line(driver, "slow")
    choose()
    Sys.sleep(2)
    said <- press_at_once(driver)
    cat("\n---- Load pressed while the file was on its way ----\n", said, "\n")
    expect_match(said, "The file is still being uploaded", fixed = TRUE)
    Sys.sleep(30)
    e2e_wait_for_idle(driver, timeout = 240000L)
    line(driver, "broken")
    choose()
    Sys.sleep(5)
    said <- press_at_once(driver)
    cat("\n---- Load pressed after the line broke ----\n", said, "\n")
    expect_match(said, "The file is still being uploaded", fixed = TRUE)
    line(driver, "whole")
    # Opening the box again empties it, so that the same file can be chosen: without that a browser reports nothing.
    held <- driver$get_js(sprintf("var b=document.getElementById(%s); b.dispatchEvent(new MouseEvent('click', {bubbles: true})); b.files.length",
      jsonlite::toJSON(input("da", "session_archive_standard"), auto_unbox = TRUE)))
    expect_identical(as.integer(held), 0L)
    choose()
    Sys.sleep(8)
    e2e_wait_for_idle(driver, timeout = 240000L)
    said <- press_at_once(driver)
    cat("\n---- chosen again ----\n", said, "|", .omics_session_text(driver, ".modal-body"), "\n")
    # until the press has been dealt with: no such notice by then either
    e2e_wait_for_idle(driver, timeout = 240000L)
    expect_no_match(c(said, .omics_session_text(driver, ".shiny-notification")), "still being uploaded", fixed = TRUE)
  }
  load_file <- function(driver, file) {
    e2e_upload_file(driver, input("da", "session_archive_standard"), file)
    e2e_wait_for_idle(driver, timeout = 240000L)
    # A large file is still being sent when the window first falls idle; Load before it has arrived reads the project's
    # own latest export instead.
    until <- Sys.time() + 120
    while (!identical(driver$get_value(input = input("da", "session_archive_standard"))$name, basename(file))) {
      if (Sys.time() > until) stop("Timed out waiting for the chosen session file to arrive", call. = FALSE)
      Sys.sleep(0.5)
    }
    # A window that stops while loading says why in its own log.
    tryCatch({
      e2e_click_testid(driver, paste0(prefix, "-da-load-session"), timeout = 240000L)
      e2e_wait_for_idle(driver, timeout = 240000L)
    }, error = function(error) {
      cat("\n---- window log ----\n", utils::tail(utils::capture.output(print(driver$get_logs())), 150), sep = "\n")
      stop(error)
    })
    # The window reads the file before it asks, so the question can arrive after the first idle moment.
    until <- Sys.time() + 120
    repeat {
      question <- .omics_session_text(driver, ".modal-body")
      if (grepl("[[:alpha:]]", question) || Sys.time() > until) break
      Sys.sleep(1)
    }
    cat("\n---- question ----\n", question, "\n")
    for (button in c("confirm_load_session", "confirm_replace_session")) {
      driver$get_js(sprintf("var b=document.getElementById(%s); if (b) b.click(); true",
        jsonlite::toJSON(input("da", button), auto_unbox = TRUE)))
    }
    question
  }

  first <- start(labels[["first"]])
  on.exit(e2e_stop_driver(first), add = TRUE)
  e2e_with_failure_artifacts(first, labels[["first"]], {
    e2e_upload_lane_inputs(first, lane)
    e2e_click_process_import(first, omic)
    e2e_wait_for_step_status(first, omic, "setup_import", "complete", timeout = 120000L)
    design(first, lane, timeout = 180000L)
    e2e_wait_for_step_status(first, omic, "design_matrix", "complete", timeout = 180000L)
    qc_finalize(first, timeout = 120000L)
    e2e_wait_for_step_status(first, omic, "quality_control", "complete", timeout = 120000L)
    normalise(first, timeout = 240000L)
    e2e_wait_for_step_status(first, omic, "normalization", "complete", timeout = 240000L)
    pointer <- file.path(paths$first$source_dir, "filtered_session_latest.json")
    until <- Sys.time() + 300
    while (!file.exists(pointer)) {
      if (Sys.time() > until) stop("Timed out waiting for the session file", call. = FALSE)
      Sys.sleep(1)
    }
    e2e_wait_for_idle(first, timeout = 240000L)
    if (ruv) {
      seen$inputs <- lapply(restored, function(id) first$get_value(input = input("norm", id)))
      seen$summary <- e2e_read_until(function() .omics_session_text(first, paste0("#", input("norm", "ruv_design_summary"))),
        function(x) any(nzchar(x)))
    }
    cat("\n---- after export ----\n", .omics_session_text(first, ".shiny-notification"), "\n")
    if (!ruv) seen$shown <- shown(first)
    e2e_switch_workflow_tab(first, omic, "de", timeout = 240000L)
    finish(first, labels[["first"]])
    e2e_assert_no_error_notifications(first)
  })
  e2e_stop_driver(first)

  source_files <- list.files(paths$first$source_dir)
  cat("\n---- files of the exporting project ----\n", source_files, sep = "\n")
  archive <- list.files(paths$first$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)
  old <- file.path(paths$first$source_dir, paste0(prefix, "_filtered_session_data_latest.rds"))
  expect_length(archive, 1L)
  expect_true(file.exists(old))
  cat("\nSession file bytes:", file.size(archive), "; .rds bytes:", file.size(old), "\n")

  second <- start(labels[["second"]])
  on.exit(e2e_stop_driver(second), add = TRUE)
  e2e_with_failure_artifacts(second, labels[["second"]], {
    e2e_switch_workflow_tab(second, omic, "de", timeout = 240000L)
    question <- load_file(second, archive)
    expect_match(question, "records the project name")
    e2e_wait_for_step_status(second, omic, "normalization", "complete", timeout = 240000L)
    e2e_wait_for_idle(second, timeout = 240000L)
    for (step in c("setup_import", "design_matrix", "quality_control")) {
      e2e_wait_for_step_status(second, omic, step, "complete", timeout = 60000L)
    }
    notes <- e2e_read_until(function() .omics_session_text(second, ".shiny-notification"),
      function(x) any(grepl("loaded. Next: press 'Run Differential Abundance'", x)))
    cat("\n---- after load ----\n", notes, "\n")
    expect_match(notes, "loaded. Next: press 'Run Differential Abundance'")
    e2e_switch_workflow_tab(second, omic, "norm", timeout = 240000L)
    e2e_wait_for_idle(second, timeout = 240000L)
    cat("\n---- normalisation tab ----\n", .omics_session_text(second, ".tab-pane.active"), "\n")
    if (!ruv) {
      after <- e2e_read_until(function() shown(second), function(x) identical(x, seen$shown))
      cat("\n---- factors and internal standards, before and after ----\n", seen$shown$factors, "|", after$factors, "\n",
        substr(seen$shown$itsd, 1L, 400L), "\n", substr(after$itsd, 1L, 400L), "\n")
      expect_identical(after, seen$shown)
    }
    if (ruv) {
      Sys.sleep(5)
      e2e_wait_for_idle(second, timeout = 240000L)
      values <- e2e_read_until(function() lapply(restored, function(id) second$get_value(input = input("norm", id))),
        function(x) identical(x, seen$inputs))
      summary <- e2e_read_until(function() .omics_session_text(second, paste0("#", input("norm", "ruv_design_summary"))),
        function(x) identical(x, seen$summary))
      cat("\n---- RUV options and summary of the loaded tab ----\n", paste(restored, values, sep = " = "), summary, sep = "\n")
      expect_identical(values, seen$inputs)
      expect_identical(summary, seen$summary)
    }
    # The loaded tab holds the run: it can be exported again.
    e2e_click_norm_export(second, omic)
    until <- Sys.time() + 300
    while (!file.exists(file.path(paths$second$source_dir, "filtered_session_latest.json"))) {
      if (Sys.time() > until) stop("Timed out waiting for the loaded tab's export", call. = FALSE)
      Sys.sleep(1)
    }
    e2e_wait_for_idle(second, timeout = 240000L)
    e2e_assert_no_error_notifications(second)
    e2e_switch_workflow_tab(second, omic, "de", timeout = 240000L)
    finish(second, labels[["second"]])
    e2e_assert_no_error_notifications(second)

    ran <- paths[c("first", "second")]
    tables <- lapply(ran, function(p) {
      files <- list.files(p$da_output_dir, pattern = "[.]tsv$", recursive = TRUE)
      stats::setNames(tools::md5sum(file.path(p$da_output_dir, files)), files)
    })
    expect_true(length(tables$first) > 0L)
    expect_identical(names(tables$second), names(tables$first))
    expect_identical(unname(tables$second), unname(tables$first))
    steps <- lapply(ran, function(p) {
      record <- jsonlite::read_json(file.path(p$source_dir, "analysis_record.json"), simplifyVector = FALSE)
      vapply(record$steps, function(step) step$operation, "")
    })
    cat("\n---- record steps ----\n", paste(steps$first, collapse = ", "), "\n", paste(steps$second, collapse = ", "), "\n")
    expect_identical(steps$second, steps$first)

    # Its own latest export, with data, design and comparisons unchanged: said to be open already, nothing is touched.
    later <- file.path(paths$second$publication_graphs_dir, "Volcano_Plots", "later_marker.png")
    dir.create(dirname(later), recursive = TRUE, showWarnings = FALSE)
    writeLines("later", later)
    own <- list.files(paths$second$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    e2e_switch_workflow_tab(second, omic, "de", timeout = 240000L)
    second$get_js(paste0("window.__seen=[]; window.__watch=new MutationObserver(function(){",
      "document.querySelectorAll('.shiny-notification').forEach(function(e){window.__seen.push(e.textContent.trim());});});",
      "window.__watch.observe(document.body,{childList:true,subtree:true,characterData:true}); true"))
    load_file(second, own[[length(own)]])
    expect_match(as.character(second$get_js("window.__seen.join(' | ')")),
      "This analysis is already open, so there is nothing to load.", fixed = TRUE)
    second$get_js("window.__watch.disconnect(); true")
    expect_true(file.exists(later))
    e2e_wait_for_step_status(second, omic, "differential_analysis", "complete", timeout = 60000L)

    # The first window's file, over that later figure and the later differential analysis: asked, and both are set aside.
    e2e_switch_workflow_tab(second, omic, "de", timeout = 240000L)
    question <- load_file(second, archive)
    expect_match(question, "replaced_by_session_load")
    e2e_wait_for_step_status(second, omic, "differential_analysis", "pending", timeout = 240000L)
    e2e_wait_for_idle(second, timeout = 240000L)
    expect_false(file.exists(later))
    finish(second, labels[["second"]])
    e2e_assert_no_error_notifications(second)
    expect_length(list.files(e2e_project_base_dir(root, labels[["second"]]), pattern = "later_marker",
      recursive = TRUE), 1L) # the copy that was set aside; Save, Copy and the report took none
  })
  e2e_stop_driver(second)

  # What an earlier version wrote loads into an empty project. Over the finished analysis it then holds, neither another
  # project's session file nor its `.rds` is loaded, and nothing changes.
  third <- start(labels[["third"]])
  on.exit(e2e_stop_driver(third), add = TRUE)
  e2e_with_failure_artifacts(third, labels[["third"]], {
    e2e_switch_workflow_tab(third, omic, "de", timeout = 240000L)
    load_file(third, old)
    e2e_wait_for_step_status(third, omic, "normalization", "complete", timeout = 240000L)
    e2e_wait_for_idle(third, timeout = 240000L)
    cat("\n---- after the .rds load ----\n", .omics_session_text(third, ".shiny-notification"), "\n")
    finish(third, labels[["third"]])
    held <- function() {
      files <- list.files(c(paths$third$source_dir, paths$third$da_output_dir, paths$third$publication_graphs_dir),
        pattern = "[.](tab|tsv|png|pdf)$", recursive = TRUE, full.names = TRUE)
      tools::md5sum(files)
    }
    before <- held()
    for (file in c(archive, old)) {
      e2e_switch_workflow_tab(third, omic, "de", timeout = 240000L)
      # No question follows a refusal, and its notice stays ten seconds: read it as it appears.
      e2e_upload_file(third, input("da", "session_archive_standard"), file)
      until <- Sys.time() + 120
      while (!identical(third$get_value(input = input("da", "session_archive_standard"))$name, basename(file))) {
        if (Sys.time() > until) stop("Timed out waiting for the chosen session file to arrive", call. = FALSE)
        Sys.sleep(0.5)
      }
      e2e_click_testid(third, paste0(prefix, "-da-load-session"), timeout = 240000L)
      said <- ""
      until <- Sys.time() + 120
      while (!grepl("not loaded", said, fixed = TRUE) && Sys.time() < until) {
        Sys.sleep(0.2)
        said <- .omics_session_text(third, ".shiny-notification")
      }
      e2e_wait_for_idle(third, timeout = 240000L)
      cat("\n---- refused:", basename(file), "----\n", said, "\n")
      expect_match(said, if (identical(file, old)) "cannot tell whether it is this analysis" else "already holds a different one",
        fixed = TRUE)
      expect_identical(held(), before)
    }
    finish(third, labels[["third"]])
    # Last, so that it stops nothing above: the file is chosen again over a slow and a broken line.
    if (!ruv) {
      e2e_switch_workflow_tab(third, omic, "de", timeout = 240000L)
      load_early(third, archive)
    }
  })
}

test_that("E2E-G135 lipidomics: export, close, load into a new project, run: same tables and record", {
  .omics_session_journey("lipidomics", "lipid_canonical")
})

test_that("E2E-G135 metabolomics: export, close, load into a new project, run: same tables and record", {
  .omics_session_journey("metabolomics", "metab_combined")
})

test_that("E2E-G135 lipidomics with RUV: the loaded Normalization tab shows the search, exports again and runs the same", {
  .omics_session_journey("lipidomics", "lipid_canonical", ruv = TRUE)
})

test_that("E2E-G135 lipidomics with the shipped RUV choice: export, close, load into a new project, run", {
  .omics_session_journey("lipidomics", "lipid_canonical", shipped = TRUE)
})

test_that("E2E-G135 metabolomics with the shipped RUV choice: export, close, load into a new project, run", {
  .omics_session_journey("metabolomics", "metab_combined", shipped = TRUE)
})
