# Used by test-e2e-ux-fix2-designio-h-*.R. A proteomics session loaded into an EMPTY project gives a report with the
# tables of the project it came from, and copies its results; opened a second time it does the same. Real templates.
# Based on the session lane's journey (run 51836379670).

.plr_text <- function(driver, selector) as.character(driver$get_js(sprintf(
  "Array.from(document.querySelectorAll(%s)).map(function(e){return e.innerText;}).join(' | ')",
  jsonlite::toJSON(selector, auto_unbox = TRUE))))

.plr_parts <- c("RUV sentence" = "RUV|[Uu]nwanted variation|unwanted factor|Batch Effect Correction",
  formula = "formula", "degrees of freedom" = "[Dd]egrees of freedom",
  cutoff = "Differentially (abundant|expressed).*(were|was)|q-value (threshold|cut)|FDR.*(below|threshold|<)",
  "software version" = "MultiScholaR [0-9]")

plr_journey <- function(lane_id) {
  skip_if_no_e2e_browser()
  testthat::skip_if_not_installed("officer")
  lane <- read_e2e_manifest()[[lane_id]]
  limpa <- identical(lane_id, "prot_dia_limpa")
  root <- file.path(tempdir(), paste0("PLR-", lane_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  labels <- c(a = paste0("PLR-", lane_id, "-a"), b = paste0("PLR-", lane_id, "-b"), c = paste0("PLR-", lane_id, "-c"))
  paths <- lapply(labels, function(label) e2e_proteomics_project_paths(root, label))
  report <- e2e_run_prot_summary_report
  environment(report) <- list2env(list(e2e_seed_report_template = function(...) invisible(NULL)),
    parent = environment(report))
  da <- function(input) e2e_input_id("proteomics", "da", input)
  start <- function(label, reopen = FALSE, suffix = "") {
    driver <- e2e_new_app_driver(case_id = paste0(label, suffix), launch_surface = "run_app", timeout = 60000L,
      load_timeout = 180000L)
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, label, root, timeout = 60000L)
    if (reopen) e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    driver
  }
  # Printed as the window goes, so that a failure names its step and what the page held then.
  step <- function(driver, what) cat("\nSTEP |", format(Sys.time(), "%H:%M:%S"), "|", what, "|", as.character(tryCatch(
    driver$get_js(paste0("document.documentElement.className + ' | recalculating: ' + Array.from(document.querySelectorAll(",
      "'.recalculating')).map(function(e){return e.id;}).join(' ') + ' | progress: ' + Array.from(document.querySelectorAll(",
      "'.shiny-progress-notification')).map(function(e){return e.textContent.trim();}).join(' / ')")),
    error = function(e) conditionMessage(e))), "\n")
  # The one place that says what a Copy should tell, per project. The project the session was made in ("a") holds every
  # file. A session loaded into an empty project ("b") lacks the note of which table the filter figure belongs to, so that
  # one figure is left out and named. (With limpa the sentence speaks of "an earlier version", which is not so here.)
  # When the session carries the note, "b" gets the sentence of "a": change the next line only.
  complete_copy <- "a"
  copy_notice_is_expected <- function(notices, key) {
    notices <- trimws(as.character(notices))
    said <- paste(notices, collapse = " | ")
    if (key %in% complete_copy) return(expect_true("Publication files copied" %in% notices, info = said))
    start <- sprintf("The copy is incomplete. 1 file could not be copied: Correlation Filtered Plots (%s in %s). ",
      if (limpa) "12_samplecorr_filtered_combined_plots.png" else "12_correlation_filtered_combined_plots.png",
      file.path(paths[[key]]$results_summary_dir, "QC_figures"))
    found <- if (limpa) {
      startsWith(notices, paste0(start, "This project was made with an earlier version, which did not record which ",
        "table the figure belongs to. The figure is in ")) &
        endsWith(notices, "Check that it belongs to this analysis before using it.")
    } else notices == paste0(start, "To include it, apply or skip the correlation filter again on the Normalisation ",
      "tab, then run the differential analysis again.")
    expect_true(any(found), info = said)
  }
  finish <- function(driver, key) {
    label <- labels[[key]]
    step(driver, "differential analysis")
    e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
    e2e_click_da_run(driver, "proteomics")
    e2e_click_optional_input_id(driver, da("acknowledge_qvalue_warning"), timeout = 240000L)
    e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 600000L)
    step(driver, "analysis done; waiting for the page to be idle")
    e2e_wait_for_idle(driver, timeout = 600000L)
    step(driver, "report")
    report(driver, lane = lane, project_base_dir = e2e_project_base_dir(root, label), experiment_label = label,
      case_id = paste0(label, "-report"), description = "load journey", timeout = 600000L)
    # Every report the app wrote (the main report and the supplementary record), each named once.
    found <- list.files(file.path(e2e_project_base_dir(root, label), "results_summary"), "[.]docx$",
      full.names = TRUE, recursive = TRUE)
    if (!length(found)) stop("no report .docx in ", label)
    # an earlier run of the same project keeps its own copy: the newest of each name is read
    found <- found[order(file.mtime(found), decreasing = TRUE)]
    found <- found[!duplicated(basename(found))]
    found <- found[order(gsub(label, "", basename(found)))]
    cat("\n---- report files, ", label, " ----", basename(found), sep = "\n  ")
    lines <- unlist(lapply(found, function(file) {
      body <- officer::docx_summary(officer::read_docx(file))
      trimws(body$text[!is.na(body$text) & nzchar(trimws(body$text))])
    }))
    cells <- unlist(lapply(found, function(file) {
      body <- officer::docx_summary(officer::read_docx(file))
      body <- body[body$content_type == "table cell", ]
      trimws(body$text[!is.na(body$text) & nzchar(trimws(body$text))])
    }))
    clean <- function(x) gsub("[0-9]{4}-[0-9]{2}-[0-9]{2}([ T][0-9:]+([.][0-9]+)?([+][0-9]{4}|Z)?)?", "<date>",
      gsub(paste(labels, collapse = "|"), "<project>", x))
    lines <- gsub(paste(labels, collapse = "|"), "<project>", lines)
    lines <- gsub("[0-9]{4}-[0-9]{2}-[0-9]{2}([ T][0-9:]+)?", "<date>", lines)
    lines <- gsub("/[^ ]*/", "<dir>/", lines)
    out <- paths[[key]]$da_output_dir
    files <- list.files(out, pattern = "[.](tsv|csv)$", recursive = TRUE)
    # The report's steps end with the session export; Copy is off while that runs, and a click on a button that is off
    # is lost.
    e2e_wait_for_js(driver, paste0("(function(){var b=document.querySelector('[data-testid=\"prot-summary-copy-publication\"]');",
      " return !!b && !b.disabled && !b.classList.contains('disabled');})()"), timeout = 240000L)
    # What the page holds at the press, printed: the button, its reason, any open window, and the files already copied.
    look <- function(when) {
      cat("\n---- at", when, "----\n", as.character(driver$get_js(paste0("(function(){",
        "var b=document.querySelector('[data-testid=\"prot-summary-copy-publication\"]');",
        "var w=b && document.querySelector('[data-omic-why=\"'+b.id+'\"]');",
        "var t=function(s){return Array.from(document.querySelectorAll(s)).map(function(e){return e.textContent.trim();}).join(' / ');};",
        "return JSON.stringify({disabled: b && (b.disabled || b.classList.contains('disabled')), shown: b && b.offsetParent!==null,",
        " why: w && w.textContent, bar: t('[id$=\"summary-bar_status\"]'), part: t('[id$=\"summary-part_copy\"]'),",
        " modal: t('.modal-body'), progress: t('.shiny-progress-notification'), busy: document.documentElement.className});})()"))), "\n")
      tar <- list.files(file.path(e2e_project_base_dir(root, label), "results_summary"), "[.]msdia[.]tar$|^design_matrix",
        recursive = TRUE, full.names = TRUE)
      cat(sprintf("%s  %s", format(file.mtime(tar), "%H:%M:%OS3"), basename(tar)), sep = "\n")
    }
    look("the press")
    # no earlier notice stands, and every notice from before the press is kept: one stays a few seconds only
    driver$run_js("document.querySelectorAll('.shiny-notification').forEach(function(e){e.remove();});")
    e2e_note_notices(driver)
    e2e_click_summary_action(driver, "proteomics", "copy_publication")
    said <- ""
    until <- Sys.time() + 180
    while (!grepl("Copy error|copied", said, ignore.case = TRUE) && Sys.time() < until) {
      Sys.sleep(2)
      said <- paste(c(unlist(driver$get_js("window.__noted || []")), .plr_text(driver, ".shiny-notification")),
        collapse = " | ")
    }
    cat("\n---- copy, ", label, " ----\n", said, "\n")
    look("after the press")
    status <- as.character(driver$get_js(sprintf("(document.getElementById('%s')||{}).textContent",
      e2e_input_id("proteomics", "summary", "copy_status"))))
    cat("\n---- copy status on the page ----\n", status, "\n")
    # The report's steps made a first copy, so this one says it is a second.
    expect_match(status, "Copied again: [0-9]+ files")
    copy_notice_is_expected(c(unlist(driver$get_js("window.__noted || []")), .plr_text(driver, ".shiny-notification")), key)
    if (grepl("Copy error", said, fixed = TRUE) || !grepl("copied", said, ignore.case = TRUE)) {
      stop("copy did not succeed: ", substr(said, 1L, 500L))
    }
    design <- list.files(e2e_project_base_dir(root, label), "^design_matrix[.]tab$", recursive = TRUE, full.names = TRUE)
    design <- design[grepl("Study_report", design, fixed = TRUE)]
    if (!length(design)) stop("no published design table in ", label)
    design <- utils::read.delim(design[[1L]], colClasses = "character")
    list(lines = lines, cells = sort(clean(cells)), design = sort(paste(design$Run, design$group, sep = "=")),
      tables = stats::setNames(unname(tools::md5sum(file.path(out, files))), files))
  }
  load_session <- function(driver, file) {
    e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
    e2e_wait_for_selector(driver, "prot-tab-da", timeout = 240000L)
    if (!is.null(file)) {
      e2e_upload_file(driver, da("session_archive_standard"), file)
      until <- Sys.time() + 120
      while (!identical(driver$get_value(input = da("session_archive_standard"))$name, basename(file))) {
        if (Sys.time() > until) stop("the chosen session file did not arrive")
        Sys.sleep(0.5)
      }
    }
    driver$get_js(paste0("window.__seen=[]; new MutationObserver(function(){document.querySelectorAll(",
      "'.shiny-notification-content-text,.shiny-notification-message,.shiny-progress-notification,.modal-body').forEach(",
      "function(e){var t=e.innerText.trim(); if(t && window.__seen.indexOf(t)<0) window.__seen.push(t);});}).observe(",
      "document.body,{childList:true,subtree:true,characterData:true}); true"))
    e2e_click_da_load_session(driver, "proteomics")
    said <- ""
    until <- Sys.time() + 600
    loaded <- "Session loaded successfully|Next: (press 'Run differential abundance'|open 'Summary and report')"
    # every window here loads results that match what it holds
    wanted <- "Its differential abundance results are shown. Next: open 'Summary and report'."
    while (!grepl(loaded, said) && !grepl("Load error|Error loading|Failed to load", said) && Sys.time() < until) {
      Sys.sleep(1)
      modal <- .plr_text(driver, ".modal-body")
      if (nzchar(trimws(modal))) cat("\n---- question or modal ----\n", modal, "\n")
      for (button in c("confirm_load_session", "confirm_replace_session")) driver$get_js(sprintf(
        "var b=document.getElementById(%s); if (b) b.click(); true", jsonlite::toJSON(da(button), auto_unbox = TRUE)))
      said <- as.character(driver$get_js("window.__seen.join('\\n~ ')"))
    }
    cat("\n---- said ----\n", said, "\n")
    cat("\n---- everything shown ----", as.character(driver$get_js("window.__seen.join('\\n~ ')")), sep = "\n")
    if (!grepl(loaded, said)) {
      log <- as.character(unlist(driver$get_logs()$message))
      cat("\n---- app log ----", utils::tail(grep("LOAD|[Ee]rror|[Ww]arn|session", log, value = TRUE), 60), sep = "\n")
    }
    if (!grepl(loaded, said)) stop("the load did not finish: ", said)
    if (!grepl(wanted, said, fixed = TRUE)) stop("the load message does not say '", wanted, "': ", said)
    e2e_wait_for_idle(driver, timeout = 600000L)
  }
  differences <- character()
  judge <- function(what, same) if (!isTRUE(same)) differences <<- c(differences, what)
  compare <- function(run, without, what) {
    cat("\n---- ", what, ": report lines ", length(run$lines), " (without a load ", length(without$lines), ") ----\n", sep = "")
    cat("only without a load:", setdiff(without$lines, run$lines), sep = "\n  ")
    cat("\nonly after the load:", setdiff(run$lines, without$lines), sep = "\n  ")
    counted <- function(x) { n <- table(x); paste0(names(n), " [", as.integer(n), "]") }
    cat("\ncells only without a load:", setdiff(counted(without$cells), counted(run$cells)), sep = "\n  ")
    cat("\ncells only after the load:", setdiff(counted(run$cells), counted(without$cells)), sep = "\n  ")
    for (part in c("cells", "design")) {
      same <- length(without[[part]]) > 0L && identical(run[[part]], without[[part]])
      cat("\nCOMPARED |", what, "|", part, "| entries:", length(without[[part]]), "| identical:", same, "\n")
      judge(paste(what, part), same)
    }
    # The proteins retained after RUV-III, as the report's sentence states them (the limpa route has its own words).
    # (With the factors in the model the sentence says "missing values were cleaned up".)
    retained <- function(x) unlist(regmatches(x$lines,
      gregexpr("missing values were cleaned up, [0-9,]+ proteins? remained", x$lines)))
    cat("\nCOMPARED |", what, "| retained after RUV | without a load:", retained(without), "| after the load:", retained(run), "\n")
    judge(paste(what, "retained-after-RUV sentence"), identical(retained(run), retained(without)) &&
      (limpa || length(retained(without)) > 0L))
    same <- length(without$tables) > 0L && identical(run$tables, without$tables)
    cat("\nCOMPARED |", what, "| result tables | files:", length(without$tables), "| identical:", same, "\n")
    judge(paste(what, "result tables"), same)
  }
  window <- function(label, suffix, reopen, code) {
    driver <- start(label, reopen, suffix)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    tryCatch(e2e_with_failure_artifacts(driver, paste0(label, suffix), code(driver)), error = function(e) {
      cat("\nWINDOW FAILED |", label, suffix, "|", conditionMessage(e), "\n")
      step(driver, "at the failure")
      cat("call:", paste(deparse(conditionCall(e)), collapse = " "), "\n")
      log <- as.character(unlist(driver$get_logs()$message))
      cat("---- app log ----", substr(utils::tail(grep("Design matrix file|[Ee]rror|conflict", log, value = TRUE), 40), 1L,
        400L), sep = "\n")
      differences <<- c(differences, paste("window failed:", label, suffix))
    })
  }

  without <- NULL
  window(labels[["a"]], "", FALSE, function(driver) {
    e2e_assert_project_dirs_exist(paths$a)
    guiEntryInstallUniprotCache(paths$a)
    e2e_upload_lane_inputs(driver, lane)
    if (limpa) e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
    e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
    if (limpa) {
      e2e_run_prot_dia_limpa_qc(driver, timeout = 180000L)
      e2e_wait_for_r6_state(driver, "proteomics", "peptide_count_filtered", timeout = 60000L)
      step(driver, "normalisation and export")
      e2e_run_prot_dia_limpa_normalization_export(driver, timeout = 900000L)
    } else {
      if (identical(lane_id, "prot_dia")) e2e_run_prot_dia_qc(driver, timeout = 180000L) else
        e2e_run_prot_protein_qc(driver, timeout = 120000L)
      e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
      # With RUV. The approach of earlier versions is no longer offered on the page; this is the recommended one, with
      # one factor typed, because on this small lane the estimate finds none.
      e2e_run_prot_normalization_export(driver, timeout = 900000L, ruv_design = "groups_all_features", ruv_k = 1)
    }
    e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 900000L)
    step(driver, "normalisation done")
    without <<- finish(driver, "a")
  })
  expect_false(is.null(without))
  if (is.null(without)) return(invisible(NULL))
  cat("\n---- report without a load ----", grep("RUV|[Uu]nwanted|formula|[Dd]egrees of freedom|MultiScholaR|q-value|threshold",
    without$lines, value = TRUE), sep = "\n")
  source <- paths$a$source_dir
  cat("\n---- A's session folder ----", list.files(source), sep = "\n  ")
  # The test chooser hands the loader a temporary name, not the file's own, so the empty project takes the archive and
  # its pointer in its session folder and Load reads it without a choice.
  archive <- list.files(source, "[.]msdia[.]tar$", full.names = TRUE)
  archive <- archive[which.max(file.mtime(archive))]
  pointer <- file.path(source, "filtered_session_latest.json")
  if (!length(archive) || !file.exists(pointer)) {
    differences <- c(differences, "no archive or pointer")
  } else {
    window(labels[["a"]], "-own", TRUE, function(driver) {
      load_session(driver, NULL)
      compare(finish(driver, "a"), without, "own project reopened")
    })
    window(labels[["b"]], "", FALSE, function(driver) {
      guiEntryInstallUniprotCache(paths$b)
      dir.create(paths$b$source_dir, recursive = TRUE, showWarnings = FALSE)
      # The archive the pointer names now: the window above writes a newer one and moves the pointer to it.
      archive <- file.path(source, jsonlite::read_json(pointer)$archive)
      if (!all(file.copy(c(archive, pointer), paths$b$source_dir))) stop("the session file was not copied")
      load_session(driver, NULL)
      compare(finish(driver, "b"), without, "session into an empty project")
    })
    window(labels[["b"]], "-again", TRUE, function(driver) {
      load_session(driver, NULL)
      compare(finish(driver, "b"), without, "the same session opened a second time")
    })
  }
  expect_identical(differences, character())
}
