library(testthat)

# The export and copy buttons in the running app (DIA, DIA limpa, MaxQuant LFQ, TMT, lipidomics): what the page says and what is on disk.
# Lines starting `UXF` are the page's own texts.

.uxf_notes <- function(driver) {
  driver$get_js(paste0("Array.from(document.querySelectorAll('.shiny-notification'))",
    ".map(function(n){return n.textContent.replace(/\\s+/g,' ').trim();}).join(' || ')"))
}

.uxf_wait_note <- function(driver, text, timeout = 120000L) {
  e2e_wait_for_js(driver, sprintf(
    "Array.from(document.querySelectorAll('.shiny-notification')).some(function(n){return (n.textContent||'').indexOf(%s)!==-1;})",
    jsonlite::toJSON(text, auto_unbox = TRUE)), timeout = timeout)
  cat("UXF note:", .uxf_notes(driver), "\n")
  driver$run_js("document.querySelectorAll('.shiny-notification').forEach(function(n){n.remove();});")
}

.uxf_copy_status <- function(driver, omic, text, timeout = 120000L) {
  id <- e2e_input_id(omic, "summary", "copy_status")
  read <- function() driver$get_js(sprintf("(document.getElementById(%s)||{}).textContent",
    jsonlite::toJSON(id, auto_unbox = TRUE)))
  # A wait that times out says what the status line and the notices last read.
  tryCatch(e2e_wait_for_js(driver, sprintf("(document.getElementById(%s)||{}).textContent && document.getElementById(%s).textContent.indexOf(%s)!==-1",
    jsonlite::toJSON(id, auto_unbox = TRUE), jsonlite::toJSON(id, auto_unbox = TRUE),
    jsonlite::toJSON(text, auto_unbox = TRUE)), timeout = timeout), error = function(e) {
    b <- paste0("[data-testid='", c(proteomics = "prot", lipidomics = "lipid", metabolomics = "metab")[[omic]], "-summary-copy-publication']")
    cat("DIAG button:", driver$get_js(sprintf("(function(){var e=document.querySelector(%s);return e?[e.className,e.disabled,Shiny.shinyapp.$inputValues[e.id+':shiny.action']].join(' / '):'none'})()", jsonlite::toJSON(b, auto_unbox = TRUE))), "| busy:", driver$get_js("document.documentElement.className"), "| modal:", driver$get_js("(document.querySelector('.modal-content')||{}).textContent||''"), "\n")
    cat("DIAG clicks:", paste(driver$get_js("JSON.stringify(window.msrDiag||null)"), collapse = " "), "\n")
    logs <- as.data.frame(driver$get_logs())
    cat(grep("DIAGCOPY|Error|Warning", logs$message, value = TRUE), sep = "\n")
    cat("UXF", omic, "wanted:", text, "| last status:", paste(read(), collapse = " "), "| notices:", paste(.uxf_notes(driver), collapse = " "), "\n")
    stop(e)
  })
  status <- read()
  cat("UXF", omic, "copy status:", status, "\n")
  status
}

# Whether the page still shows the line under an Export button.
.uxf_line_stands <- function(driver, omic, button) {
  id <- e2e_input_id(omic, "norm", paste0(button, "_blocked"))
  grepl("Nothing was exported", paste(driver$get_js(sprintf("(document.getElementById(%s)||{}).textContent",
    jsonlite::toJSON(id, auto_unbox = TRUE))), collapse = ""), fixed = TRUE)
}

# The line under an Export button, as the page shows it.
.uxf_line <- function(driver, omic, button) {
  id <- e2e_input_id(omic, "norm", paste0(button, "_blocked"))
  read <- function() paste(driver$get_js(sprintf("(document.getElementById(%s)||{}).textContent",
    jsonlite::toJSON(id, auto_unbox = TRUE))), collapse = "")
  text <- e2e_read_until(read, function(x) grepl("Nothing was exported", x, fixed = TRUE), 60000L)
  cat("UXF", omic, "line under Export:", text, "\n")
  text
}

.uxf_start <- function(case_id, omic, envir = parent.frame()) {
  project_root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(project_root, recursive = TRUE, showWarnings = FALSE)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver), envir = envir)
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, assert_digest = TRUE, timeout = 60000L)
  e2e_complete_project_setup(driver, case_id, project_root, timeout = 60000L)
  list(driver = driver, root = project_root, base = e2e_project_base_dir(project_root, case_id))
}

.uxf_round <- new.env()
.uxf_round$n <- 0L

.uxf_proteomics_lane <- function(lane_id) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  case_id <- paste0("UXF-", lane_id, "-r", .uxf_round$n <- .uxf_round$n + 1L)
  app <- .uxf_start(case_id, "proteomics")
  driver <- app$driver
  paths <- e2e_proteomics_project_paths(app$root, case_id)
  paths$protein_qc_dir <- file.path(paths$results_dir, "protein_qc")
  paths$publication_graphs_dir <- file.path(paths$results_dir, "publication_graphs")
  norm <- function(input) e2e_input_id("proteomics", "norm", input)
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(driver, lane)
    if (identical(lane_id, "prot_dia_limpa")) e2e_set_input_and_idle(driver,
      e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
    e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
    if (identical(lane_id, "prot_dia_limpa")) {
      e2e_run_prot_dia_limpa_qc(driver, timeout = 180000L)
      e2e_wait_for_r6_state(driver, "proteomics", "peptide_count_filtered", timeout = 60000L)
    } else {
      if (identical(lane_id, "prot_dia")) e2e_run_prot_dia_qc(driver, timeout = 180000L) else
        e2e_run_prot_protein_qc(driver, timeout = 120000L)
      e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
    }

    e2e_switch_workflow_tab(driver, "proteomics", "normalization")
    e2e_wait_for_selector(driver, "prot-tab-normalization", timeout = 60000L)
    e2e_choose_ruv_design(driver, "proteomics", "none", timeout = 120000L)
    e2e_click_testid(driver, "prot-norm-run", timeout = 120000L)
    # DIA_LIMPA saves no 'normalized' state (as test-e2e-proteomics-dia-limpa.R, which waits on none).
    if (!identical(lane_id, "prot_dia_limpa")) e2e_wait_for_r6_state(driver, "proteomics", "normalized",
      timeout = 240000L)
    e2e_set_input_and_idle(driver, norm("norm_qc_tabs"), "Correlation Filtering", timeout = 240000L)

    # Too early: the S4 download and the session export name the step.
    early <- tryCatch(e2e_get_download(driver, norm("export_s4_compatibility")), error = function(e) e)
    expect_s3_class(early, "error")
    expect_no_error(.uxf_wait_note(driver, "Press 'Apply Correlation Filter' or 'Skip the correlation filter"))

    e2e_click_input_id(driver, norm("export_filtered_session"), timeout = 120000L)
    expect_match(.uxf_line(driver, "proteomics", "export_filtered_session"), "has not been applied or skipped", fixed = TRUE)

    e2e_click_input_id(driver, norm("skip_correlation_filter"), timeout = 120000L)
    e2e_wait_for_r6_state(driver, "proteomics", "correlation_filtered", timeout = 120000L)
    e2e_wait_for_idle(driver, timeout = 120000L)

    # The S4 file, downloaded and read back.
    file <- e2e_get_download(driver, norm("export_s4_compatibility"),
      artifact_dir = e2e_case_artifact_dir(case_id), filename = "final_s4.RDS")
    object <- readRDS(file)
    expect_true(isS4(object))
    expect_true(methods::validObject(object))
    table <- as.data.frame(object@protein_quant_table)
    written <- utils::read.delim(file.path(paths$protein_qc_dir, "normalised_results_cln_with_replicates.tsv"),
      check.names = FALSE)
    samples <- intersect(names(table)[vapply(table, is.numeric, logical(1))], names(written))
    expect_gt(length(samples), 0L)
    id <- object@protein_id_column
    rows <- match(table[[id]], written[[id]])
    expect_false(anyNA(rows))
    expect_equal(as.matrix(table[, samples]), as.matrix(written[rows, samples]), ignore_attr = TRUE)
    cat("UXF", lane_id, "S4 file:", class(object)[[1L]], nrow(table), "proteins,", length(samples), "samples\n")

    # The session export button is never pressed, nor its file loaded: the copy must work without it.
    pointer <- file.path(paths$source_dir, "filtered_session_latest.json")
    expect_false(file.exists(pointer))
    e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
    e2e_wait_for_selector(driver, "prot-tab-da", timeout = 240000L)
    e2e_click_da_run(driver, "proteomics")
    e2e_click_optional_input_id(driver, e2e_input_id("proteomics", "da", "acknowledge_qvalue_warning"), timeout = 240000L)
    e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 240000L)

    e2e_switch_workflow_tab(driver, "proteomics", "session_summary")
    e2e_wait_for_selector(driver, "prot-tab-session-summary", timeout = 120000L)
    e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "summary", "experiment_label"), case_id, timeout = 60000L)
    # DIA: the project holds an earlier template with the withdrawn findings; other lanes use the stub.
    template <- file.path(app$base, "scripts", "proteomics", lane$report_template)
    if (identical(lane_id, "prot_dia")) {
      dir.create(dirname(template), recursive = TRUE, showWarnings = FALSE)
      writeLines("- Upregulated processes included cellular stress response", template)
    } else e2e_seed_report_template(lane, app$base)
    e2e_click_summary_action(driver, "proteomics", "save_workflow_args")
    e2e_wait_for_idle(driver, timeout = 240000L)
    # LFQ: a file of the session export cannot be written; the copy goes on, names the session file and blocks nothing.
    if (identical(lane_id, "prot_lfq")) {
      blocked <- file.path(paths$source_dir, "filtered_session_summary.txt")
      dir.create(blocked)
      for (press in 1:2) {
        e2e_click_summary_action(driver, "proteomics", "copy_publication")
        status <- .uxf_copy_status(driver, "proteomics", "could not be copied", timeout = 240000L)
        expect_match(status, "Session file to reopen this analysis", fixed = TRUE)
        expect_false(grepl("pending", paste(status, .uxf_notes(driver)), fixed = TRUE))
      }
      expect_false(file.exists(pointer))
      unlink(blocked, recursive = TRUE)
    }
    e2e_click_summary_action(driver, "proteomics", "copy_publication")
    status <- .uxf_copy_status(driver, "proteomics", "successfully", timeout = 240000L)
    expect_match(status, "Files copied to publication directory successfully [OK]", fixed = TRUE)
    expect_true(file.exists(pointer))
    expect_true(file.exists(file.path(paths$results_summary_dir, "Publication_tables", "filtered_session.msdia.tar")))
    expect_false(dir.exists(file.path(paths$publication_graphs_dir, "Heatmap")))
    expect_true(dir.exists(file.path(paths$results_summary_dir, "Publication_figures", "Volcano_Plots")))

    e2e_click_summary_action(driver, "proteomics", "generate_report")
    e2e_wait_for_selector(driver, "prot-summary-download-report", timeout = 240000L)
    report <- e2e_get_download(driver, e2e_input_id("proteomics", "summary", "download_report"),
      artifact_dir = e2e_case_artifact_dir(case_id), filename = paste0("downloaded-", lane$report_template))
    e2e_assert_file_nonempty(report)
    cat("UXF", lane_id, "report:", basename(report), file.size(report), "bytes\n")
    # A second copy moves that report to the backup folder: the button goes and the page asks for the report again.
    shown <- function() isTRUE(driver$get_js(paste0("(function(){ var e = document.querySelector(",
      "\"[data-testid='prot-summary-download-report']\"); return !!(e && e.offsetParent !== null); })()")))
    expect_true(e2e_read_until(shown, isTRUE))
    driver$run_js(r"---((function(){ var q="[data-testid='prot-summary-copy-publication']"; var b=document.querySelector(q); window.msrBtn=b; window.msrDiag=[['before', b.className, b.disabled, Shiny.shinyapp.$inputValues[b.id+':shiny.action'], document.documentElement.className]];
 window.addEventListener('click', function(e){ var t=e.target.closest('.action-button'); if(t) msrDiag.push(['click', t.id, t.className, t.disabled, t===window.msrBtn]); }, true);
 document.addEventListener('click', function(e){ msrDiag.push(['bubbled', e.defaultPrevented]); });
 jQuery(document).on('shiny:inputchanged', function(e){ if(/copy_to/.test(e.name)) msrDiag.push(['sent', e.value]); }); })())---")
    e2e_click_summary_action(driver, "proteomics", "copy_publication")
    cat("DIAG after second click", format(Sys.time(), "%H:%M:%OS2"), driver$get_js(r"---((function(){ return JSON.stringify([msrDiag, msrBtn===document.querySelector("[data-testid='prot-summary-copy-publication']"), msrBtn.isConnected]); })())---"), "\n")
    status <- .uxf_copy_status(driver, "proteomics", "Generate the report again", timeout = 120000L)
    cat("UXF", lane_id, "second copy:", status, "\n")
    expect_match(status, "backup folder of the earlier results", fixed = TRUE)
    e2e_wait_for_idle(driver, timeout = 240000L)
    expect_false(e2e_read_until(shown, isFALSE))
    e2e_click_summary_action(driver, "proteomics", "generate_report")
    e2e_wait_for_selector(driver, "prot-summary-download-report", timeout = 240000L)
    deadline <- Sys.time() + 240
    while (!shown() && Sys.time() < deadline) Sys.sleep(1)
    expect_true(shown())
    # the request for a new report goes once that report is made
    expect_no_match(.uxf_copy_status(driver, "proteomics", "backup folder", timeout = 60000L), "Generate the report again",
      fixed = TRUE)
    again <- e2e_get_download(driver, e2e_input_id("proteomics", "summary", "download_report"),
      artifact_dir = e2e_case_artifact_dir(case_id), filename = paste0("again-", lane$report_template))
    e2e_assert_file_nonempty(again)
    if (identical(lane_id, "prot_dia")) {
      earlier <- paste0(tools::file_path_sans_ext(template), "_earlier.rmd")
      expect_true(file.exists(earlier))
      expect_false(any(grepl("cellular stress response", readLines(template))))
      kept <- e2e_read_until(function() .uxf_notes(driver), "Your earlier file is kept as")
      cat("UXF page notes:", kept, "\n")
      expect_true(grepl("Your earlier file is kept as", kept, fixed = TRUE))
      # The export button says where the session file is.
      e2e_switch_workflow_tab(driver, "proteomics", "normalization")
      e2e_click_norm_export(driver, "proteomics")
      expect_no_error(.uxf_wait_note(driver, "to continue later, open this project"))
      # A Save after the export writes the settings file again; the session still opens in its own project.
      e2e_switch_workflow_tab(driver, "proteomics", "session_summary")
      e2e_click_summary_action(driver, "proteomics", "save_workflow_args")
      e2e_wait_for_idle(driver, timeout = 240000L)
      e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
      e2e_click_da_load_session(driver, "proteomics")
      e2e_wait_for_idle(driver, timeout = 240000L)
      # until the load has ended, either way
      loaded <- e2e_read_until(function() .uxf_notes(driver),
        function(x) grepl("Next: (press 'Run differential abundance'|open 'Summary and report')|Error loading session", x), 240000L)
      cat("UXF after load:", loaded, "\n")
      expect_false(grepl("Error loading session", loaded, fixed = TRUE))
      e2e_switch_workflow_tab(driver, "proteomics", "session_summary")
    }

    # Something really missing is named.
    unlink(file.path(paths$publication_graphs_dir, "NumSigDaMolecules"), recursive = TRUE)
    e2e_click_summary_action(driver, "proteomics", "copy_publication")
    status <- .uxf_copy_status(driver, "proteomics", "could not be copied", timeout = 240000L)
    expect_match(status, "Num Sig DA Molecules", fixed = TRUE)
  })
}


for (round in 1:3) test_that(paste("UXF MaxQuant LFQ round", round), {
  .uxf_proteomics_lane("prot_lfq")
})
