library(testthat)

# The app: a session is exported, the comparisons are changed and analysed, and the Summary's Copy writes the session
# file again. The application is closed and opened again: the project's own session opens, holds the comparisons last
# saved, and the analysis gives the same values. Without that Copy the refusal names a way that works.

.uxs_tables <- function(source_dir, pairs) {
  directory <- file.path(dirname(dirname(source_dir)), "results", "proteomics", "da_proteins")
  files <- sort(list.files(directory, pattern = "[.]tsv$", recursive = TRUE, full.names = TRUE))
  files <- files[vapply(basename(files), function(x) any(.uxr_pairs(x) %in% pairs), logical(1))]
  stats::setNames(unname(tools::md5sum(files)), basename(files))
}

.uxs_case <- function(lane_id, first_list, change, copy = TRUE, analyse = TRUE) {
  label <- function(x) if (length(x)) paste(x, collapse = "+") else "none"
  case_id <- paste("E2E-REFRESH", lane_id, label(first_list), label(change), if (!analyse) "listonly" else if (copy) "copied" else "nocopy",
    sep = "-")
  test_that(case_id, {
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[[lane_id]]
    limpa <- identical(lane_id, "prot_dia_limpa")
    da <- function(input) e2e_input_id("proteomics", "da", input)
    design_id <- function(input) e2e_input_id("proteomics", "design", paste0("builder-", input))
    note <- function(what, value) message(sprintf("---- %s %s: %s", case_id, what, paste(value, collapse = " ")))
    folder <- function(name) {
      root <- file.path(tempdir(), paste0(name, "-", Sys.getpid()))
      dir.create(root, recursive = TRUE, showWarnings = FALSE)
      root
    }
    root <- folder(case_id)
    paths <- e2e_proteomics_project_paths(root, case_id)
    # with every comparison removed none is compared: the run is refused (owner decision of 29 Dec 2026)
    wanted <- .uxr_pairs(change)

    start <- function(name, where, reopen = FALSE) {
      driver <- e2e_new_app_driver(case_id = name, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
      e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
      e2e_select_omics(driver, "proteomics", timeout = 60000L)
      e2e_complete_project_setup(driver, name, where, timeout = 60000L)
      if (reopen) e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
      e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
      driver
    }
    text_of <- function(driver, id) as.character(driver$get_js(sprintf(
      "var e=document.getElementById(%s); e ? e.textContent.trim() : ''", jsonlite::toJSON(id, auto_unbox = TRUE))))
    click <- function(driver, id) driver$get_js(sprintf("var b=document.getElementById(%s); if (b) b.click(); true",
      jsonlite::toJSON(id, auto_unbox = TRUE)))
    watch <- function(driver) driver$get_js(paste0("window.__seen=[]; if (!window.__watch) { window.__watch=new ",
      "MutationObserver(function(){document.querySelectorAll('.shiny-notification, .modal-body').forEach(function(e){",
      "var t=e.textContent.trim(); if(t && window.__seen.indexOf(t)<0) window.__seen.push(t);});});",
      "window.__watch.observe(document.body,{childList:true,subtree:true,characterData:true}); } true"))
    seen <- function(driver) paste(as.character(driver$get_js("window.__seen.join(' | ')")), collapse = " ")
    run_da <- function(driver) {
      e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
      e2e_click_da_run(driver, "proteomics")
      e2e_click_optional_input_id(driver, da("acknowledge_qvalue_warning"), timeout = 240000L)
      e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 600000L)
      e2e_wait_for_idle(driver, timeout = 600000L)
    }
    load <- function(driver) {
      e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
      watch(driver)
      e2e_click_da_load_session(driver, "proteomics")
      until <- Sys.time() + 300
      said <- ""
      while (!grepl("Next: (press 'Run differential abundance'|open 'Summary and report')|not opened|Error", said) && Sys.time() < until) {
        Sys.sleep(2)
        for (button in c("confirm_load_session", "confirm_replace_session")) click(driver, da(button))
        said <- seen(driver)
      }
      e2e_wait_for_idle(driver, timeout = 600000L)
      note("load said", seen(driver))
      seen(driver)
    }
    page_list <- function(driver) {
      e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
      e2e_wait_for_idle(driver, timeout = 240000L)
      shown <- text_of(driver, design_id("defined_contrasts_display"))
      note("design page list", shown)
      .uxr_pairs(shown)
    }

    made <- new.env()
    first <- start(case_id, root)
    tryCatch(e2e_with_failure_artifacts(first, case_id, {
      guiEntryInstallUniprotCache(paths)
      e2e_upload_lane_inputs(first, lane)
      if (limpa) e2e_set_input_and_idle(first, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA",
        timeout = 60000L)
      e2e_click_process_import(first, "proteomics")
      e2e_wait_for_step_status(first, "proteomics", "setup_import", "complete", timeout = 180000L)
      .uxr_design(first, lane, first_list)
      e2e_wait_for_step_status(first, "proteomics", "design_matrix", "complete", timeout = 180000L)
      if (limpa) {
        e2e_run_prot_dia_limpa_qc(first, timeout = 180000L)
        e2e_wait_for_r6_state(first, "proteomics", "peptide_count_filtered", timeout = 60000L)
        e2e_run_prot_dia_limpa_normalization_export(first, timeout = 900000L)
      } else {
        if (identical(lane_id, "prot_dia")) e2e_run_prot_dia_qc(first, timeout = 180000L) else
          e2e_run_prot_protein_qc(first, timeout = 120000L)
        e2e_wait_for_step_status(first, "proteomics", "quality_control", "complete", timeout = 180000L)
        e2e_run_prot_normalization_export(first, timeout = 900000L)
      }
      e2e_wait_for_step_status(first, "proteomics", "normalization", "complete", timeout = 900000L)
      # without a saved comparison there is no run to make before the change
      if (length(first_list)) run_da(first)
      if (!analyse) {
        # a first copy brings the session file up to the analysis: only the comparisons change after it
        e2e_switch_workflow_tab(first, "proteomics", "session_summary")
        e2e_click_summary_action(first, "proteomics", "copy_publication")
        e2e_wait_for_idle(first, timeout = 600000L)
      }

      e2e_switch_workflow_tab(first, "proteomics", "design_matrix")
      e2e_set_input_and_idle(first, design_id("main_tabs"), "Contrasts", timeout = 180000L)
      list_id <- jsonlite::toJSON(design_id("defined_contrasts_display"), auto_unbox = TRUE)
      for (i in 1:4) {
        first$get_js(sprintf("var e=document.getElementById(%s); var b=e&&e.querySelector('button'); if(b) b.click(); true",
          list_id))
        e2e_wait_for_idle(first, timeout = 180000L)
      }
      .uxr_add(first, change)
      e2e_click_input_id(first, design_id("save_results"), timeout = 180000L)
      e2e_wait_for_idle(first, timeout = 600000L)
      click(first, e2e_input_id("proteomics", "design", "confirm_design_resave"))
      Sys.sleep(3)
      e2e_wait_for_idle(first, timeout = 600000L)
      # typed afterwards and not saved: it is not part of the project
      .uxr_add(first, "WT_vs_KO"[!("WT-KO" %in% wanted)])
      if (analyse && length(wanted)) run_da(first)
      made$tables <- if (analyse && length(wanted)) .uxs_tables(paths$source_dir, wanted)
      note("tables made", names(made$tables))
      if (copy) {
        e2e_switch_workflow_tab(first, "proteomics", "session_summary")
        watch(first)
        for (action in c(if (analyse) "save_workflow_args", "copy_publication")) {
          e2e_click_summary_action(first, "proteomics", action)
          e2e_wait_for_idle(first, timeout = 600000L)
        }
        note("summary said", seen(first))
        if (!analyse) expect_match(seen(first), "Publication files copied", fixed = TRUE)
      }
    }), finally = e2e_stop_driver(first))
    if (analyse && length(wanted)) expect_true(length(made$tables) > 0L)

    again <- start(case_id, root, reopen = TRUE)
    tryCatch(e2e_with_failure_artifacts(again, paste0(case_id, "-again"), {
      said <- load(again)
      if (copy) {
        expect_match(said, "Next: (press 'Run differential abundance'|open 'Summary and report')")
        expect_identical(page_list(again), wanted)
        run_da(again)
        if (analyse) expect_identical(.uxs_tables(paths$source_dir, wanted), made$tables) else
          expect_true(length(.uxs_tables(paths$source_dir, wanted)) > 0L)
        file <- file.path(paths$source_dir, "contrast_strings.tab")
        expect_identical(.uxr_pairs(if (file.exists(file)) readLines(file) else character()),
          wanted)
      } else {
        expect_match(said, "not opened", fixed = TRUE)
        expect_match(said, "make a new, empty project and load this session there", fixed = TRUE)
        expect_false(grepl("run Quality Control", said, fixed = TRUE), info = said)
      }
    }), finally = e2e_stop_driver(again))
    if (copy) return(invisible(NULL))

    # the way the refusal names
    name <- paste0(case_id, "-empty")
    other <- folder(name)
    empty <- start(name, other)
    tryCatch(e2e_with_failure_artifacts(empty, name, {
      project <- e2e_proteomics_project_paths(other, name)
      guiEntryInstallUniprotCache(project)
      # (the test app's file box cannot hand over an archive: the file and its pointer are put in the folder)
      file.copy(c(list.files(paths$source_dir, "[.]msdia[.]tar$", full.names = TRUE),
        file.path(paths$source_dir, "filtered_session_latest.json")), project$source_dir)
      expect_match(load(empty), "Next: (press 'Run differential abundance'|open 'Summary and report')")
    }), finally = e2e_stop_driver(empty))
  })
}

# the four import routes: exported with one comparison, the other direction saved and analysed
for (lane_id in c("prot_dia", "prot_dia_limpa", "prot_tmt", "prot_lfq")) .uxs_case(lane_id, "KO_vs_WT", "WT_vs_KO")
# exported without comparisons, one added
.uxs_case("prot_dia", character(0), "WT_vs_KO")
# closed without Copy; the second with every comparison removed
.uxs_case("prot_dia", "KO_vs_WT", "WT_vs_KO", copy = FALSE)
.uxs_case("prot_dia", "KO_vs_WT", character(0), copy = FALSE)
# the other direction saved and copied without analysing again
.uxs_case("prot_dia", "KO_vs_WT", "WT_vs_KO", analyse = FALSE)
