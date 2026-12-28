# Audit probe: the order of run, Design save and session export, then a load in a new window. Prints "AUJ ..." lines.
aujF <- c(f0 = "~ 0 + group", f1 = "~ -1 + group", f2 = "~ group + 0")
aujJourney <- function(omic, name, steps, expected) {
  skip_if_no_e2e_browser()
  here <- new.env(parent = globalenv())
  for (e in parse(testthat::test_path("test-ux-fix2-session-d-folder-e2e.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) {
    environment_fix <- eval(e, environment())
  }
  prot <- identical(omic, "proteomics")
  tabs <- if (prot) c(design = "design_matrix", norm = "normalization", da = "differential_expression", summary = "session_summary") else
    c(design = "design", norm = "norm", da = "de", summary = "summary")
  da_step <- if (prot) "differential_expression" else "differential_analysis"
  lane <- read_e2e_manifest()[[if (prot) "prot_dia" else "lipid_canonical"]]
  label <- paste0("AUJ-", name)
  root <- file.path(tempdir(), paste0(label, "-", Sys.getpid())); dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- if (prot) e2e_proteomics_project_paths(root, label) else e2e_lipidomics_project_paths(root, label)
  input <- function(tab, id) e2e_input_id(omic, tab, id)
  tell <- function(...) message("AUJ ", omic, " ", name, " | ", ...)
  config <- function() paste(grep("formula", readLines(file.path(paths$source_dir, "config.ini"), warn = FALSE), value = TRUE), collapse = " ; ")
  notes <- function(d) gsub("\\s+", " ", as.character(d$get_js("Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' // ')")))
  latest <- function() { f <- file.path(paths$source_dir, "filtered_session_latest.json"); if (file.exists(f)) unname(tools::md5sum(f)) else "" }
  tab <- function(d, t) { e2e_switch_workflow_tab(d, omic, tabs[[t]], timeout = 240000L); e2e_wait_for_idle(d, timeout = 240000L) }
  records <- function() if (prot) tryCatch({
    all <- list.files(paths$source_dir, "[.]msdia[.]tar$", full.names = TRUE)
    named <- basename(unlist(jsonlite::fromJSON(file.path(paths$source_dir, "filtered_session_latest.json"), simplifyVector = FALSE)))
    copy <- file.path(tempfile("auj-")); dir.create(copy); file.copy(all[basename(all) %in% named], copy)
    opened <- openDIANativeSession(list.files(copy, full.names = TRUE)[[1L]], paths$source_dir)
    on.exit(closeDIAStateAdapter(opened$manager))
    context <- opened$manager$.context
    result <- if (!is.null(context$snapshot$da_results)) resolveDIAStateValue(context, context$snapshot$da_results)$parameters
    tell("file records: da_ui_params ", paste(names(opened$metadata$da_ui_params), vapply(opened$metadata$da_ui_params, function(x) paste(format(x), collapse = ""), ""), sep = "=", collapse = ", "),
      " | configuration ", opened$metadata$config_list$deAnalysisParameters$formula_string, " | own results ", paste(names(result), vapply(result, function(x) paste(format(x), collapse = ""), ""), sep = "=", collapse = ", "))
  }, error = function(e) tell("file not read: ", conditionMessage(e)))
  act <- function(d, step) {
    if (step %in% c("run1", "run2")) {
      tab(d, "da")
      e2e_set_input_and_idle(d, input("da", "formula_string"), aujF[[if (step == "run1") "f1" else "f2"]], timeout = 240000L)
      e2e_click_da_run(d, omic, timeout = 240000L)
      if (prot) e2e_click_optional_input_id(d, input("da", "acknowledge_qvalue_warning"), timeout = 240000L)
      if (isTRUE(getOption("auj.watch"))) for (i in 1:8) {
        Sys.sleep(15)
        tell("watch ", i * 15, " s | step: ", tryCatch(e2e_digest_step_status(e2e_state_digest(d), omic, da_step), error = conditionMessage),
          " | status text: ", d$get_js(sprintf("(document.getElementById('%s')||{}).innerText||''", input("da", "da_status"))),
          " | modal: ", d$get_js("Array.from(document.querySelectorAll('.modal-body')).map(function(e){return e.innerText}).join(' / ')"),
          " | busy: ", d$get_js("String(document.documentElement.classList.contains('shiny-busy'))"),
          " | box: ", d$get_value(input = input("da", "formula_string")), " | says: ", notes(d))
        if (i == 4) { tell("pressing Run again"); e2e_click_da_run(d, omic, timeout = 240000L) }
        if (i == 8) { l <- tryCatch(d$get_logs(), error = function(e) NULL)
          if (!is.null(l)) message("AUJLOG ", paste(utils::tail(l$message[l$location == "shiny"], 60), collapse = "\nAUJLOG ")) }
      }
      e2e_wait_for_step_status(d, omic, da_step, "complete", timeout = 300000L)
      Sys.sleep(5); e2e_wait_for_idle(d, timeout = 600000L)
    } else if (step %in% c("save0", "save1", "save2")) {
      tab(d, "design")
      e2e_set_input_and_idle(d, input("design", "builder-main_tabs"), "Formula", timeout = 90000L)
      e2e_set_input_and_idle(d, input("design", "builder-formula_string"), aujF[[sub("save", "f", step)]], timeout = 90000L)
      e2e_click_input_id(d, input("design", "builder-save_results"), timeout = 180000L)
      Sys.sleep(3)
      e2e_click_optional_input_id(d, input("design", "confirm_design_resave"), timeout = 120000L)
      Sys.sleep(5); e2e_wait_for_idle(d, timeout = 600000L)
    } else if (step == "export") {
      before <- latest()
      tab(d, "norm")
      e2e_click_norm_export(d, omic)
      until <- Sys.time() + 180
      while (identical(latest(), before) && Sys.time() < until) Sys.sleep(1)
      Sys.sleep(10); e2e_wait_for_idle(d, timeout = 600000L)
      tell("a new session file was written: ", !identical(latest(), before))
      records()
    }
    tell("after ", step, " | config.ini: ", config(), " | page says: ", notes(d))
  }
  first <- .uxf2_start(omic, label, root)
  on.exit(e2e_stop_driver(first), add = TRUE)
  e2e_with_failure_artifacts(first, label, {
    if (prot) guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(first, lane)
    e2e_click_process_import(first, omic)
    e2e_answer_start_again(first)
    for (i in 1:4) {
      held <- notes(first)
      tell("import, look ", i, ": ", tryCatch(e2e_digest_step_status(e2e_state_digest(first), omic, "setup_import"), error = conditionMessage), " | ", held)
      if (!grepl("before processing the data", held)) break
      Sys.sleep(10); e2e_wait_for_idle(first, timeout = 240000L)
      e2e_click_process_import(first, omic); e2e_answer_start_again(first); Sys.sleep(5)
    }
    e2e_wait_for_step_status(first, omic, "setup_import", "complete", timeout = 180000L)
    if (prot) e2e_complete_prot_design_from_manifest(first, lane, timeout = 180000L) else e2e_complete_lipid_design_from_manifest(first, lane, timeout = 180000L)
    e2e_wait_for_step_status(first, omic, "design_matrix", "complete", timeout = 180000L)
    if (prot) { e2e_run_prot_dia_qc(first, timeout = 240000L); e2e_wait_for_step_status(first, omic, "quality_control", "complete", timeout = 240000L)
      e2e_run_prot_normalization_export(first, timeout = 900000L) } else { e2e_run_lipid_qc_finalize(first, timeout = 180000L)
      e2e_run_lipid_normalization_export(first, timeout = 240000L) }
    e2e_wait_for_step_status(first, omic, "normalization", "complete", timeout = 900000L)
    .uxf2_wait_for_file(file.path(paths$source_dir, "filtered_session_latest.json"))
    Sys.sleep(10)
    for (step in steps) act(first, step)
  })
  e2e_stop_driver(first)
  records()
  second <- .uxf2_start(omic, label, root, reopen = TRUE)
  on.exit(e2e_stop_driver(second), add = TRUE)
  e2e_with_failure_artifacts(second, paste0(label, "-again"), {
    if (prot) guiEntryInstallUniprotCache(paths)
    tab(second, "da")
    e2e_set_input_and_idle(second, input("da", "da_significance_method"), "storey", timeout = 120000L)
    e2e_click_da_load_session(second, omic, timeout = 240000L)
    .uxf2_load(second, omic)
    Sys.sleep(5)
    said <- notes(second)
    box <- .uxf2_box(second, omic, tabs[["da"]])
    method <- second$get_value(input = input("da", "da_significance_method"))
    tell("LOADED | box: ", box, " | expected: ", expected, " | method box (Storey by hand before): ", method, " | config.ini: ", config(), " | results step: ",
      tryCatch(e2e_digest_step_status(e2e_state_digest(second), omic, da_step), error = conditionMessage), " | said: ", said)
    expect_identical(box, expected)
  })
}
