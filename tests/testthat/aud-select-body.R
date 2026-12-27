# Audit tooling, never merge: the newdata journey's step from the import to the chosen samples, repeated, with a log of
# every message the server sends to the sample box and of every value the page sends back.
source(testthat::test_path("uxn-newdata-body.R"), local = TRUE)
aud_hook <- paste0("(function(){if(window.__aud){return true;}window.__aud=[];window.__t0=Date.now();var ID='builder-selected_runs';",
  "var add=function(k,v){window.__aud.push([Date.now()-window.__t0,k,typeof v==='string'?v:JSON.stringify(v)]);};window.__audadd=add;",
  "var J=window.jQuery;J(document).on('shiny:message',function(e){var m=e.message||{};",
  "(m.inputMessages||[]).forEach(function(i){if(i.id.indexOf(ID)>=0){add('server->box',JSON.stringify(i.message).slice(0,500));}});",
  "if(m.values){Object.keys(m.values).forEach(function(k){if(/replicate_inputs/.test(k)){add('output',JSON.stringify(m.values[k]).slice(0,120));}});}",
  "if(m.errors){Object.keys(m.errors).forEach(function(k){if(/replicate_inputs/.test(k)){add('output-error',JSON.stringify(m.errors[k]).slice(0,120));}});}",
  "if(m.notification){add('notice',JSON.stringify(m.notification).replace(/<[^>]*>/g,' ').slice(0,260));}if(m.modal){add('modal',(m.modal.type||''));}",
  "if(m.busy){add('busy',m.busy);}});",
  "J(document).on('shiny:inputchanged',function(e){if(/selected_runs|workflow_tabs|main_tabs|builder-add_factor|output_.*replicate_inputs_hidden|builder-assign/.test(e.name)){add('page->server '+e.name.replace(/^.*(design_matrix|proteomics_workflow)-/,''),e.value===undefined?'undefined':e.value);}});",
  "J(document).on('shiny:disconnected',function(){add('disconnected','');});return true;})()")
aud_state <- function(driver) as.character(driver$get_js(paste0("(function(){var q=function(s){return document.getElementById('proteomics_workflow-design_matrix-builder-'+s);};",
  "var s=q('selected_runs'),r=q('replicate_inputs');return JSON.stringify({box:s&&s.selectize?s.selectize.getValue():null,options:s&&s.selectize?Object.keys(s.selectize.options):null,",
  "server_sees:Shiny.shinyapp.$inputValues['proteomics_workflow-design_matrix-builder-selected_runs'],",
  "visible:r?!!r.offsetParent:null,html:r?r.innerHTML.length:null,recalc:r?r.className:null,start:!!q('replicate_start'),",
  "tab:Array.from(document.querySelectorAll('.tab-pane.active')).map(function(e){return e.getAttribute('data-value');}),busy:document.documentElement.classList.contains('shiny-busy')});})()")))
aud_dump <- function(driver, from = 0) {
  log <- jsonlite::fromJSON(as.character(driver$get_js("JSON.stringify(window.__aud||[])")), simplifyVector = FALSE)
  for (x in log) if (x[[1L]] >= from) cat(sprintf("   %8.2f s  %-28s %s\n", x[[1L]] / 1000, x[[2L]], x[[3L]]))
}
aud_one <- function(driver, family, file, lane, label, pause) {
  omic <- "proteomics"; b <- function(input) e2e_input_id(omic, "design", paste0("builder-", input))
  mark <- function(what) driver$get_js(paste0("window.__audadd('TEST',", jsonlite::toJSON(what, auto_unbox = TRUE), ");true"))
  driver$get_js(aud_hook)
  upload <- e2e_upload_lane_inputs
  environment(upload) <- list2env(list(e2e_lane_seed_path = function(...) file), parent = environment(upload))
  mark("import page"); e2e_switch_workflow_tab(driver, omic, "setup_import", timeout = 240000L)
  upload(driver, lane); mark("process pressed"); e2e_click_process_import(driver, omic); e2e_answer_start_again(driver); mark("answered")
  e2e_wait_for_idle(driver, timeout = 240000L); e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 180000L)
  .uxn_watch(driver)
  mark("design opens"); design <- e2e_read_lane_design(lane)
  e2e_switch_workflow_tab(driver, omic, "design_matrix"); e2e_wait_for_selector(driver, "prot-tab-design", timeout = 180000L)
  if (pause > 0) Sys.sleep(pause)
  e2e_set_input_and_idle(driver, b("main_tabs"), "Factors", timeout = 180000L)
  for (g in unique(design$group)) { e2e_set_input_and_idle(driver, b("new_factor"), g, timeout = 180000L); mark("add factor"); e2e_click_input_id(driver, b("add_factor"), timeout = 180000L) }
  e2e_set_input_and_idle(driver, b("main_tabs"), "Assign Metadata", timeout = 180000L)
  available <- e2e_selectize_option_values(driver, b("selected_runs"), timeout = 180000L)
  want <- e2e_match_available_values(design$sample[design$group == design$group[[1L]]], available)
  mark(paste("choose", paste(want, collapse = ","), "of", paste(available, collapse = ",")))
  chosen <- tryCatch({ e2e_set_selectize_values(driver, b("selected_runs"), want, timeout = 20000L); TRUE }, error = function(e) FALSE)
  ok <- FALSE
  for (i in 1:40) { ok <- isTRUE(driver$get_js(sprintf("document.getElementById('%s')!==null", b("replicate_start")))); if (ok) break; Sys.sleep(0.5) }
  Sys.sleep(4)
  state <- aud_state(driver); still <- isTRUE(jsonlite::fromJSON(state)$start)
  cat(sprintf("AUDRESULT %s chosen=%s start_box=%s start_box_4s_later=%s state=%s\n", label, chosen, ok, still, state))
  aud_dump(driver)
  if (!ok || !still) {
    mark("assign pressed with the box as it is")
    e2e_set_selectize_values(driver, b("factor1_select"), design$group[[1L]], timeout = 60000L, multiple = FALSE)
    e2e_click_input_id(driver, b("assign_metadata"), timeout = 60000L); Sys.sleep(3)
    cat("AUDPRESS table:", as.character(driver$get_js("Array.from(document.querySelectorAll('[id$=builder-data_table] tbody tr')).map(function(r){return r.innerText.replace(/\\s+/g,' ');}).join(' / ')")), "\n")
    cat("AUDPRESS state:", aud_state(driver), "\n")
    e2e_set_selectize_values(driver, b("selected_runs"), want, timeout = 20000L); Sys.sleep(5)
    cat("AUDAGAIN state:", aud_state(driver), "\n"); aud_dump(driver)
  }
  invisible(ok && still)
}
aud_select <- function(tag, repeats, pause = 0, load = TRUE, one = aud_one) {
  skip_if_no_e2e_browser()
  family <- .uxn_prot("prot_dia"); lane <- read_e2e_manifest()[["prot_dia"]]
  root <- file.path(tempdir(), paste0("AUDSEL-", tag)); dir.create(root)
  altered <- .uxn_alter(family$seed); paths <- family$paths(root, "a")
  if (load) {
    driver <- .uxn_start("proteomics", "a", root); family$analyse(driver, family$seed, paths)
    .uxn_wait_for_file(file.path(paths$source_dir, "filtered_session_latest.json")); e2e_stop_driver(driver)
    archive <- list.files(paths$source_dir, "[.]msdia[.]tar$", full.names = TRUE)[[1L]]
  }
  results <- logical()
  for (i in seq_len(repeats)) {
    label <- paste0(tag, "-", i)
    results[[label]] <- tryCatch({
      driver <- .uxn_start("proteomics", label, root); here <- family$paths(root, label)
      if (load) {
        dir.create(here$source_dir, recursive = TRUE, showWarnings = FALSE)
        file.copy(c(archive, file.path(paths$source_dir, "filtered_session_latest.json")), here$source_dir)
        family$load(driver, archive)
      }
      value <- one(driver, family, altered, lane, label, pause); e2e_stop_driver(driver); value
    }, error = function(e) { cat("AUDERROR", label, conditionMessage(e), "\n"); try(e2e_stop_driver(driver), silent = TRUE); NA })
  }
  cat("AUDSUMMARY", tag, "kept", sum(results, na.rm = TRUE), "lost", sum(!results, na.rm = TRUE), "no answer", sum(is.na(results)), "\n")
  expect_length(results, repeats)
}
