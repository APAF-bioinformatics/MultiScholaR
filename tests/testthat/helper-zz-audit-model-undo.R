# Audit only (never merged): the two routes on which the last formula is lost, in the running app.
audUndo <- function(lane_id) {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; omic <- lane$omic_type; n <- lane$sample_count / 2; B <- audBatches(n); F1 <- "~ 0 + group + batch"; F0 <- "~ 0 + group"
  root <- file.path(tempdir(), paste0("audundo-", lane_id)); object <- NULL
  tryCatch(local({ a <- c(audAppStart(paste0("AUDU-", lane_id), omic, root), lane = lane_id); d <- a$d; b <- function(x) e2e_input_id(omic, "design", paste0("builder-", x))
    e2e_upload_lane_inputs(d, lane); e2e_click_process_import(d, omic); e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = 180000L)
    audAppDesign(a, lane, B, F1); audAppNorm(a); object <- audTry(audArchive(a)); audAppRun(a, "U1 typed"); audAppState(a, "U1 typed and fitted")
    if (omic == "proteomics") {
      audAppRun(a, "U2 edited", F0); audAppState(a, "U2 edited on the analysis page to group only and fitted")
      e2e_switch_workflow_tab(d, "proteomics", "normalization"); e2e_click_testid(d, "prot-norm-run", timeout = 240000L); Sys.sleep(20); audSaid(a, "U3 normalisation run again"); e2e_wait_for_idle(d, timeout = 240000L)
      e2e_set_input_and_idle(d, e2e_input_id("proteomics", "norm", "norm_qc_tabs"), "Correlation Filtering", timeout = 240000L); e2e_click_input_id(d, e2e_input_id("proteomics", "norm", "skip_correlation_filter"), timeout = 240000L); e2e_wait_for_r6_state(d, "proteomics", "correlation_filtered", timeout = 240000L)
      audAppState(a, "U3 normalisation run again; last fitted: group only"); audAppRun(a, "U3"); audAppState(a, "U3 after DA"); audAppFit(a, "U3 against group only", F0, object); audAppFit(a, "U3 against group + batch", F1, object); audAppRecords(a, "U3")
    } else {
      save <- function(f) { audGo(a, "design"); e2e_set_input_and_idle(d, b("main_tabs"), "Formula", timeout = 60000L); e2e_set_input_and_idle(d, b("formula_string"), f, timeout = 60000L); e2e_click_input_id(d, b("save_results"), timeout = 120000L); Sys.sleep(5)
        audJs(a, "(function(){var m=document.querySelector('.modal.show, .modal.in'); if(!m) return 'no dialog'; var t=m.innerText; var x=Array.from(m.querySelectorAll('button')).filter(function(e){return !/cancel|dismiss|close/i.test(e.innerText);}); if(x.length) x[x.length-1].click(); return t;})()") }
      audAppRun(a, "U2 edited", F0); audAppState(a, "U2 edited to group only and fitted")
      dialog <- save(F1); aud(lane_id, "| dialog:", substr(gsub("\\s+", " ", dialog), 1, 200)); Sys.sleep(8); audSaid(a, "U4 formula-only save"); audAppState(a, "U4 formula-only save of group + batch")
      audGo(a, "design"); runs <- { e2e_set_input_and_idle(d, b("main_tabs"), "Assign Metadata", timeout = 60000L); e2e_selectize_option_values(d, b("selected_runs"), timeout = 60000L) }
      e2e_set_selectize_values(d, b("selected_runs"), runs[1], timeout = 60000L); e2e_set_input_and_idle(d, b("batch_value"), "2", timeout = 60000L); e2e_click_input_id(d, b("assign_batch"), timeout = 60000L)
      dialog <- save(F0); aud(lane_id, "| dialog:", substr(gsub("\\s+", " ", dialog), 1, 200)); Sys.sleep(10); audSaid(a, "U5 changed design"); audAppState(a, "U5 one batch changed, formula group only saved")
      audAppNorm(a); audAppState(a, "U5 before DA; last saved: group only"); object <- audTry(audArchive(a)); audAppRun(a, "U5"); audAppState(a, "U5 after DA"); audAppFit(a, "U5 against group only", F0, object); audAppFit(a, "U5 against group + batch", F1, object); audAppRecords(a, "U5")
    } }), error = function(e) aud(lane_id, "| APP ERROR:", gsub("\\s+", " ", substr(conditionMessage(e), 1, 500))))
  testthat::succeed()
}
