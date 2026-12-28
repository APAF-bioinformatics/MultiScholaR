library(testthat)

# Throwaway probe: does the helper's press on "Process Imported Data" come before the browser reports the files as
# uploaded, and is such a press lost? Times are the browser's own, in ms from the watcher's start.
test_that("probe: the order of upload reports and the import press", {
  skip_if_no_e2e_browser()
  for (round in 1:5) for (lane_id in c("prot_dia", "prot_tmt", "prot_lfq")) {
    lane <- read_e2e_manifest()[[lane_id]]
    name <- sprintf("PROBE-%s-%d", lane_id, round)
    root <- file.path(tempdir(), name)
    dir.create(root, showWarnings = FALSE)
    driver <- e2e_new_app_driver(case_id = name, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    tryCatch({
      e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
      e2e_select_omics(driver, "proteomics", timeout = 60000L)
      e2e_complete_project_setup(driver, name, root, timeout = 60000L)
      e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
      guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, name))
      driver$get_js(paste0(
        "window.__t=[]; window.__t0=performance.now(); var log=function(s){window.__t.push(Math.round(performance.now()-window.__t0)+' '+s);};",
        "jQuery(document).on('shiny:inputchanged', function(e){ if(/process_data|search_results|fasta_file|format_override/.test(e.name)) log('input '+e.name.split('-').pop()+' '+(typeof e.value==='number'?e.value:'')); });",
        "document.addEventListener('click', function(e){ var b=e.target.closest('[data-testid=\"prot-import-process\"]'); if(b) log('press disabled='+b.disabled); }, true);",
        "var seen={}; new MutationObserver(function(){ document.querySelectorAll('.shiny-file-input-progress').forEach(function(p){",
        " var t=p.innerText.trim(); var k=p.id+':'+t; if(t && !seen[k]){seen[k]=1; log('progress '+p.id.split('-').pop()+' '+t);} });",
        " var b=document.querySelector('[data-testid=\"prot-import-process\"]'); var s='button disabled='+(b?b.disabled:'absent'); if(s!==seen.b){seen.b=s; log(s);} })",
        ".observe(document.body,{childList:true,subtree:true,characterData:true,attributes:true}); true"))
      e2e_upload_lane_inputs(driver, lane)
      e2e_click_process_import(driver, "proteomics")
      wait <- function() tryCatch({
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 60000L)
        "complete"
      }, expectation_failure = function(e) conditionMessage(e), error = function(e) conditionMessage(e))
      first <- wait()
      times <- function() paste(as.character(driver$get_js("window.__t.join(' | ')")), collapse = " ")
      message(sprintf("PROBE %s first press: %s", name, if (identical(first, "complete")) "complete" else "NOT COMPLETE"))
      message(sprintf("PROBE %s times: %s", name, times()))
      if (!identical(first, "complete")) {
        message(sprintf("PROBE %s state: %s", name, first))
        e2e_click_process_import(driver, "proteomics")
        message(sprintf("PROBE %s second press: %s", name, if (identical(wait(), "complete")) "complete" else "NOT COMPLETE"))
        message(sprintf("PROBE %s times after second: %s", name, times()))
      }
    }, finally = e2e_stop_driver(driver))
  }
  succeed()
})
