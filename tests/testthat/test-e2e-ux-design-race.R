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

.uxf_logs <- function(driver, omic, label) {
  logs <- tryCatch(as.data.frame(driver$get_logs()), error = function(e) data.frame(message = conditionMessage(e)))
  hit <- grep("Session file not made|\\[FAIL\\]|already running|still running|ontrast|CPDBG|[Rr]eport|ERROR|Design", logs$message, value = TRUE)
  for (line in utils::tail(hit, 60L)) cat("\nCPLOG|", omic, label, "|", substr(line, 1L, 300L), "\n")
  notes <- tryCatch(driver$get_js("(window.__notes||[]).join(' ## ')"), error = function(e) conditionMessage(e))
  cat("\nCPNOTES|", omic, label, "|", paste(notes, collapse = " "), "\n")
}

.uxf_copy_status <- function(driver, omic, text, timeout = 120000L) {
  id <- e2e_input_id(omic, "summary", "copy_status")
  waited <- tryCatch(e2e_wait_for_js(driver, sprintf("(document.getElementById(%s)||{}).textContent && document.getElementById(%s).textContent.indexOf(%s)!==-1",
    jsonlite::toJSON(id, auto_unbox = TRUE), jsonlite::toJSON(id, auto_unbox = TRUE),
    jsonlite::toJSON(text, auto_unbox = TRUE)), timeout = timeout), error = function(e) e)
  status <- driver$get_js(sprintf("(document.getElementById(%s)||{}).textContent", jsonlite::toJSON(id, auto_unbox = TRUE)))
  cat("\nCPSTATUS|", omic, "|", gsub("\n", " ", paste(status, collapse = " ")), "\n")
  if (inherits(waited, "error") || grepl("could not be copied", paste(status, collapse = " "))) .uxf_logs(driver, omic, "bad")
  if (inherits(waited, "error")) { cat("\nCPWANTED|", text, "\n"); stop(waited) }
  status
}

.uxf_start <- function(case_id, omic, envir = parent.frame()) {
  project_root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(project_root, recursive = TRUE, showWarnings = FALSE)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver), envir = envir)
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  driver$run_js(paste0("window.__notes=[]; new MutationObserver(function(ms){ms.forEach(function(m){m.addedNodes.forEach(function(n){",
    "if(n.nodeType===1){var e=n.matches('.shiny-notification')?[n]:Array.from(n.querySelectorAll('.shiny-notification'));",
    "e.forEach(function(x){window.__notes.push(Math.round(performance.now())+' '+x.textContent.replace(/\\s+/g,' ').trim().slice(0,220));});}});});})",
    ".observe(document.body,{childList:true,subtree:true});",
    "window.__clicks=[]; document.addEventListener('click',function(e){var b=e.target.closest('button'); if(b&&/add_contrast|save_results/.test(b.id)) window.__clicks.push(Math.round(performance.now())+' click '+b.id.split('-').pop());},true);",
    "$(document).on('shiny:inputchanged',function(e){if(/contrast_group|add_contrast|save_results/.test(e.name)) window.__clicks.push(Math.round(performance.now())+' sent '+e.name.split('-').pop()+'='+e.value);});"))
  e2e_select_omics(driver, omic, assert_digest = TRUE, timeout = 60000L)
  e2e_complete_project_setup(driver, case_id, project_root, timeout = 60000L)
  list(driver = driver, root = project_root, base = e2e_project_base_dir(project_root, case_id))
}

.cp_design <- function(lane_id, k) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  case_id <- paste0("CPD-", lane_id, k)
  app <- .uxf_start(case_id, "proteomics")
  driver <- app$driver
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    e2e_upload_lane_inputs(driver, lane)
    if (identical(lane_id, "prot_dia_limpa")) e2e_set_input_and_idle(driver,
      e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
    e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
    cat("\nCPDESIGN|", paste(driver$get_js("window.__clicks.join(' ; ')"), collapse = " "), "| contrast_strings.tab:",
      any(file.exists(list.files(app$root, "contrast_strings.tab", recursive = TRUE, full.names = TRUE))), "\n")
    .uxf_logs(driver, "proteomics", "design")
    expect_true(TRUE)
  })
}

for (lane in c("prot_lfq", "prot_tmt")) for (k in 1:4) test_that(paste("design save", lane, k), .cp_design(lane, k))
