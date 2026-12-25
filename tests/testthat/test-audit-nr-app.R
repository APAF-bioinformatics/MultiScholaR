# Audit tooling, never merged: double presses and the filter-once rule in the running application with worker processes.
which <- Sys.getenv("AUDIT_CASE")
root <- normalizePath(testthat::test_path("..", ".."))
out <- file.path(root, "tools/audit-nr", paste0("out-", which)); dir.create(out, recursive = TRUE, showWarnings = FALSE)
applog <- file.path(out, "app.log")
say <- function(...) cat("AUDA", which, ..., "\n")
q <- function(x) jsonlite::toJSON(x, auto_unbox = TRUE)
start <- function() {
  run <- tempfile("run"); dir.create(run)
  port <- httpuv::randomPort()
  proc <- processx::process$new(file.path(R.home("bin"), "Rscript"), c("--vanilla", file.path(root, "tools/audit-nr/serve.R"),
    port, run, Sys.getpid()), stdout = applog, stderr = "2>&1", env = c("current", MSR_LAUNCHER_PROBE = "{\"launcher\":\"process\",\"reason\":\"audit\"}",
    MULTISCHOLAR_TEST_MODE = "true"), wd = run)
  url <- sprintf("http://127.0.0.1:%d", port)
  for (i in 1:180) { ok <- tryCatch({ suppressWarnings(readLines(url, n = 1L)); TRUE }, error = function(e) FALSE); if (ok) break; Sys.sleep(1) }
  say("launcher:", grep("MSR-LAUNCHER", readLines(applog, warn = FALSE), value = TRUE))
  list(proc = proc, driver = shinytest2::AppDriver$new(url, name = "audit", timeout = 90000, load_timeout = 180000, width = 1440, height = 1100))
}
d <- NULL
watch <- function() d$run_js("window.__n=[];if(!window.__o){window.__o=new MutationObserver(function(){document.querySelectorAll('.shiny-notification').forEach(function(n){var t=(n.querySelector('.shiny-notification-content')||n).innerText.trim().replace(/\\s+/g,' ');if(t&&window.__n[window.__n.length-1]!==t&&window.__n.indexOf(t)<0)window.__n.push(t);});});window.__o.observe(document.body,{childList:true,subtree:true,characterData:true});}")
clear <- function() { d$run_js("document.querySelectorAll('.shiny-notification .shiny-notification-close').forEach(function(b){b.click()})"); Sys.sleep(1) }
notes <- function() paste(unlist(d$get_js("window.__n")), collapse = " || ")
now <- function() paste(unlist(d$get_js("Array.from(document.querySelectorAll('.shiny-notification')).map(function(n){return n.innerText.trim().replace(/\\s+/g,' ')})")), collapse = " || ")
hist <- function(omic) { g <- e2e_state_digest(d, timeout = 60000L); paste(e2e_digest_r6_state_history(g, omic), collapse = " > ") }
# Shiny idle, no notice of a step at work, for 3 s
settle <- function(limit = 240) { quiet <- 0; for (i in seq_len(limit * 2)) { busy <- isTRUE(d$get_js("document.documentElement.classList.contains('shiny-busy')||Array.from(document.querySelectorAll('.shiny-notification')).some(function(n){return /\\.\\.\\.|minutes/.test(n.innerText)})")); quiet <- if (busy) 0 else quiet + 1; if (quiet >= 6) return(TRUE); Sys.sleep(0.5) }; FALSE }
lines <- function() readLines(applog, warn = FALSE)
click2 <- function(id) d$get_js(sprintf("(function(){var b=document.getElementById(%s);if(!b)return 'absent';var s=b.disabled?'disabled':'enabled';b.click();b.click();return s+(b.classList.contains('msr-pressed')?' held':' not held')})()", q(id)))
click1 <- function(id) d$get_js(sprintf("(function(){var b=document.getElementById(%s);if(!b)return 'absent';var s=b.disabled?'disabled':'enabled';b.click();return s})()", q(id)))
force <- function(id) d$run_js(sprintf("window.__f=(window.__f||1000)+1;Shiny.setInputValue(%s+':shiny.action',window.__f,{priority:'event'})", q(id)))
# Two clicks at once, then a press past the browser's hold while the step runs.
double <- function(label, id, omic, pattern = NULL, wait = 1.2) {
  settle(); clear(); watch(); from <- length(lines())
  first <- click2(id); Sys.sleep(wait); force(id); Sys.sleep(1); during <- now(); done <- settle()
  new <- lines()[-seq_len(from)]
  say(label, "| clicks:", first, "| during:", during, "| all notes:", notes(), "| left on screen:", now(), "| settled:", done,
    if (length(pattern)) paste("| log matches:", sum(grepl(pattern, new))), "| history:", hist(omic), "| held:", d$get_js("document.querySelectorAll('.msr-pressed').length"))
}
once <- function(label, id, omic, summary = NULL) {
  settle(); clear(); watch(); first <- click1(id); Sys.sleep(1); done <- settle()
  say(label, "| click:", first, "| notes:", notes(), "| modal:", modal(), "| settled:", done, "| history:", hist(omic))
}
modal <- function() d$get_js("Array.from(document.querySelectorAll('.modal.in, .modal.show')).map(function(m){return m.innerText.replace(/\\s+/g,' ').slice(0,300)}).join(' ## ')")
text <- function(id) d$get_js(sprintf("((document.getElementById(%s)||{}).innerText||'').replace(/\\s+/g,' ').slice(0,300)", q(id)))
test_that("the sequences run", {
  app <- start(); d <<- app$driver
  withr::defer({ tryCatch(d$get_screenshot(file.path(out, "end.png")), error = function(e) NULL); d$stop(); app$proc$kill_tree() })
  omic <- if (which == "lipid") "lipidomics" else "proteomics"
  lane <- read_e2e_manifest()[[if (which == "lipid") "lipid_canonical" else "prot_lfq"]]
  project <- file.path(tempdir(), "audit-project"); dir.create(project)
  e2e_wait_for_selector(d, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(d, omic, assert_digest = TRUE, timeout = 60000L)
  e2e_complete_project_setup(d, "audit", project, timeout = 60000L)
  qc <- function(i) e2e_input_id(omic, "qc", i); norm <- function(i) e2e_input_id(omic, "norm", i)
  if (which == "lipid") {
    e2e_wait_for_selector(d, "lipid-tab-import", timeout = 60000L)
    e2e_upload_lane_inputs(d, lane); settle(); e2e_click_process_import(d, omic)
    e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = 180000L)
    e2e_complete_lipid_design_from_manifest(d, lane, timeout = 180000L)
    e2e_wait_for_step_status(d, omic, "design_matrix", "complete", timeout = 180000L)
    say("design saved | history:", hist(omic))
    e2e_switch_workflow_tab(d, omic, "qc", timeout = 120000L)
    fin <- function() { e2e_set_input_and_idle(d, qc("lipid_qc_tabs"), "Finalize QC", timeout = 60000L); settle(); Sys.sleep(1); say("Finalize page | list:", text(qc("s4_finalize-state_history")), "| summary:", text(qc("s4_finalize-data_summary"))) }
    tab <- function(t) e2e_set_input_and_idle(d, qc("lipid_qc_tabs"), t, timeout = 60000L)
    fin(); tab("Intensity Filter")
    e2e_set_input_and_idle(d, qc("intensity-intensity_cutoff_percentile"), 50, timeout = 60000L)
    double("Apply Filter x2", qc("intensity-apply_filter"), omic, "ntensity filter applied")
    once("Apply Filter again", qc("intensity-apply_filter"), omic); fin(); tab("Intensity Filter")
    double("Revert x2", qc("intensity-revert_filter"), omic); fin(); tab("Intensity Filter")
    once("Revert at the design", qc("intensity-revert_filter"), omic)
    once("Revert at the design, again", qc("intensity-revert_filter"), omic); fin()
    # with nothing filtered: the question, and its answer pressed twice
    double("Finalize QC x2 with no filter", qc("s4_finalize-finalize_qc"), omic); say("question:", modal())
    double("Finish anyway x2", qc("s4_finalize-finalize_without_filter"), omic); say("window left:", modal()); fin()
    tab("Intensity Filter"); once("Revert the finalise", qc("intensity-revert_filter"), omic)
    once("Apply Filter after Revert", qc("intensity-apply_filter"), omic); fin()
    double("Finalize QC x2", qc("s4_finalize-finalize_qc"), omic, "QC complete|Finalized"); fin()
    e2e_switch_workflow_tab(d, omic, "norm", timeout = 120000L); settle()
    e2e_set_input_and_idle(d, norm("apply_itsd"), FALSE, timeout = 60000L)
    e2e_set_input_and_idle(d, norm("ruv_mode"), "skip", timeout = 60000L)
  } else {
    e2e_wait_for_selector(d, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(e2e_proteomics_project_paths(project, "audit"))
    e2e_upload_lane_inputs(d, lane); settle(); e2e_click_process_import(d, omic)
    e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = 180000L)
    e2e_complete_prot_design_from_manifest(d, lane, timeout = 180000L)
    e2e_wait_for_step_status(d, omic, "design_matrix", "complete", timeout = 180000L)
    say("design saved | history:", hist(omic))
    e2e_switch_workflow_tab(d, omic, "quality_control", timeout = 120000L)
    e2e_set_input_and_idle(d, qc("qc_tabs_tmt"), "Protein QC", timeout = 60000L)
    steps <- e2e_prot_protein_qc_steps(d, 90000L); names(steps) <- vapply(steps, `[[`, "", "tab")
    clean <- qc(steps[["Accession Cleanup"]]$action); undo <- sub("apply_", "revert_", clean)
    label <- function(id) text(id)
    e2e_set_input_and_idle(d, qc("protein_qc-protein_filter_tabs"), "Accession Cleanup", timeout = 60000L)
    say("undo button at the design:", label(undo)); once("Undo at the design", undo, omic); d$run_js(sprintf("(function(){var b=document.getElementById(%s); if(b) b.disabled=false})()", q(undo)))
    once("Undo at the design, button forced on", undo, omic)
    double("Accession Cleanup x2", clean, omic); once("Accession Cleanup again", clean, omic)
    say("undo button after the step:", label(undo)); once("Undo", undo, omic)
    double("Undo confirmed x2", paste0(undo, "_confirm"), omic); say("undo button afterwards:", label(undo))
    once("Accession Cleanup after Undo", clean, omic)
    for (s in steps[-1L]) { e2e_set_input_and_idle(d, qc("protein_qc-protein_filter_tabs"), s$tab, timeout = 60000L); if (is.function(s$configure)) s$configure()
      double(paste(s$tab, "x2"), qc(s$action), omic); once(paste(s$tab, "again"), qc(s$action), omic) }
    e2e_switch_workflow_tab(d, omic, "normalization", timeout = 120000L); settle()
    e2e_set_input_and_idle(d, norm("ruv_mode"), "skip", timeout = 60000L)
  }
  double("Run Normalization x2", norm("run_normalization"), omic, "ormalization.*completed")
  once("Look after the run", "no-such-button", omic)
  e2e_set_input_and_idle(d, norm("norm_qc_tabs"), "Correlation Filtering", timeout = 120000L); settle()
  double("Skip correlation x2", norm("skip_correlation_filter"), omic, "orrelation.*(skipped|completed)")
  once("Look after the skip", "no-such-button", omic)
  if (which == "lipid") { e2e_switch_workflow_tab(d, omic, "qc", timeout = 120000L); tab("Intensity Filter"); once("Apply Filter on a normalised table", qc("intensity-apply_filter"), omic) }
  say("COMPLETE")
  expect_true(app$proc$is_alive())
})
