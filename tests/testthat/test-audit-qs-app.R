# Audit tooling, never merged: Quality Control opened before the design, and the DIA skip after an early visit.
which <- Sys.getenv("AUDIT_CASE")
root <- normalizePath(testthat::test_path("..", ".."))
out <- file.path(root, "tools/audit-qs", paste0("out-", which)); dir.create(out, recursive = TRUE, showWarnings = FALSE)
applog <- file.path(out, "app.log")
say <- function(...) cat("AUDA", which, ..., "\n")
q <- function(x) jsonlite::toJSON(x, auto_unbox = TRUE)
start <- function() {
  run <- tempfile("run"); dir.create(run)
  port <- httpuv::randomPort()
  proc <- processx::process$new(file.path(R.home("bin"), "Rscript"), c("--vanilla", file.path(root, "tools/audit-qs/serve.R"),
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
say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "AUDA", which, ..., "\n")
val <- function(id) tryCatch(paste(unlist(d$get_js(sprintf("(function(){var v=Shiny.shinyapp.$inputValues;var r=[];Object.keys(v).forEach(function(k){if(k.split(':')[0]===%s)r.push(JSON.stringify(v[k]))});return r.join(',')})()", q(id)))), collapse = ","), error = function(e) "?")
state <- function(id) d$get_js(sprintf("(function(){var b=document.getElementById(%s);return b?(b.disabled?'disabled':'enabled')+' \"'+b.innerText.trim()+'\"':'absent'})()", q(id)))
status <- function(omic, step) { g <- e2e_state_digest(d, timeout = 60000L); e2e_digest_step_status(g, omic, step) }
begin <- function(omic, project) {
  e2e_wait_for_selector(d, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(d, omic, assert_digest = TRUE, timeout = 60000L)
  e2e_complete_project_setup(d, "audit", project, timeout = 60000L)
}
dia <- function() {
  omic <- "proteomics"; lane <- read_e2e_manifest()[["prot_dia"]]
  early <- grepl("early", which); gap <- sub(".*-", "", which)          # now | lane | quiet
  project <- file.path(tempdir(), "audit-project"); dir.create(project)
  begin(omic, project); e2e_wait_for_selector(d, "prot-tab-setup", timeout = 60000L)
  guiEntryInstallUniprotCache(e2e_proteomics_project_paths(project, "audit"))
  tour <- function(at) if (early) { for (t in c("design_matrix", "quality_control", "normalization", "differential_expression", "enrichment_analysis", "session_summary", "setup_import")) {
    e2e_switch_workflow_tab(d, omic, t, timeout = 120000L); Sys.sleep(2) }; say("visited every page at", at) }
  tour("start"); e2e_upload_lane_inputs(d, lane); settle(); e2e_click_process_import(d, omic)
  e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = 180000L); tour("import")
  e2e_complete_prot_design_from_manifest(d, lane, timeout = 180000L)
  e2e_wait_for_step_status(d, omic, "design_matrix", "complete", timeout = 180000L); tour("design")
  e2e_run_prot_dia_qc(d, timeout = 180000L)
  e2e_wait_for_step_status(d, omic, "quality_control", "complete", timeout = 180000L); tour("qc")
  norm <- function(i) e2e_input_id(omic, "norm", i); da <- function(i) e2e_input_id(omic, "da", i)
  e2e_switch_workflow_tab(d, omic, "normalization", timeout = 120000L); settle()
  e2e_set_input_and_idle(d, norm("ruv_mode"), "skip", timeout = 60000L); clear(); watch()
  d$run_js(sprintf("document.getElementById(%s).click()", q(norm("run_normalization"))))
  if (gap == "now") Sys.sleep(3) else { Sys.sleep(8); if (gap == "quiet") { settle(); Sys.sleep(25) }; settle() }
  d$run_js(sprintf("(function(){var a=document.querySelector('#'+%s+' a[data-value=\"Correlation Filtering\"]');if(a)a.click()})()", q(norm("norm_qc_tabs")))); Sys.sleep(2)
  report <- function(label) say(label, "| notes since:", notes(), "| on screen:", now(), "| norm status:", status(omic, "normalization"), "| history:", hist(omic))
  say("before Skip | button:", state(norm("skip_correlation_filter")), "| on screen:", now()); watch()
  say("Skip press 1:", click1(norm("skip_correlation_filter"))); Sys.sleep(6); report("6 s after Skip 1"); settle(); Sys.sleep(20); settle(); report("settled after Skip 1")
  if (!identical(status(omic, "normalization"), "complete")) {
    e2e_switch_workflow_tab(d, omic, "differential_expression", timeout = 120000L); watch(); clear()
    say("DA pressed with Skip not done:", state(da("load_filtered_session"))); try(e2e_click_da_run(d, omic)); Sys.sleep(3); settle(); report("after that DA press"); say("DA status:", status(omic, "differential_expression"))
    e2e_switch_workflow_tab(d, omic, "normalization", timeout = 120000L); settle(); clear(); watch()
    say("Skip press 2:", click1(norm("skip_correlation_filter"))); Sys.sleep(6); settle(); report("settled after Skip 2")
  }
  e2e_switch_workflow_tab(d, omic, "differential_expression", timeout = 120000L); settle(); clear(); watch()
  try(e2e_click_da_run(d, omic)); Sys.sleep(3); settle(400); Sys.sleep(5); settle(400); report("after DA"); say("DA status:", status(omic, "differential_expression"))
  e2e_switch_workflow_tab(d, omic, "enrichment_analysis", timeout = 120000L); settle(); Sys.sleep(5)
  say("enrichment comparison box:", d$get_js(sprintf("(function(){var s=document.getElementById(%s);if(!s)return 'absent';return 'value='+s.value+' options='+Array.from(s.options).map(function(o){return o.value}).join(',')+(s.selectize?' selectize='+Object.keys(s.selectize.options).join(','):'')})()", q(e2e_input_id(omic, "enrich", "selected_contrast")))))
}
omics <- function(omic, lane_id, p) {
  lane <- read_e2e_manifest()[[lane_id]]; project <- file.path(tempdir(), "audit-project"); dir.create(project)
  qc <- function(i) e2e_input_id(omic, "qc", i); norm <- function(i) e2e_input_id(omic, "norm", i); b <- function(i) e2e_input_id(omic, "design", paste0("builder-", i))
  box <- qc("dynamic_qc_tabs"); go <- function(t) { e2e_switch_workflow_tab(d, omic, t, timeout = 120000L); Sys.sleep(2) }
  drawn <- function(label) { say(label, "| tabs:", d$get_js(sprintf("document.querySelectorAll('#'+%s+' a[data-value]').length", q(box))), "| kept DOM mark:", d$get_js(sprintf("!!(document.getElementById(%s)||{}).firstElementChild && document.getElementById(%s).firstElementChild.__m===1", q(box), q(box))),
    "| percentile:", val(qc("intensity-intensity_cutoff_percentile")), "| min values:", val(qc("intensity-min_values_per_group")), "| Apply:", state(qc("intensity-apply_filter")), "| Revert:", state(qc("intensity-revert_filter")), "| Finalize:", state(qc("s4_finalize-finalize_qc")), "| page:", substr(text(box), 1, 120), "| history:", hist(omic)) }
  mark <- function() d$run_js(sprintf("var e=document.getElementById(%s);if(e&&e.firstElementChild)e.firstElementChild.__m=1", q(box)))
  tab <- function(t) e2e_set_input_and_idle(d, qc(paste0(p, "_qc_tabs")), t, timeout = 60000L)
  design <- if (p == "lipid") e2e_complete_lipid_design_from_manifest else e2e_complete_metab_design_from_manifest
  begin(omic, project); go("qc"); drawn("QC before the import"); go("import"); e2e_upload_lane_inputs(d, lane); settle(); e2e_click_process_import(d, omic)
  e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = 180000L)
  go("qc"); drawn("QC before the design"); design(d, lane, timeout = 180000L); e2e_wait_for_step_status(d, omic, "design_matrix", "complete", timeout = 180000L)
  go("qc"); settle(); drawn("QC after the design")
  if (identical(state(qc("intensity-apply_filter")), "absent")) { say("STUCK; the rest needs the tabs"); return(invisible()) }
  mark(); e2e_set_input_and_idle(d, qc("intensity-intensity_cutoff_percentile"), 37, timeout = 60000L); e2e_set_input_and_idle(d, qc("intensity-min_values_per_group"), 1, timeout = 60000L)
  once("Apply Filter, one press", qc("intensity-apply_filter"), omic); drawn("after Apply")
  save <- function(label) { go("design"); once(label, b("save_results"), omic); go("qc"); settle(); Sys.sleep(4); drawn(paste("QC after:", label)) }
  save("Save Design again, unchanged"); once("Apply Filter once more", qc("intensity-apply_filter"), omic); drawn("after Apply 2")
  # Save Design while Apply runs
  once("Revert", qc("intensity-revert_filter"), omic); drawn("after Revert"); clear(); watch(); say("Apply:", click1(qc("intensity-apply_filter"))); Sys.sleep(0.8)
  d$run_js(sprintf("document.getElementById(%s).click()", q(b("save_results")))); Sys.sleep(3); say("Save Design while Apply runs | notes:", notes()); settle(); say("then | notes:", notes(), "| on screen:", now()); drawn("QC after Save Design during Apply")
  once("Revert 2", qc("intensity-revert_filter"), omic); once("Revert 3", qc("intensity-revert_filter"), omic); drawn("after three Reverts")
  once("Apply after the Reverts", qc("intensity-apply_filter"), omic); tab("Finalize QC"); once("Finalize", qc("s4_finalize-finalize_qc"), omic); drawn("after Finalize")
  (if (p == "lipid") e2e_run_lipid_normalization_export else e2e_run_metab_normalization_export)(d, timeout = 180000L); Sys.sleep(5); settle(); say("exported | history:", hist(omic), "| norm:", status(omic, "norm"))
  go("qc"); drawn("QC after the export")
  # the saved session in a fresh application whose QC page was opened first
  d$stop(); app2 <- start(); d <<- app2$driver; withr::defer({ tryCatch(d$get_screenshot(file.path(out, "end2.png")), error = function(e) NULL); app2$proc$kill_tree() }); begin(omic, project); Sys.sleep(3); e2e_click_input_id(d, "reuse_project", timeout = 60000L); Sys.sleep(5); go("qc"); drawn("fresh application, QC before the load")
  go("de"); clear(); watch(); try(e2e_click_da_load_session(d, omic)); Sys.sleep(3); settle(); say("loaded | notes:", notes(), "| history:", hist(omic)); go("qc"); settle(); drawn("fresh application, QC after the load"); mark()
  once("Revert in the loaded session", qc("intensity-revert_filter"), omic); drawn("loaded session after Revert"); once("Apply in the loaded session", qc("intensity-apply_filter"), omic); drawn("loaded session after Apply")
}
test_that(which, {
  app <- start(); d <<- app$driver
  withr::defer({ tryCatch(d$get_screenshot(file.path(out, "end.png")), error = function(e) NULL); try(d$stop()); app$proc$kill_tree() })
  if (startsWith(which, "dia")) dia() else if (which == "lipid") omics("lipidomics", "lipid_canonical", "lipid") else omics("metabolomics", grep("^metab", names(read_e2e_manifest()), value = TRUE)[[1L]], "metab")
  say("COMPLETE"); expect_true(TRUE)
})
