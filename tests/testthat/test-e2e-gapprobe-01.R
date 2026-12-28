# Probe (not for merge): what the page and the app do in the moments after 'Run Normalization Pipeline', and after the
# RUV design is chosen. Made-up data only.

.gp_js <- function(driver, script) driver$get_js(script)

.gp_recorder <- paste0(
  "window.__ev=[]; window.__t0=Date.now(); window.__mark=function(x){window.__ev.push((Date.now()-window.__t0)+' '+x)};",
  "if(!window.__on){window.__on=true;",
  "$(document).on('shiny:inputchanged', function(e){__mark('input '+e.name.replace(/.*-/,'')+'='+String(e.value).slice(0,30))});",
  "$(document).on('shiny:busy', function(){__mark('busy')}); $(document).on('shiny:idle', function(){__mark('idle')});",
  "$(document).on('shiny:message', function(e){var m=e.message, k=Object.keys(m).join(',');",
  "if(m.progress){k+=' '+m.progress.type+' '+JSON.stringify(m.progress.message).slice(0,70)}",
  "if(m.values){k+=' values='+Object.keys(m.values).length}",
  "if(m.inputMessages){k+=' '+m.inputMessages.map(function(x){return x.id.replace(/.*-/,'')+':'+JSON.stringify(x.message.value||'')}).join(' ')}",
  "if(m.notification){k+=' '+JSON.stringify(m.notification.message.html||'').slice(0,90)}",
  "__mark('msg '+k)});} true")

.gp_open <- function(label) {
  skip_if_no_e2e_browser()
  withr::local_envvar(MULTISCHOLAR_E2E_RUV_PANEL = "1", .local_envir = parent.frame())
  lane <- read_e2e_manifest()[["lipid_canonical"]]
  root <- file.path(tempdir(), paste0(label, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  driver <- e2e_new_app_driver(case_id = label, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  e2e_wait_for_selector(driver, "tile-lipidomics", timeout = 60000L)
  e2e_select_omics(driver, "lipidomics", timeout = 60000L)
  e2e_complete_project_setup(driver, label, root, timeout = 60000L)
  e2e_upload_lane_inputs(driver, lane)
  e2e_click_process_import(driver, "lipidomics")
  e2e_wait_for_step_status(driver, "lipidomics", "setup_import", "complete", timeout = 120000L)
  e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
  e2e_wait_for_step_status(driver, "lipidomics", "design_matrix", "complete", timeout = 180000L)
  e2e_run_lipid_qc_finalize(driver, timeout = 120000L)
  e2e_wait_for_step_status(driver, "lipidomics", "quality_control", "complete", timeout = 120000L)
  e2e_switch_workflow_tab(driver, "lipidomics", "norm", timeout = 240000L)
  e2e_set_input_and_idle(driver, e2e_input_id("lipidomics", "norm", "apply_itsd"), FALSE, timeout = 240000L)
  Sys.sleep(8)
  e2e_wait_for_idle(driver, timeout = 240000L)
  driver
}

.gp_id <- function(id) e2e_input_id("lipidomics", "norm", id)
.gp_radio <- function(id, value) sprintf("document.querySelector('input[name=\"%s\"][value=\"%s\"]').click();", .gp_id(id), value)
.gp_number <- function(id, value) sprintf("$('[id=\"%s\"]').val(%s).trigger('change');", .gp_id(id), value)
.gp_button <- function(id) sprintf("document.querySelector('[id=\"%s\"]').click();", .gp_id(id))
.gp_run <- "document.querySelector('[data-testid=\"lipid-norm-run\"]').click();"

.gp_wait_done <- function(driver) {
  e2e_wait_for_js(driver, "window.__ev.some(function(x){return x.indexOf('Normalization pipeline complete')>=0})", timeout = 300000L)
  Sys.sleep(20)
  e2e_wait_for_idle(driver, timeout = 240000L)
}

.gp_dump <- function(driver, tag) {
  state <- .gp_js(driver, sprintf(paste0("(function(){var p=function(n){var e=document.querySelector('input[name=\"'+n+'\"]:checked');",
    "return e?e.value:null}; var t=function(i){var e=document.getElementById(i); return e?e.innerText.replace(/\\s+/g,' '):null};",
    "return JSON.stringify({design:p('%s'), rule:p('%s'), k:document.getElementById('%s').value, next:t('%s'), summary:t('%s')})})()"),
    .gp_id("ruv_design"), .gp_id("ruv_k_rule"), .gp_id("ruv_k_user"), .gp_id("norm_next_step"), .gp_id("ruv_design_summary")))
  cat("\nGAPSTATE", tag, state, "\n")
  for (line in unlist(.gp_js(driver, "window.__ev"))) cat("GAPEV", tag, substr(line, 1L, 240L), "\n")
  logs <- as.data.frame(driver$get_logs())
  lines <- substr(logs$message[logs$location == "shiny"], 1L, 170L)
  keep <- grep("RECV|SEND \\{\"busy|SEND \\{\"progress|SEND \\{\"recalc|SEND \\{\"inputMessages|INFO|WARN|ERROR", lines)
  from <- max(1L, max(c(1L, grep("ITSD selection updated", lines[keep]))) - 2L)
  for (line in utils::head(lines[keep][from:length(keep)], 220L)) cat("GAPLOG", tag, line, "\n")
}

.gp_case <- function(label, actions) {
  driver <- .gp_open(label)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  driver$run_js(.gp_recorder)
  actions(driver)
  .gp_dump(driver, label)
  succeed()
}

.gp_choose <- function(driver) {
  e2e_set_input_and_idle(driver, .gp_id("ruv_design"), "groups_all_features", timeout = 240000L)
  e2e_set_input_and_idle(driver, .gp_id("ruv_k_rule"), "user", timeout = 240000L)
  e2e_set_input_and_idle(driver, .gp_id("ruv_k_user"), 1, timeout = 240000L)
  Sys.sleep(5)
  e2e_wait_for_idle(driver, timeout = 240000L)
}

# 1. The journey as the test made it: Run, then nothing until the run is done.
test_that("gap probe: a single Run press", .gp_case("plain", function(driver) {
  .gp_choose(driver)
  driver$run_js(paste0("__mark('CLICK run');", .gp_run, "true"))
  .gp_wait_done(driver)
}))

# 2. Run, and half a second later: another number of factors, another method, and Run again.
test_that("gap probe: a changed choice and a second Run press after Run", .gp_case("changed", function(driver) {
  .gp_choose(driver)
  driver$run_js(paste0("__mark('CLICK run');", .gp_run, "setTimeout(function(){__mark('CHANGE k=2 method=quantile');",
    .gp_number("ruv_k_user", 2), .gp_radio("norm_method", "quantile"),
    "},500); setTimeout(function(){__mark('CLICK run again');", .gp_run, "},1800); true"))
  .gp_wait_done(driver)
}))

# 3. Run, and half a second later Reset.
test_that("gap probe: Reset after Run", .gp_case("reset", function(driver) {
  .gp_choose(driver)
  driver$run_js(paste0("__mark('CLICK run');", .gp_run, "setTimeout(function(){__mark('CLICK reset');",
    .gp_button("reset_normalization"), "},500); true"))
  .gp_wait_done(driver)
}))

# 4. The design and the rule chosen at once, before the app has answered the design.
test_that("gap probe: the rule chosen right after the design", .gp_case("rule", function(driver) {
  driver$run_js(paste0("__mark('CHOOSE design, rule user');", .gp_radio("ruv_design", "groups_all_features"),
    .gp_radio("ruv_k_rule", "user"), "true"))
  Sys.sleep(15)
  e2e_wait_for_idle(driver, timeout = 240000L)
}))

# 5. The same, with the number typed and Run pressed at once.
test_that("gap probe: design, rule, number and Run at once", .gp_case("rulerun", function(driver) {
  driver$run_js(paste0("__mark('CHOOSE design, rule user, k=1, run');", .gp_radio("ruv_design", "groups_all_features"),
    .gp_radio("ruv_k_rule", "user"), .gp_number("ruv_k_user", 1), .gp_run, "true"))
  .gp_wait_done(driver)
}))
