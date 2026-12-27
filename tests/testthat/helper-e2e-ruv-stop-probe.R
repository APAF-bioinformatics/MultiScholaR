# Probe (not for merge): metabolomics with RUV up to the session export, repeated, with the page watched from the click.
# Made-up data only.

.probe_window <- function(file_no, i) {
  lane <- read_e2e_manifest()[["metab_combined"]]
  label <- sprintf("PROBE-%02d-%d", file_no, i)
  root <- file.path(tempdir(), paste0(label, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- e2e_metabolomics_project_paths(root, label)
  input <- function(tab, id) e2e_input_id("metabolomics", tab, id)
  say <- function(...) cat("\nPROBE", label, ..., "\n")
  driver <- e2e_new_app_driver(case_id = label, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  e2e_wait_for_selector(driver, "tile-metabolomics", timeout = 60000L)
  e2e_select_omics(driver, "metabolomics", timeout = 60000L)
  e2e_complete_project_setup(driver, label, root, timeout = 60000L)
  e2e_wait_for_idle(driver, timeout = 240000L)
  e2e_upload_lane_inputs(driver, lane)
  e2e_click_process_import(driver, "metabolomics")
  if (exists("e2e_answer_start_again")) e2e_answer_start_again(driver)
  e2e_wait_for_step_status(driver, "metabolomics", "setup_import", "complete", timeout = 180000L)
  e2e_complete_metab_design_from_manifest(driver, lane, timeout = 180000L)
  e2e_wait_for_step_status(driver, "metabolomics", "design_matrix", "complete", timeout = 180000L)
  e2e_run_metab_qc_finalize(driver, timeout = 180000L)
  e2e_wait_for_step_status(driver, "metabolomics", "quality_control", "complete", timeout = 180000L)
  e2e_switch_workflow_tab(driver, "metabolomics", "norm", timeout = 240000L)
  e2e_set_input_and_idle(driver, input("norm", "apply_itsd"), FALSE, timeout = 240000L)
  e2e_set_input_and_idle(driver, input("norm", "ruv_design"), "groups_all_features", timeout = 240000L)
  e2e_set_input_and_idle(driver, input("norm", "ruv_k_rule"), "user", timeout = 240000L)
  e2e_set_input_and_idle(driver, input("norm", "ruv_k_user"), 1, timeout = 240000L)
  e2e_click_testid(driver, "metab-norm-run", timeout = 240000L)
  e2e_set_input_and_idle(driver, input("norm", "norm_qc_tabs"), "Correlation Filtering", timeout = 240000L)
  e2e_click_input_id(driver, input("norm", "skip_correlation_filter"), timeout = 240000L)

  js <- function(x) driver$get_js(x)
  js(paste0("window.__ev=[]; window.__msg=[]; window.__t0=performance.now();",
    "var log=function(k,x){window.__ev.push([k, Math.round(performance.now()-window.__t0), x||'']);};",
    "$(document).on('shiny:busy', function(){log('busy');}); $(document).on('shiny:idle', function(){log('idle');});",
    "$(document).on('shiny:recalculating', function(e){log('recalc', e.target && e.target.id);});",
    "new MutationObserver(function(){document.querySelectorAll('.shiny-notification, .modal-body').forEach(function(e){",
    "var t=e.textContent.replace(/\\s+/g,' ').trim().slice(0,200); if (t && window.__msg.indexOf(t)<0) {window.__msg.push(t);",
    "log('message', t);}});}).observe(document.body,{childList:true,subtree:true,characterData:true}); true"))
  files <- function() {
    found <- list.files(paths$source_dir, pattern = "session|[.]msdia|latest", full.names = TRUE)
    if (!length(found)) return("none")
    paste(sprintf("%s(%.0f)", basename(found), file.size(found)), collapse = " ")
  }
  snapshot <- function(at) {
    state <- js(paste0("JSON.stringify({busy: document.documentElement.classList.contains('shiny-busy'),",
      "shown: Array.from(document.querySelectorAll('.shiny-notification, .modal-body, .progress-message, .progress-detail'))",
      ".map(function(e){return e.textContent.replace(/\\s+/g,' ').trim().slice(0,200);}),",
      "recalculating: Array.from(document.querySelectorAll('.recalculating')).map(function(e){return e.id;}).slice(0,10)})"))
    say("at", at, "s: page", state, "| files:", files())
  }
  clicked <- Sys.time()
  js("window.__t0=performance.now(); window.__ev=[]; true")
  e2e_call_driver_method(driver, "click", selector = e2e_selector("metab-norm-export-session"))
  elapsed <- function() as.numeric(difftime(Sys.time(), clicked, units = "secs"))
  # The test's own wait: 200 ms of quiet within 30 s.
  stopped <- tryCatch({
    driver$wait_for_idle(duration = 200, timeout = 30000)
    FALSE
  }, error = function(error) TRUE)
  say("the test's own wait:", if (stopped) "STOPPED" else "passed", "after", round(elapsed(), 1), "s")
  snapshot(round(elapsed()))
  exported <- function() any(grepl("exported successfully|Export error|was not", unlist(js("window.__msg"))))
  checks <- c(45, 60, 90, 120, 180, 300, 450)
  while (elapsed() < 600) {
    done <- exported() && !isTRUE(js("document.documentElement.classList.contains('shiny-busy')"))
    if (done) break
    if (length(checks) && elapsed() > checks[[1L]]) {
      snapshot(checks[[1L]])
      checks <- checks[-1L]
    }
    Sys.sleep(1)
  }
  say("export message and quiet page after", round(elapsed(), 1), "s; exported:", exported(), "| files:", files())
  quiet_from <- js("performance.now()-window.__t0")
  Sys.sleep(20)
  events <- js("window.__ev")
  kind <- vapply(events, function(e) e[[1L]], "")
  at <- vapply(events, function(e) as.numeric(e[[2L]]), 0)
  busy <- at[kind == "busy"]
  idle <- at[kind == "idle"]
  spans <- vapply(busy, function(from) {
    to <- idle[idle >= from]
    if (length(to)) to[[1L]] - from else NA_real_
  }, 0)
  # The first quiet of 200 ms after the click, which is what the test waits for.
  first_quiet <- NA_real_
  for (to in idle) {
    nxt <- busy[busy > to]
    if (!length(nxt) || nxt[[1L]] - to >= 200) {
      first_quiet <- to
      break
    }
  }
  say("first quiet at", round(first_quiet / 1000, 1), "s; busy spells", length(busy), "; longest",
    round(max(c(0, spans), na.rm = TRUE) / 1000, 1), "s; spells in the 20 s after it settled", sum(busy > quiet_from))
  for (e in events[kind == "message"]) say("message at", round(e[[2L]] / 1000, 1), "s:", e[[3L]])
  recalc <- vapply(events[kind == "recalc"], function(e) as.character(e[[3L]]), "")
  if (length(recalc)) say("redrawn:", paste(names(table(recalc)), as.integer(table(recalc)), collapse = "; "))
  log <- as.character(driver$get_logs()$message)
  mark <- grep("EXPORT NORMALIZED SESSION BUTTON CLICKED", log)
  if (length(mark)) {
    after <- log[seq(mark[[1L]], length(log))]
    keep <- grepl("EXPORT|session|Session|archive|worker|ERROR|WARN", after)
    for (line in utils::head(after[keep], 30L)) say("log:", substr(line, 1L, 220L))
  }
  say("RESULT stopped", stopped, "first_quiet", round(first_quiet / 1000, 1), "exported", exported())
}

.probe_file <- function(file_no, windows = 5L) {
  skip_if_no_e2e_browser()
  withr::local_envvar(MULTISCHOLAR_E2E_RUV_PANEL = "1")
  for (i in seq_len(windows)) {
    tryCatch(.probe_window(file_no, i), error = function(error) {
      cat("\nPROBE", file_no, i, "ERROR", conditionMessage(error), "\n")
    })
    succeed()
  }
}
