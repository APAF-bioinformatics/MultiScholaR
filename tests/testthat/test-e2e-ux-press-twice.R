library(testthat)

# A second press of a step button while its step runs, in the app: it is not sent and the step runs once.

test_that("UXP MaxQuant LFQ: a second press of Normalise, Skip or Export while the step runs does not run it twice", {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["prot_lfq"]]
  case_id <- "UXP-lfq"
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  norm <- function(input) e2e_input_id("proteomics", "norm", input)
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", assert_digest = TRUE, timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
    e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
    e2e_run_prot_protein_qc(driver, timeout = 180000L)
    e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
    e2e_switch_workflow_tab(driver, "proteomics", "normalization")
    e2e_wait_for_selector(driver, "prot-tab-normalization", timeout = 60000L)
    e2e_set_input_and_idle(driver, norm("ruv_mode"), "skip", timeout = 120000L)
    # What the page does: every notice as it appears, and every press that reaches the server.
    # A notice is read once its text is there; a rewritten notice (same id) counts again.
    driver$run_js(paste0("window.__said = []; window.__sent = [];",
      "setInterval(function() { document.querySelectorAll('.shiny-notification-content-text').forEach(function(c) {",
      "var x = c.firstChild; if (x && !x.__msr && c.innerText) { x.__msr = 1; window.__said.push(c.innerText); } }); }, 50);",
      "var t0 = Date.now(); window.__log = [];",
      "var log = function(w) { window.__log.push((Date.now() - t0) + ' ' + w); };",
      "$(document).on('shiny:inputchanged', function(e) { if (/(run_normalization|skip_correlation_filter|export_filtered_session)$/",
      ".test(e.name)) { window.__sent.push(e.name.replace(/.*-/, '')); log('sent'); } });",
      # When the button is held or let go, and when a step starts and ends, for reading a failure.
      "$(document).on('shiny:message', function(e) { var m = e.message.custom && e.message.custom['msr-step'];",
      "if (m) log('step ' + m.running); });",
      "new MutationObserver(function(all) { all.forEach(function(r) { var b = r.target, held = b.classList.contains('msr-pressed');",
      "if (/(run_normalization|skip_correlation_filter|export_filtered_session)$/.test(b.id) && held !== !!b.__held) {",
      "b.__held = held; log(held ? 'held' : 'free'); } }); }).observe(document.body,",
      "{subtree: true, attributes: true, attributeFilter: ['class']}); true"))
    element <- function(input) sprintf("document.getElementById(%s)", jsonlite::toJSON(norm(input), auto_unbox = TRUE))
    said <- function(text) driver$get_js(sprintf(
      "window.__said.filter(function(t) { return t.indexOf(%s) >= 0; }).length", jsonlite::toJSON(text, auto_unbox = TRUE)))
    sent <- function(input) driver$get_js(sprintf(
      "window.__sent.filter(function(t) { return t === '%s'; }).length", input))
    twice <- function(input, done, after) {
      e2e_wait_for_js(driver, sprintf("(function(b) { return !!b && !b.disabled && b.offsetParent !== null; })(%s)",
        element(input)), timeout = 120000L)
      driver$run_js(sprintf("%s.click(); true", element(input)))
      Sys.sleep(after)
      # Read and pressed in one go: had the step already reported when the second press was made?
      before <- driver$get_js(sprintf(paste0("(function(b) { var r = [b.classList.contains('msr-pressed'), b.disabled,",
        " window.__said.some(function(t) { return t.indexOf(%s) >= 0; })].join(); b.click(); return r; })(%s)"),
        jsonlite::toJSON(done, auto_unbox = TRUE), element(input)))
      e2e_wait_for_js(driver, sprintf("window.__said.some(function(t) { return t.indexOf(%s) >= 0; })",
        jsonlite::toJSON(done, auto_unbox = TRUE)), timeout = 240000L)
      Sys.sleep(15) # a second run would report within this time
      cat("UXP", input, "| held,disabled,reported at the second press:", before, "| presses sent:", sent(input),
        "| times done:", said(done), "| notices:", paste(gsub("\\s+", " ", unlist(driver$get_js("window.__said"))),
          collapse = " // "), "\n")
      cat("UXPLOG", input, paste(unlist(driver$get_js("window.__log")), collapse = "; "), "\n")
      driver$run_js("window.__said = []; window.__log = []; true")
      list(sent = sent(input), done = said(done), before = before)
    }
    results <- list(run_normalization = twice("run_normalization", "Normalization completed", 1.5))
    normalised <- results$run_normalization
    e2e_set_input_and_idle(driver, norm("norm_qc_tabs"), "Correlation Filtering", timeout = 240000L)
    results$skip_correlation_filter <- twice("skip_correlation_filter", "Correlation filtering skipped", 1.5)
    results$export_filtered_session <- twice("export_filtered_session", "Filtered session data exported successfully", 1.5)
    # A press made after the step has reported is a new one; before that it is not sent.
    for (input in names(results)) {
      if (endsWith(results[[input]]$before, "false")) {
        expect_identical(as.integer(results[[input]]$sent), 1L, label = paste(input, "presses sent"))
      }
    }
    expect_match(results$run_normalization$before, "false$")
  })
})
