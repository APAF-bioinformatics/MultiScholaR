library(testthat)
# Audit journey, synthetic data: the PSM mapping table while it is uploading, a broken upload, and script inputs.
J <- function(x) jsonlite::toJSON(x, auto_unbox = TRUE)
rd <- function(f, ok, s = 90) { end <- Sys.time() + s; repeat { v <- f(); if (isTRUE(ok(v)) || Sys.time() > end) return(v); Sys.sleep(0.3) } }
app <- function(id, omic, code) {
  skip_if_no_e2e_browser()
  root <- file.path(tempdir(), paste0(id, "-", Sys.getpid())); dir.create(root)
  driver <- e2e_new_app_driver(case_id = id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  e2e_with_failure_artifacts(driver, id, {
    e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
    e2e_select_omics(driver, omic, timeout = 60000L)
    e2e_complete_project_setup(driver, "aud", root, timeout = 60000L)
    Sys.sleep(5)
    driver$get_js(paste0("window.__seen=[]; new MutationObserver(function(){",
      "document.querySelectorAll('.shiny-notification-content-text').forEach(function(e){var t=e.innerText.trim();",
      "if(t && window.__seen.indexOf(t)<0) window.__seen.push(t);});}).observe(document.body,{childList:true,subtree:true,characterData:true}); true"))
    code(driver, root)
  })
}
seen <- function(d) paste(unlist(d$get_js("window.__seen")), collapse = " | ")
pid <- function(x) e2e_input_id("proteomics", "import", x)
state <- function(d) d$get_js(sprintf(paste0("(function(){var b=document.getElementById(%s),p=document.getElementById(%s),n=document.getElementById(%s);",
  "return {cls:b?b.className:'absent',aria:b?b.getAttribute('aria-disabled'):'',disabled:b?b.disabled:null,presses:b?Number(window.jQuery(b).data('val')||0):-1,",
  "note:n?n.innerText:'',active:!!p&&p.classList.contains('active'),vis:p?p.style.visibility:'',bar:p?p.innerText:'',",
  "danger:!!p&&!!p.querySelector('.progress-bar-danger'),file:p?p.parentElement.querySelector('input[type=text]').value:''};})()"),
  J(pid("psm_confirm")), J(pid("psm_mapping_standard_progress")), J(pid("psm_confirm-loading"))))
say <- function(...) cat("\nAUD", ..., "\n")
up <- function(d, input, path) do.call(d$upload_file, c(stats::setNames(list(path), input), list(wait_ = FALSE)))
speed <- function(d, b) d$get_chromote_session()$Network$emulateNetworkConditions(offline = FALSE, latency = 0, downloadThroughput = -1, uploadThroughput = b)
result <- function(d) d$get_js("(function(){var t=document.body.innerText; var m=t.match(/Of [0-9,]+ matches[^\\n]*/); return m?m[0]:'';})()")
table_file <- function(root, name, plex, pad) {
  path <- file.path(root, name)
  writeLines(c("spectrum_file\tplex\tnote", paste("f1.raw", plex[[1]], strrep("n", pad), sep = "\t"), paste("f2.raw", plex[[2]], strrep("n", pad), sep = "\t")), path)
  path
}
ready <- function(d, root) {
  psm <- kit302WritePsm(kit302PlantedPsms(), file.path(root, "synthetic_PSMs.txt"))
  fasta <- file.path(root, "s.fasta")
  writeLines(unlist(lapply(c("A", "B", "C"), function(p) c(sprintf(">sp|%s|%s_HUMAN One OS=Homo sapiens OX=9606 GN=G%s PE=1 SV=1", p, p, p), "MKWVTFISLL"))), fasta)
  e2e_upload_file(d, pid("search_results_standard"), psm)
  e2e_upload_file(d, pid("fasta_file_standard"), fasta)
  e2e_wait_for_idle(d, timeout = 120000L)
  e2e_wait_for_input_id(d, pid("psm_confirm"), timeout = 120000L)
  Sys.sleep(2)
  d$get_chromote_session()$Network$enable()
}
press <- function(d) d$run_js(sprintf("document.getElementById(%s).click();", J(pid("psm_confirm"))))

test_that("A1 presses while the mapping table is uploading", {
  app("AUD-A1", "proteomics", function(d, root) {
    ready(d, root)
    map <- table_file(root, "one.tsv", c("x", "x"), 1500000)
    speed(d, 150000)
    up(d, pid("psm_mapping_standard"), map)
    st <- rd(function() state(d), function(s) isTRUE(s$active))
    Sys.sleep(1); say("during", J(state(d)))
    press(d); Sys.sleep(1); say("after a click", J(state(d)))
    d$run_js(sprintf("document.getElementById(%s).focus();", J(pid("psm_confirm"))))
    s <- d$get_chromote_session()
    for (type in c("keyDown", "keyUp")) s$Input$dispatchKeyEvent(type = type, key = "Enter", code = "Enter", windowsVirtualKeyCode = 13, text = if (type == "keyDown") "\r")
    Sys.sleep(1); say("after Enter", J(state(d)))
    press(d); press(d); Sys.sleep(1); say("after two quick clicks", J(state(d)), "| seen", seen(d), "| result", result(d))
    st <- rd(function() state(d), function(s) !isTRUE(s$active), 120)
    speed(d, -1); e2e_wait_for_idle(d, timeout = 120000L); Sys.sleep(5)
    say("arrived", J(state(d)), "| result", result(d))
    early <- result(d)
    if (!nzchar(early)) { press(d); Sys.sleep(5); e2e_wait_for_idle(d, timeout = 120000L) }
    r <- rd(function() result(d), nzchar, 60)
    say("A1 RESULT:", r, "| seen", seen(d))
    expect_match(r, "set by the table you gave")
  })
})

test_that("A2 a replacement table whose upload breaks, then a press", {
  app("AUD-A2", "proteomics", function(d, root) {
    ready(d, root)
    up(d, pid("psm_mapping_standard"), table_file(root, "first.tsv", c("x", "x"), 10))
    rd(function() state(d), function(s) identical(s$bar, "Upload complete")); say("first table", J(state(d)))
    d$get_chromote_session()$Network$setBlockedURLs(urls = list("*/upload/*"))
    up(d, pid("psm_mapping_standard"), table_file(root, "second.tsv", c("x", "y"), 10))
    Sys.sleep(5); say("second table broke", J(state(d)))
    d$get_chromote_session()$Network$setBlockedURLs(urls = list())
    press(d); Sys.sleep(5); e2e_wait_for_idle(d, timeout = 120000L)
    say("A2 RESULT:", rd(function() result(d), nzchar, 60), "| seen", seen(d))
    expect_true(nzchar(result(d)))
  })
})

test_that("A3 the only table's upload breaks, then a press", {
  app("AUD-A3", "proteomics", function(d, root) {
    ready(d, root)
    d$get_chromote_session()$Network$setBlockedURLs(urls = list("*/upload/*"))
    up(d, pid("psm_mapping_standard"), table_file(root, "only.tsv", c("x", "x"), 10))
    Sys.sleep(5); say("only table broke", J(state(d)))
    d$get_chromote_session()$Network$setBlockedURLs(urls = list())
    press(d); Sys.sleep(5); e2e_wait_for_idle(d, timeout = 120000L)
    say("A3 RESULT:", rd(function() result(d), nzchar, 60), "| seen", seen(d))
    expect_true(nzchar(result(d)))
  })
})

for (omic in c("metabolomics", "proteomics")) local({
  omic <- omic
  test_that(paste("B script inputs", omic), {
    app(paste0("AUD-B-", omic), omic, function(d, root) {
      lane <- read_e2e_manifest()[[if (omic == "proteomics") "prot_dia" else "metab_lc"]]
      e2e_upload_lane_inputs(d, lane)
      e2e_click_process_import(d, omic)
      e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = 180000L)
      e2e_switch_workflow_tab(d, omic, if (omic == "proteomics") "design_matrix" else "design", timeout = 180000L)
      id <- function(x) e2e_input_id(omic, "design", paste0("builder-", x))
      e2e_set_input_and_idle(d, id("main_tabs"), "Assign Metadata", timeout = 60000L)
      runs <- e2e_selectize_option_values(d, id("selected_runs"), timeout = 60000L)
      gone <- function() d$get_js("(function(){return !!document.getElementById('shiny-disconnected-overlay')||!!document.getElementById('msr-disconnect-box')||!Shiny.shinyapp.isConnected();})()")
      d$get_js(sprintf("Shiny.setInputValue('%s',%s); Shiny.setInputValue('%s','WT'); Shiny.setInputValue('%s',null); Shiny.setInputValue('%s',Math.random(),{priority:'event'}); true",
        id("selected_runs"), jsonlite::toJSON(runs[1:2]), id("factor1_select"), id("factor2_select"), id("assign_metadata")))
      Sys.sleep(6); one <- gone(); say("B", omic, "no second factor sent: session ended =", one)
      expect_false(one)
      if (!one) {
        d$get_js(sprintf("Shiny.setInputValue('%s',%s); Shiny.setInputValue('%s','median'); Shiny.setInputValue('%s',Math.random(),{priority:'event'}); true",
          id("tech_rep_samples"), jsonlite::toJSON(runs[1:2]), id("tech_rep_assignment_mode"), id("assign_tech_reps")))
        Sys.sleep(6); say("B", omic, "unknown mode: session ended =", gone(), "| seen", seen(d)); expect_false(gone())
      }
    })
  })
})
