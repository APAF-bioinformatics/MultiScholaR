# Audit probe: does the shared upload helper wait for the file itself? The browser holds the FASTA upload back.
library(testthat)
say <- function(...) cat("UPL|", sprintf(...), "\n", sep = "")
id <- function(x) e2e_input_id("proteomics", "import", x)
seconds <- function(expr) { t <- Sys.time(); force(expr); as.numeric(difftime(Sys.time(), t, units = "secs")) }
start <- function(case_id, env = parent.frame()) {
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver), envir = env)
  e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
  e2e_select_omics(driver, "proteomics", timeout = 60000L)
  e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
  e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
  # mode: milliseconds a FASTA upload is held back, 'never' (never sent) or 'refuse' (the server answers with an error)
  driver$get_js(paste0("(function(){var send=XMLHttpRequest.prototype.send; window.__mode=0;",
    "XMLHttpRequest.prototype.send=function(body){var x=this, a=arguments, n=(body && body.name) || '';",
    "if (/[.]fasta$/.test(n) && window.__mode) { if (window.__mode==='never') return;",
    "if (window.__mode==='refuse') { x.open('POST','no-such-upload-target',true); return send.apply(x,a); }",
    "setTimeout(function(){send.apply(x,a);}, window.__mode); return; } return send.apply(x,a);};",
    "window.__seen=[]; new MutationObserver(function(){document.querySelectorAll('.shiny-notification').forEach(function(e){",
    "var t=e.innerText.trim(); if (t && window.__seen.indexOf(t)<0) window.__seen.push(t);});}).observe(document.body,",
    "{childList:true,subtree:true,characterData:true}); return true;})()"))
  driver
}
mode <- function(driver, value) driver$get_js(sprintf("window.__mode=%s; true", jsonlite::toJSON(value, auto_unbox = TRUE)))
bar <- function(driver, input = "fasta_file_standard") as.character(driver$get_js(sprintf(
  "(function(){var b=document.querySelector('[id=\"%s_progress\"] .progress-bar'); return b.textContent+' '+b.style.width+' '+b.className;})()",
  id(input))))
fasta <- function(name) {
  path <- file.path(tempfile("fasta-"), name)
  dir.create(dirname(path))
  file.copy(testthat::test_path("..", "testdata", "e2e", "prot_tmt_pd", "proteins.fasta"), path)
  path
}

test_that("UPL 1: a first import whose FASTA file arrives 40 s late completes", {
  skip_if_no_e2e_browser()
  driver <- start("upl-late")
  lane <- read_e2e_manifest()$prot_tmt
  mode(driver, 40000)
  say("1 the lane's uploads took %.1f s", seconds(e2e_upload_lane_inputs(driver, lane)))
  say("1 FASTA bar when the helper returned: %s", bar(driver))
  e2e_click_process_import(driver, "proteomics")
  Sys.sleep(3)
  say("1 notices after the press: %s", paste(unlist(driver$get_js("window.__seen")), collapse = " | "))
  e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 90000L)
})

test_that("UPL 2: without delay, a replaced file, a refused file, no waiting", {
  skip_if_no_e2e_browser()
  driver <- start("upl-replace")
  one <- fasta("one.fasta"); two <- fasta("two.fasta"); refused <- fasta("refused.fasta"); last <- fasta("last.fasta")
  say("2 plain upload took %.1f s; bar %s", seconds(e2e_upload_file(driver, id("fasta_file_standard"), one)), bar(driver))
  mode(driver, 40000)
  say("2 replaced file took %.1f s; bar %s", seconds(e2e_upload_file(driver, id("fasta_file_standard"), two)), bar(driver))
  expect_match(bar(driver), "Upload complete 100%", fixed = TRUE)
  expect_identical(driver$get_value(input = id("fasta_file_standard"))$name, "two.fasta")
  mode(driver, "refuse")
  expect_no_error(took <- seconds(e2e_upload_file(driver, id("fasta_file_standard"), refused)))
  say("2 refused file took %.1f s; bar %s", took, substr(bar(driver), 1L, 200L))
  mode(driver, 20000)
  took <- seconds(e2e_upload_file(driver, id("fasta_file_standard"), last, wait = FALSE))
  say("2 wait = FALSE took %.1f s; bar %s", took, bar(driver))
  expect_lt(took, 10)
})

test_that("UPL 3: an upload that never ends stops the wait with a clear text", {
  skip_if_no_e2e_browser()
  driver <- start("upl-never")
  mode(driver, "never")
  message <- NULL
  took <- seconds(message <- tryCatch({ e2e_upload_file(driver, id("fasta_file_standard"), fasta("never.fasta")); "(no error)" },
    error = conditionMessage))
  say("3 after %.1f s: %s", took, message)
  expect_match(message, "the upload of 'never.fasta' to proteomics_workflow-setup_import-fasta_file_standard has not ended; it stands at 0%", fixed = TRUE)
})
