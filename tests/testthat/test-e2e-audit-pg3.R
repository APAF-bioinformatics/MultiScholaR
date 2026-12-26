library(testthat)
# Audit tooling, never merged: the press guard with slow, failing, killed and refused steps, in the app with worker processes.
.kill <- function(op = "WORKER") { x <- grep(paste0(" ", op, " "), readLines(file.path(.mk, "marks")), value = TRUE); pid <- as.integer(sub(".* (\\d+) *$", "\\1", utils::tail(x, 1L))); cat("     KILL", pid, tools::pskill(pid, 9L), "\n") }
.case <- function(d, label, id, at, control = NULL, during = list(), limit = 400) {
  .quiet(d); .arm(d); .marks(); if (!is.null(control)) writeLines(control, file.path(.mk, "control"))
  d$run_js(sprintf("window.__ev=[];pr(%s,true);[%s].forEach(function(t){setTimeout(function(){pr(%s,false)},t)});true", .q(id), paste(round(at), collapse = ","), .q(id)))
  t0 <- Sys.time(); for (k in seq_along(during)) { w <- as.numeric(names(during)[k]) - as.numeric(difftime(Sys.time(), t0, units = "secs")); if (w > 0) Sys.sleep(w); try(during[[k]]()) }
  w <- max(at) / 1000 + 0.5 - as.numeric(difftime(Sys.time(), t0, units = "secs")); if (w > 0) Sys.sleep(w)
  s <- .quiet(d, limit); .tell(d, label, s); left <- file.exists(file.path(.mk, "control")); if (left) { cat("     CONTROL NOT USED\n"); unlink(file.path(.mk, "control")) }
}
short <- c(150, 700, 1500, 2300, 3100, 4700, 7000)
long <- function(s) cumsum(c(150, 550, 800, stats::runif(ceiling(s / 1.1), 700, 1500)))
.start <- function(case_id) {
  lane <- read_e2e_manifest()[["prot_lfq"]]; root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid())); dir.create(root, recursive = TRUE, showWarnings = FALSE)
  d <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
  e2e_wait_for_selector(d, "tile-proteomics", timeout = 60000L); e2e_select_omics(d, "proteomics", assert_digest = TRUE, timeout = 60000L)
  e2e_complete_project_setup(d, case_id, root, timeout = 60000L); e2e_wait_for_selector(d, "prot-tab-setup", timeout = 60000L)
  guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
  e2e_upload_lane_inputs(d, lane); e2e_click_process_import(d, "proteomics"); e2e_wait_for_step_status(d, "proteomics", "setup_import", "complete", timeout = 120000L)
  e2e_complete_prot_design_from_manifest(d, lane, timeout = 120000L); e2e_wait_for_step_status(d, "proteomics", "design_matrix", "complete", timeout = 120000L); d }
norm <- function(x) e2e_input_id("proteomics", "norm", x); da <- function(x) e2e_input_id("proteomics", "da", x); en <- function(x) e2e_input_id("proteomics", "enrich", x)
one <- function(d, id) function() d$run_js(sprintf("pr(%s,true);true", .q(id)))
tab <- function(d, x) function() e2e_switch_workflow_tab(d, "proteomics", x)


test_that("repeats", {
  d <- .start("PG3"); withr::defer(e2e_stop_driver(d))
  e2e_run_prot_protein_qc(d, timeout = 300000L); e2e_wait_for_step_status(d, "proteomics", "quality_control", "complete", timeout = 180000L)
  e2e_switch_workflow_tab(d, "proteomics", "normalization"); e2e_wait_for_selector(d, "prot-tab-normalization", timeout = 60000L); .quiet(d)
  e2e_set_input_and_idle(d, norm("ruv_mode"), "skip", timeout = 120000L); .case(d, "R0 normalise", norm("run_normalization"), short)
  e2e_set_input_and_idle(d, norm("norm_qc_tabs"), "Correlation Filtering", timeout = 240000L)
  hist <- function() paste(e2e_digest_r6_state_history(e2e_state_digest(d, timeout = 60000L), "proteomics"), collapse = ">")
  cat("     HISTORY", hist(), "\n")
  for (i in 1:25) { Sys.sleep(stats::runif(1)); .case(d, sprintf("R1 skip %d", i), norm("skip_correlation_filter"), c(700, 1500, 3000)) ; if (i %% 5 == 1) cat("     HISTORY", hist(), "\n") }
  for (i in 1:40) { Sys.sleep(stats::runif(1)); .case(d, sprintf("R2 export %d", i), norm("export_filtered_session"), c(700, 1300)) }
  e2e_switch_workflow_tab(d, "proteomics", "differential_expression"); e2e_wait_for_selector(d, "prot-tab-da", timeout = 60000L); e2e_click_da_load_session(d, "proteomics"); .quiet(d); Sys.sleep(3)
  for (i in 1:25) { Sys.sleep(stats::runif(1)); .case(d, sprintf("R3 DA %d", i), da("run_da_analysis"), c(700, 1500, 3000)) }
  .say("REPEATS COMPLETE"); expect_true(TRUE)
})

test_that("two omics", {
  case_id <- "PG4"; root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid())); dir.create(root, recursive = TRUE, showWarnings = FALSE); m <- read_e2e_manifest()
  d <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L); withr::defer(e2e_stop_driver(d))
  e2e_wait_for_selector(d, "tile-proteomics", timeout = 60000L); e2e_select_omics(d, c("proteomics", "lipidomics"), timeout = 60000L); e2e_complete_project_setup(d, case_id, root, timeout = 60000L); .quiet(d)
  .say("TABS", paste(unlist(d$get_js("Array.from(document.querySelectorAll('a[data-value]')).filter(function(a){return a.offsetParent}).map(function(a){return a.getAttribute('data-value')+'='+a.innerText.trim()})")), collapse = " ; "))
  omic <- function(x) { ok <- d$get_js(sprintf("(function(){var a=Array.from(document.querySelectorAll('a[data-value]')).find(function(a){return a.innerText.trim().toLowerCase()===%s});if(!a)return false;a.click();return true})()", .q(x))); if (!isTRUE(ok)) cat("     NO TAB", x, "\n"); Sys.sleep(2); .quiet(d) }
  omic0 <- function(x) d$run_js(sprintf("var a=Array.from(document.querySelectorAll('a[data-value]')).find(function(a){return a.innerText.trim().toLowerCase()===%s});if(a)a.click();true", .q(x)))
  omic("lipidomics"); lane <- m[["lipid_lcms_pos_neg"]] %||% m[[grep("^lipid", names(m), value = TRUE)[1L]]]
  e2e_upload_lane_inputs(d, lane); e2e_click_process_import(d, "lipidomics"); e2e_wait_for_step_status(d, "lipidomics", "setup_import", "complete", timeout = 120000L)
  e2e_complete_lipid_design_from_manifest(d, lane, timeout = 180000L); e2e_run_lipid_qc_finalize(d, timeout = 120000L); .quiet(d)
  e2e_switch_workflow_tab(d, "lipidomics", "norm"); ln <- function(x) e2e_input_id("lipidomics", "norm", x)
  e2e_set_input_and_idle(d, ln("apply_itsd"), FALSE); e2e_set_input_and_idle(d, ln("norm_method"), "none"); e2e_set_input_and_idle(d, ln("ruv_mode"), "skip"); .quiet(d)
  omic("proteomics"); lane <- m[["prot_lfq"]]; try(guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id)))
  e2e_upload_lane_inputs(d, lane); e2e_click_process_import(d, "proteomics"); e2e_wait_for_step_status(d, "proteomics", "setup_import", "complete", timeout = 120000L)
  e2e_complete_prot_design_from_manifest(d, lane, timeout = 120000L); e2e_switch_workflow_tab(d, "proteomics", "quality_control"); .quiet(d)
  pa <- "proteomics_workflow-quality_control-protein_qc-cleanup-apply_accession_cleanup"; lr <- ln("run_normalization")
  .case(d, "T1 proteomics cleanup 25 s; lipid normalise at 6 s, 8 s and 15 s in the other tab", pa, long(20), "worker|protein|25|ok", list(`3` = function() omic0("lipidomics"), `6` = one(d, lr), `8` = one(d, lr), `15` = one(d, lr)))
  omic("lipidomics"); .case(d, "T2 lipid normalise, first step 25 s; proteomics cleanup at 6 s and 9 s", lr, long(20), "worker|lipid|25|ok", list(`3` = function() omic0("proteomics"), `6` = one(d, pa), `9` = one(d, pa)))
  .say("TWO OMICS COMPLETE"); expect_true(TRUE)
})
