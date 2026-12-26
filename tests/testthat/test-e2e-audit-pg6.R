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



tick <- function(d, ms = NULL, sleep = 0) { f <- file.path(.mk, "tick"); if (is.null(ms)) unlink(f) else writeLines(as.character(c(ms, sleep)), f); d$run_js(sprintf("window.__tick=%s;true", if (is.null(ms)) "0" else "1")); Sys.sleep(2) }
.ready <- function(case_id) { d <- .start(case_id)
  e2e_run_prot_protein_qc(d, timeout = 300000L); e2e_wait_for_step_status(d, "proteomics", "quality_control", "complete", timeout = 180000L)
  e2e_switch_workflow_tab(d, "proteomics", "normalization"); e2e_wait_for_selector(d, "prot-tab-normalization", timeout = 60000L); .quiet(d)
  e2e_set_input_and_idle(d, norm("ruv_mode"), "skip", timeout = 120000L); d }
.da <- function(d) { e2e_switch_workflow_tab(d, "proteomics", "differential_expression"); e2e_wait_for_selector(d, "prot-tab-da", timeout = 60000L); e2e_click_da_load_session(d, "proteomics"); .quiet(d); Sys.sleep(3) }
again <- function(n, d, label, ...) for (i in seq_len(n)) { Sys.sleep(stats::runif(1)); .case(d, sprintf("%s %d", label, i), ..., limit = 90) }
rn <- norm("run_normalization"); sk <- norm("skip_correlation_filter"); ex <- norm("export_filtered_session"); rd <- da("run_da_analysis"); re <- en("run_enrichment_analysis")

test_that("quiet page", {
  d <- .ready("PG6Q"); withr::defer(e2e_stop_driver(d))
  again(1, d, "Q0_normalise", rn, short); e2e_set_input_and_idle(d, norm("norm_qc_tabs"), "Correlation Filtering", timeout = 240000L)
  again(20, d, "Q1_slowskip", sk, c(700, 1500, 3000), "press|skip|5|ok")
  again(40, d, "Q2_export", ex, c(700, 1300))
  .da(d); again(25, d, "Q3_DA", rd, c(700, 1500, 3000)); .say("QUIET COMPLETE"); expect_true(TRUE)
})

test_that("redrawing page", {
  d <- .ready("PG6R"); withr::defer(e2e_stop_driver(d)); kill <- function(op = "WORKER") function() .kill(op)
  tick(d, 50); again(6, d, "R_refused", rn, short, "launch|.|0|error"); again(4, d, "R_error", rn, short, "worker|.|3|error")
  again(3, d, "R_killed", rn, c(700, 1500, 3000), "worker|.|60|ok", list(`8` = kill())); again(3, d, "R_normalise", rn, short)
  tick(d); e2e_set_input_and_idle(d, norm("norm_qc_tabs"), "Correlation Filtering", timeout = 240000L); tick(d, 50)
  again(10, d, "R_slowskip", sk, c(700, 1500, 3000), "press|skip|5|ok"); again(20, d, "R_export", ex, c(700, 1300))
  tick(d, 50, 0.25); again(8, d, "H_export", ex, c(700, 1300)); again(4, d, "H_refused", rn, short, "launch|.|0|error"); again(3, d, "H_error", rn, short, "worker|.|3|error")
  tick(d); .case(d, "normalise for the next part", rn, short); .case(d, "skip for the next part", sk, 700); .case(d, "export for the next part", ex, 700); .da(d); tick(d, 50)
  again(10, d, "R_DA", rd, c(700, 1500, 3000)); again(4, d, "R_DAerror", rd, short, "worker|.|3|error"); again(2, d, "R_DAkilled", rd, c(700, 3000), "worker|publication|60|ok", list(`14` = kill()))
  tick(d, 50, 0.25); again(3, d, "H_DA", rd, c(700, 1500, 3000)); tick(d); .case(d, "DA for the next part", rd, short); e2e_click_optional_input_id(d, da("acknowledge_qvalue_warning"))
  tab(d, "enrichment_analysis")(); e2e_wait_for_selector(d, "prot-tab-enrichment", timeout = 60000L); .quiet(d); e2e_set_input_and_idle(d, en("organism_taxid"), "9606"); try(e2e_set_input_and_idle(d, en("enrichment_method_tabs"), "gprofiler2"))
  for (x in c("up_cutoff", "down_cutoff")) e2e_set_input_and_idle(d, en(x), 0); e2e_set_input_and_idle(d, en("q_cutoff"), 1); bg <- function(s) writeLines(as.character(s), file.path(.mk, "bg"))
  for (h in list(c(50, 0), c(50, 0.25))) { tick(d, h[[1L]], h[[2L]]); p <- if (h[[2L]] > 0) "H_" else "R_"
    bg(60); again(4, d, paste0(p, "enrichcancel"), re, c(700, 1500), NULL, list(`4` = one(d, en("enrichment_cancel")))); again(2, d, paste0(p, "enrichkilled"), re, c(700, 1500), NULL, list(`5` = kill("BGPID")))
    bg(3); again(2, d, paste0(p, "enricherror"), re, c(700, 1500)) }
  tick(d, 50); writeLines("worker|.|40|ok", file.path(.mk, "control")); d$run_js(sprintf("window.__ev=[];pr(%s,true);true", .q(rd))); Sys.sleep(6)
  .say("LOST before | held", d$get_js("document.querySelectorAll('.msr-pressed').length")); d$run_js("Shiny.shinyapp.$socket.close();true"); Sys.sleep(3); .say("LOST after | held", d$get_js("document.querySelectorAll('.msr-pressed').length"))
  .say("REDRAW COMPLETE"); expect_true(TRUE)
})
