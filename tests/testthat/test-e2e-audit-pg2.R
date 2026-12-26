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
.start <- function(case_id, both = FALSE) {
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

test_that("scenarios", {
  d <- .start("PG2"); withr::defer(e2e_stop_driver(d))
  e2e_switch_workflow_tab(d, "proteomics", "quality_control"); .quiet(d); .arm(d)
  .say("BUTTONS", paste(unlist(d$get_js("Array.from(document.querySelectorAll('.action-button')).filter(function(b){return new RegExp(window.__rx).test(b.id)&&b.offsetParent}).map(function(b){return b.id})")), collapse = " "))
  e2e_run_prot_protein_qc(d, timeout = 300000L); e2e_wait_for_step_status(d, "proteomics", "quality_control", "complete", timeout = 180000L)
  e2e_switch_workflow_tab(d, "proteomics", "normalization"); e2e_wait_for_selector(d, "prot-tab-normalization", timeout = 60000L); .quiet(d)
  e2e_set_input_and_idle(d, norm("ruv_mode"), "skip", timeout = 120000L); rn <- norm("run_normalization")
  .case(d, "normalise, refused before the worker starts", rn, short, "launch|.|0|error")
  .case(d, "normalise, error in the step after 5 s", rn, short, "worker|.|5|error")
  .case(d, "normalise, worker killed at 6 s", rn, long(8), "worker|.|60|ok", list(`6` = function() .kill()))
  .case(d, "normalise, 150 s step; other buttons at 20-40 s", rn, long(150), "worker|normali|150|ok", list(`20` = one(d, norm("export_filtered_session")), `24` = one(d, norm("skip_correlation_filter")),
    `28` = one(d, norm("apply_correlation_filter")), `32` = one(d, da("run_da_analysis")), `36` = one(d, norm("reset_normalization")), `40` = one(d, norm("export_filtered_session"))))
  .case(d, "normalise again, normal speed", rn, short)
  e2e_set_input_and_idle(d, norm("norm_qc_tabs"), "Correlation Filtering", timeout = 240000L)
  .case(d, "skip, next step slow 25 s", norm("skip_correlation_filter"), long(20), "worker|.|25|ok")
  .case(d, "export, 25 s", norm("export_filtered_session"), long(20), "worker|.|25|ok")
  .case(d, "export again, error", norm("export_filtered_session"), short, "worker|.|4|error")
  .case(d, "export again", norm("export_filtered_session"), short)
  e2e_switch_workflow_tab(d, "proteomics", "differential_expression"); e2e_wait_for_selector(d, "prot-tab-da", timeout = 60000L); e2e_click_da_load_session(d, "proteomics"); .quiet(d); Sys.sleep(3)
  rd <- da("run_da_analysis")
  .case(d, "DA, first contrast 130 s", rd, long(130), "worker|.|130|ok")
  .case(d, "DA, publication 20 s", rd, long(20), "worker|publication|20|ok")
  .case(d, "DA, error in a contrast", rd, short, "worker|.|4|error")
  .case(d, "DA, killed in the publication", rd, long(12), "worker|publication|60|ok", list(`10` = function() .kill()))
  .case(d, "DA, then another tab is opened at 2 s", rd, short, "worker|.|6|ok", list(`2` = tab(d, "normalization")))
  .case(d, "DA, normal", rd, short)
  e2e_click_optional_input_id(d, da("acknowledge_qvalue_warning"))
  tab(d, "enrichment_analysis")(); e2e_wait_for_selector(d, "prot-tab-enrichment", timeout = 60000L); .quiet(d)
  e2e_set_input_and_idle(d, en("organism_taxid"), "9606"); try(e2e_set_input_and_idle(d, en("enrichment_method_tabs"), "gprofiler2"))
  try({ v <- d$get_js(sprintf("(function(){var e=document.getElementById(%s);return e&&e.options.length?e.options[0].value:''})()", .q(en("selected_contrast")))); if (nzchar(v)) e2e_set_input_and_idle(d, en("selected_contrast"), v) })
  for (x in c("up_cutoff", "down_cutoff")) e2e_set_input_and_idle(d, en(x), 0)
  e2e_set_input_and_idle(d, en("q_cutoff"), 1); re <- en("run_enrichment_analysis"); bg <- function(s) writeLines(as.character(s), file.path(.mk, "bg"))
  bg(5); .case(d, "enrichment, error after 5 s", re, short)
  bg(60); .case(d, "enrichment, Cancel at 6 s", re, long(6), NULL, list(`6` = one(d, en("enrichment_cancel"))))
  bg(60); .case(d, "enrichment, killed at 6 s", re, long(6), NULL, list(`6` = function() .kill("BGPID")))
  bg(60); .case(d, "enrichment 60 s, DA 20 s pressed at 5 s, export at 40 s", re, long(50), NULL, list(`5` = function() { writeLines("worker|.|20|ok", file.path(.mk, "control")); one(d, rd)() }, `8` = one(d, rd), `40` = one(d, norm("export_filtered_session"))))
  bg(60); .case(d, "DA 15 s, enrichment 60 s pressed at 5 s", rd, long(12), "worker|.|15|ok", list(`5` = one(d, re), `40` = one(d, rd)))
  bg(45); .case(d, "enrichment twice in a row: Cancel at 4 s, run at 5 s, Cancel at 9 s", re, c(150, 700), NULL, list(`4` = one(d, en("enrichment_cancel")), `5` = one(d, re), `9` = one(d, en("enrichment_cancel"))))
  .say("SCENARIOS COMPLETE"); expect_true(TRUE)
})

test_that("connection", {
  for (how in c("socket", "reload")) { d <- .start(paste0("PG2", how))
    e2e_switch_workflow_tab(d, "proteomics", "quality_control"); .quiet(d); .arm(d); id <- "none"
    ids <- unlist(d$get_js("Array.from(document.querySelectorAll('.action-button')).filter(function(b){return /apply/.test(b.id)&&b.offsetParent&&!b.disabled}).map(function(b){return b.id})"))
    .say("QC buttons", paste(ids, collapse = " ")); id <- ids[[1L]]
    writeLines("worker|.|25|ok", file.path(.mk, "control")); d$run_js(sprintf("window.__ev=[];pr(%s,true);true", .q(id))); Sys.sleep(5)
    cut <- if (how == "socket") "Shiny.shinyapp.$socket.close();true" else "window.location.reload();true"; try(d$run_js(cut)); Sys.sleep(8)
    x <- try(d$get_js("({ev:window.__ev||[],held:document.querySelectorAll('.msr-pressed').length,running:Object.keys((window.msrDesktop||{}).running||{}).length,text:document.body.innerText.slice(0,300)})"))
    .say("CONNECTION", how, "|", paste(utils::capture.output(utils::str(x)), collapse = " ")); print(.marks())
    try(e2e_stop_driver(d)) }
  .say("CONNECTION COMPLETE"); expect_true(TRUE)
})
