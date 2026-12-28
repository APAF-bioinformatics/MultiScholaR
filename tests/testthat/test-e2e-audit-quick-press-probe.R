# Audit probe, not for merge: Skip and Export pressed too early, and Run, Skip and Export pressed without waiting. What the
# buttons look like, what the page says and what is written.
say <- function(...) cat("QP", ..., "\n")

quick_press <- function(omic, lane_id, ruv) {
  skip_if_no_e2e_browser()
  if (ruv) withr::local_envvar(MULTISCHOLAR_E2E_RUV_PANEL = "1")
  prot <- omic == "proteomics"
  lane <- read_e2e_manifest()[[lane_id]]
  case_id <- paste0("QP-", lane_id)
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  id <- function(input) e2e_input_id(omic, "norm", input)
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, timeout = 60000L)
  e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
  if (prot) guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
  e2e_upload_lane_inputs(driver, lane)
  e2e_click_process_import(driver, omic)
  e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 120000L)
  design <- list(proteomics = e2e_complete_prot_design_from_manifest, lipidomics = e2e_complete_lipid_design_from_manifest,
    metabolomics = e2e_complete_metab_design_from_manifest)[[omic]]
  design(driver, lane, timeout = 180000L)
  e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
  if (prot) e2e_run_prot_protein_qc(driver, timeout = 180000L) else
    list(lipidomics = e2e_run_lipid_qc_finalize, metabolomics = e2e_run_metab_qc_finalize)[[omic]](driver, timeout = 180000L)
  e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 180000L)
  e2e_switch_workflow_tab(driver, omic, if (prot) "normalization" else "norm", timeout = 240000L)
  if (!prot) e2e_set_input_and_idle(driver, id("apply_itsd"), FALSE, timeout = 240000L)
  if (ruv) {
    e2e_set_input_and_idle(driver, id("ruv_design"), "groups_all_features", timeout = 240000L)
    e2e_set_input_and_idle(driver, id("ruv_k_rule"), "user", timeout = 240000L)
    e2e_set_input_and_idle(driver, id("ruv_k_user"), 1, timeout = 240000L)
  } else e2e_set_input_and_idle(driver, id("ruv_mode"), "skip", timeout = 240000L)
  Sys.sleep(5); e2e_wait_for_idle(driver, timeout = 240000L)
  buttons <- c(run = "run_normalization", skip = "skip_correlation_filter", export = if (prot) "export_filtered_session" else "export_session")
  driver$run_js(paste0("window.qp={t0:Date.now(),log:[],said:[]};var L=function(w){qp.log.push((Date.now()-qp.t0)+' '+w);};",
    "$(document).on('shiny:inputchanged',function(e){if(/(run_normalization|skip_correlation_filter|export_session|export_filtered_session)$/.test(e.name))L('SENT '+e.name.replace(/.*-/,''));});",
    "$(document).on('shiny:busy shiny:idle',function(e){L(e.type.slice(6));});",
    "setInterval(function(){document.querySelectorAll('.shiny-notification').forEach(function(c){var x=c.innerText.replace(/\\s+/g,' ').trim();",
    "if(x&&qp.said.indexOf(x)<0){qp.said.push(x);L('SAID '+x.slice(0,220));}});},50);true"))
  look <- function(key) driver$get_js(sprintf(paste0("(function(b){if(!b)return 'absent';var s=getComputedStyle(b);return JSON.stringify({",
    "shown:b.offsetParent!==null,disabled:b.disabled,cls:b.className,opacity:s.opacity,cursor:s.cursor,label:b.innerText.trim()});})(document.getElementById('%s'))"), id(buttons[[key]])))
  press <- function(...) driver$run_js(paste0(paste0("document.getElementById('", id(buttons[c(...)]), "').click();", collapse = ""), "true"))
  written <- function() {
    f <- list.files(root, "filtered_session_latest[.]json$|session_data_latest[.]rds$|session.*latest", recursive = TRUE, full.names = TRUE)
    if (length(f)) paste(basename(f), format(file.mtime(f), "%H:%M:%S"), collapse = ", ") else "none"
  }
  history <- function(what) { Sys.sleep(1); say(lane_id, what, "| written:", written(), "| log:", paste(unlist(driver$get_js("qp.log")), collapse = " ; "))
    driver$run_js("qp.log=[];qp.said=[];qp.t0=Date.now();document.querySelectorAll('.shiny-notification-close').forEach(function(e){e.click();});true"); Sys.sleep(1) }
  tab <- function(name) e2e_set_input_and_idle(driver, id("norm_qc_tabs"), name, timeout = 240000L)
  done <- function(limit = 240) { until <- Sys.time() + limit
    while (Sys.time() < until && !any(grepl("exported successfully|xport error|refus|Error", unlist(driver$get_js("qp.said"))))) Sys.sleep(1); Sys.sleep(4) }

  test_that(paste(lane_id, "Skip and Export pressed before any run are answered"), {
    tab("Correlation Filtering"); driver$run_js("qp.log=[];qp.said=[];true")
    say(lane_id, "look skip before run", look("skip")); press("skip"); Sys.sleep(6)
    expect_gt(length(unlist(driver$get_js("qp.said"))), 0L, label = "notices after Skip before any run"); history("SKIP-BEFORE-RUN")
    say(lane_id, "look export before run", look("export")); press("export"); Sys.sleep(6)
    expect_gt(length(unlist(driver$get_js("qp.said"))), 0L, label = "notices after Export before any run"); history("EXPORT-BEFORE-RUN")
  })
  test_that(paste(lane_id, "Run, Skip, Export at once and spaced: the export comes and is told"), {
    for (gap in c(0, 1.5)) {
      before <- written()
      Sys.sleep(1.5)
      if (gap == 0) { press("run", "skip", "export"); say(lane_id, "looks right after", look("run"), look("skip"), look("export")) } else {
        press("run"); Sys.sleep(gap); say(lane_id, "while running: skip", look("skip")); press("skip"); Sys.sleep(gap)
        say(lane_id, "while running: export", look("export")); press("export"); Sys.sleep(0.3); say(lane_id, "export after its press", look("export"))
      }
      done()
      said <- unlist(driver$get_js("qp.said"))
      expect_true(any(grepl("exported successfully", said)), label = paste("export told, gap", gap))
      expect_false(identical(before, written()), label = paste("a new file, gap", gap))
      history(paste0("RUN-SKIP-EXPORT gap ", gap)); say(lane_id, "looks at the end", look("skip"), look("export"))
    }
  })
}
quick_press("lipidomics", "lipid_canonical", TRUE)
quick_press("metabolomics", "metab_gc", FALSE)
quick_press("proteomics", "prot_tmt", FALSE)
