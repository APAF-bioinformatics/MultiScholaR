library(testthat)

# Probe (not for merging): what the DA page shows when a sample has no batch. Lines start `PROBE`.

for (.uxd_call in parse(testthat::test_path("test-e2e-ux-fix-model.R"))) {
  if (is.call(.uxd_call) && identical(.uxd_call[[1L]], as.name("<-"))) eval(.uxd_call)
}
for (.trx_call in parse(testthat::test_path("test-e2e-trx-journey.R"))) {
  if (is.call(.trx_call) && identical(.trx_call[[1L]], as.name("<-"))) eval(.trx_call)
}

.pz_say <- function(driver, omic, when) {
  ids <- c(box = "formula_string", button = "run_da_analysis", why = "run_da_analysis_why", card = "da_card",
    bar = "bar_status", status = "da_status")
  ids <- vapply(ids, function(x) e2e_input_id(omic, "da", x), character(1))
  js <- sprintf(paste0("(function(ids){var o={};for(var k in ids){var e=document.getElementById(ids[k]);",
    "if(!e){o[k]=null;continue;}if(k==='box')o[k]=e.value;else if(k==='button')o[k]={disabled:e.disabled,",
    "cls:e.className,shown:e.offsetParent!==null,text:e.innerText};else o[k]={shown:e.offsetParent!==null,",
    "text:(e.innerText||e.textContent).replace(/\\s+/g,' ').slice(0,900)};}",
    "o.notices=Array.from(document.querySelectorAll('.shiny-notification')).map(function(n){return n.innerText.replace(/\\s+/g,' ').slice(0,900);});",
    "o.modal=Array.from(document.querySelectorAll('.modal-content')).map(function(n){return n.innerText.replace(/\\s+/g,' ').slice(0,600);});",
    "var n=document.querySelector('.tab-pane.active .omic-next');o.next=n?n.innerText.replace(/\\s+/g,' '):null;",
    "return JSON.stringify(o);})(%s)"), jsonlite::toJSON(as.list(ids), auto_unbox = TRUE))
  cat("\nPROBE", omic, "|", when, "|", driver$get_js(js), "\n")
}

.pz_clear <- function(driver) driver$get_js("document.querySelectorAll('.shiny-notification').forEach(function(e){e.remove();}); true")

.pz_press <- function(driver, omic, label) {
  run <- e2e_input_id(omic, "da", "run_da_analysis")
  .pz_say(driver, omic, paste(label, "before the press"))
  .pz_clear(driver)
  e2e_click_input_id(driver, run, timeout = 60000L)
  Sys.sleep(30)
  e2e_wait_for_idle(driver, timeout = 240000L)
  .pz_say(driver, omic, paste(label, "after a click"))
  # A press the page does not allow, sent past the greyed button: what the server does with it.
  .pz_clear(driver)
  driver$get_js(sprintf("Shiny.setInputValue(%s, 99, {priority:'event'}); true", jsonlite::toJSON(run, auto_unbox = TRUE)))
  Sys.sleep(45)
  e2e_wait_for_idle(driver, timeout = 240000L)
  .pz_say(driver, omic, paste(label, "after a forced press"))
}

.pz_lane <- function(lane_id, omic) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  saved <- file.path(tempdir(), paste0("pz-saved-", lane_id, "-", Sys.getpid()))
  first <- .uxm_start(paste0("PZ-", lane_id), omic)
  first$lane_id <- lane_id
  e2e_with_failure_artifacts(first$driver, first$label, {
    e2e_upload_lane_inputs(first$driver, lane)
    e2e_click_process_import(first$driver, omic)
    e2e_wait_for_step_status(first$driver, omic, "setup_import", "complete", timeout = 180000L)
    .uxm_design(first, lane)
    dir.create(saved)
    file.copy(list.files(first$paths$source_dir, pattern = "^(design_matrix|contrast_strings|data_cln.*|assay_manifest|column_mapping|manifest|config)\\.(tab|txt|json|ini)$",
      full.names = TRUE), saved)
  })
  e2e_stop_driver(first$driver)
  design <- utils::read.delim(file.path(saved, "design_matrix.tab"), colClasses = "character", check.names = FALSE)
  cat("\nPROBE", omic, "| sample without a batch |", design$Run[[1L]], "| group", design$group[[1L]], "\n")
  design$batch[[1L]] <- ""
  utils::write.table(design, file.path(saved, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  app <- .uxm_start(paste0("PZB-", lane_id), omic)
  app$lane_id <- lane_id
  e2e_with_failure_artifacts(app$driver, app$label, {
    .uxm_tab(app, "design")
    e2e_click_input_id(app$driver, e2e_input_id(omic, "design", "show_import_modal"), timeout = 120000L)
    e2e_set_input_and_idle(app$driver, e2e_input_id(omic, "design", "import_dir"), saved, timeout = 60000L)
    e2e_click_input_id(app$driver, e2e_input_id(omic, "design", "confirm_import"), timeout = 120000L)
    e2e_wait_for_idle(app$driver, timeout = 120000L)
    e2e_wait_for_step_status(app$driver, omic, "design_matrix", "complete", timeout = 180000L)
    .uxm_qc_norm(app)
    .uxm_tab(app, "da")
    .pz_say(app$driver, omic, "after normalisation, no session loaded")
    e2e_click_da_load_session(app$driver, omic)
    e2e_wait_for_idle(app$driver, timeout = 240000L)
    Sys.sleep(5)
    .pz_press(app$driver, omic, "session loaded")
  })
  e2e_stop_driver(app$driver)
  succeed()
}

test_that("PROBE transcriptomics: a sample with no batch", {
  skip_if_no_e2e_browser()
  skipWithoutTrxDeclReference()
  reference <- trxDeclReference("trx_edge_12")
  counts <- file.path(reference$dir, "counts.tsv")
  design <- utils::read.delim(file.path(reference$dir, "design_matrix.tab"), stringsAsFactors = FALSE)
  timeout <- 300000L
  start <- function(case_id) {
    root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    e2e_wait_for_selector(driver, "tile-transcriptomics", timeout = 60000L)
    e2e_select_omics(driver, "transcriptomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    .e2e_trx_import(driver, counts, timeout)
    e2e_wait_for_step_status(driver, "transcriptomics", "setup_import", "complete", timeout = timeout)
    list(driver = driver, paths = .e2e_trx_project_paths(root, case_id))
  }
  first <- start("PZ-trx")
  .e2e_trx_design(first$driver, design, timeout)
  e2e_wait_for_step_status(first$driver, "transcriptomics", "design_matrix", "complete", timeout = timeout)
  saved <- file.path(tempdir(), paste0("pz-saved-trx-", Sys.getpid()))
  dir.create(saved)
  file.copy(list.files(first$paths$source_dir, pattern = "\\.(tab|txt|json|ini)$", full.names = TRUE), saved)
  cat("\nPROBE transcriptomics | saved files |", paste(list.files(saved), collapse = " "), "\n")
  e2e_stop_driver(first$driver)
  table <- utils::read.delim(file.path(saved, "design_matrix.tab"), colClasses = "character", check.names = FALSE)
  table$batch <- as.character(ave(seq_len(nrow(table)), table$group, FUN = function(i) rep_len(1:2, length(i))))
  table$batch[[1L]] <- ""
  utils::write.table(table, file.path(saved, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  app <- start("PZB-trx")
  driver <- app$driver
  on.exit(e2e_stop_driver(driver), add = TRUE)
  e2e_with_failure_artifacts(driver, "PZB-trx", {
    e2e_switch_workflow_tab(driver, "transcriptomics", "design", timeout = timeout)
    e2e_click_input_id(driver, .e2e_trx("design", "show_import_modal"), timeout = 120000L)
    e2e_set_input_and_idle(driver, .e2e_trx("design", "import_dir"), saved, timeout = 60000L)
    e2e_click_input_id(driver, .e2e_trx("design", "confirm_import"), timeout = 120000L)
    e2e_wait_for_idle(driver, timeout = 120000L)
    Sys.sleep(5)
    cat("\nPROBE transcriptomics | asked about the folder |", driver$get_js(paste0(
      "(function(){var b=document.querySelector('[id$=foreign_design_confirm]');if(!b)return 'no';",
      "var t=b.closest('.modal-content').innerText.replace(/\\s+/g,' ');b.click();return t;})()")), "\n")
    Sys.sleep(5)
    e2e_wait_for_idle(driver, timeout = 120000L)
    pane <- function(when) cat("\nPROBE transcriptomics |", when, "|", driver$get_js(paste0(
      "(document.querySelector('[id$=trx-tab-norm]')||document.querySelector('.tab-pane.active')||document.body).innerText",
      ".replace(/\\s+/g,' ').slice(0,2500) + ' || NOTICES ' + Array.from(document.querySelectorAll('.shiny-notification'))",
      ".map(function(n){return n.innerText.replace(/\\s+/g,' ');}).join(' | ')")), "\n")
    pane("after the import")
    e2e_wait_for_step_status(driver, "transcriptomics", "design_matrix", "complete", timeout = timeout)
    .e2e_trx_qc(driver, timeout)
    e2e_wait_for_step_status(driver, "transcriptomics", "quality_control", "complete", timeout = timeout)
    e2e_switch_workflow_tab(driver, "transcriptomics", "norm", timeout = timeout)
    pane("normalisation page before Run")
    e2e_choose_ruv_design(driver, "transcriptomics", "groups_all_features", timeout = timeout)
    pane("normalisation page, RUV design chosen")
    cat("\nPROBE transcriptomics | gap line |", driver$get_js(paste0("(function(){var e=document.querySelector('[id$=ruv_batch_gap]');",
      "if(!e)return 'no element';var d=e.closest('details');var was=d?d.open:null;if(d)d.open=true;",
      "return JSON.stringify({open_before:was,shown:e.offsetParent!==null,text:e.innerText});})()")), "\n")
    e2e_click_testid(driver, "trx-norm-run", timeout = timeout)
    e2e_wait_for_step_status(driver, "transcriptomics", "normalization", "complete", timeout = timeout)
    e2e_switch_workflow_tab(driver, "transcriptomics", "de", timeout = timeout)
    Sys.sleep(5)
    .pz_press(driver, "transcriptomics", "normalised")
  })
})
