# Audit only. A new project is imported into twice before a design is saved; then opened again with one result file of
# an earlier version (quality control only, or enrichment only), pressed twice, cancelled, confirmed.
.auImportAsk <- function(lane_id, omic, left, route = NULL) {
  skip_if_no_e2e_browser()
  if (identical(route, "DIA_LIMPA")) skip_if_not_installed("limpa")
  lane <- read_e2e_manifest()[[lane_id]]
  label <- paste0("auask-", lane_id)
  root <- file.path(tempdir(), paste0(label, "-", Sys.getpid())); dir.create(root)
  project <- e2e_project_base_dir(root, label)
  hash <- function() { f <- list.files(project, recursive = TRUE, all.files = TRUE); stats::setNames(unname(tools::md5sum(file.path(project, f))), f) }
  say <- function(...) cat("\nAUASK", lane_id, route %||% "", ..., "\n")
  start <- function(reuse) {
    d <- e2e_new_app_driver(case_id = paste0(label, reuse), launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
    e2e_wait_for_selector(d, paste0("tile-", omic), timeout = 60000L)
    e2e_select_omics(d, omic, timeout = 60000L)
    e2e_complete_project_setup(d, label, root, timeout = 60000L)
    if (reuse) { Sys.sleep(2); e2e_click_testid(d, "btn-reuse-project", timeout = 60000L) }
    Sys.sleep(6); e2e_wait_for_idle(d, timeout = 240000L)
    d$get_js(paste0("window.__n=0; new MutationObserver(function(m){m.forEach(function(r){r.addedNodes.forEach(function(e){",
      "if(e.querySelector&&e.querySelector('[id$=reimport_confirm]')) window.__n++;});});}).observe(document.body,{childList:true,subtree:true}); true"))
    d
  }
  upload <- function(d) {
    e2e_upload_lane_inputs(d, lane)
    if (!is.null(route)) e2e_set_input_and_idle(d, e2e_input_id("proteomics", "import", "dia_route"), route, timeout = 60000L)
  }
  open <- function(d) isTRUE(d$get_js("!!document.querySelector('.modal.show [id$=reimport_confirm], .modal.in [id$=reimport_confirm]')"))
  body <- function(d) as.character(d$get_js("Array.from(document.querySelectorAll('.modal')).map(function(e){return e.innerText;}).join(' | ')"))
  settle <- function(d) { Sys.sleep(6); e2e_wait_for_idle(d, timeout = 300000L) }

  d <- start(FALSE)
  tryCatch({
    if (omic == "proteomics") guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, label))
    upload(d); e2e_click_process_import(d, omic); settle(d)
    say("new project, first import asked:", open(d)); expect_false(open(d))
    e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = 240000L)
    say("files after the import:", paste(names(hash()), collapse = " "))
    e2e_click_process_import(d, omic); settle(d)
    say("new project, second import without a design asked:", open(d), body(d)); expect_false(open(d))
  }, finally = e2e_stop_driver(d))

  file <- file.path(project, "results", omic, left); dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  writeLines("earlier", file)
  d <- start(TRUE)
  tryCatch({
    upload(d)
    before <- hash()
    e2e_click_process_import(d, omic); e2e_click_process_import(d, omic); settle(d)
    say("reopened, asked:", open(d), "| modals:", as.character(d$get_js("document.querySelectorAll('.modal').length")), body(d))
    expect_true(open(d))
    expect_match(body(d), "This project already holds results", fixed = TRUE)
    page <- function() as.character(d$get_js("Array.from(document.querySelectorAll('input,select')).filter(function(e){return e.id.indexOf('import')>=0;}).map(function(e){return e.id+'='+(e.type=='checkbox'?e.checked:e.value);}).join(';')"))
    shown <- page()
    d$get_js("document.querySelector('.modal [data-bs-dismiss=modal], .modal [data-dismiss=modal]').click(); true"); settle(d)
    expect_false(open(d)); expect_identical(hash(), before); expect_identical(page(), shown)
    n <- as.numeric(d$get_js("window.__n"))
    e2e_click_process_import(d, omic); settle(d); expect_true(open(d))
    d$get_js("var b=document.querySelector('[id$=reimport_confirm]'); b.click(); b.click(); true"); settle(d)
    e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = 240000L)
    say("questions for the confirmed import:", as.numeric(d$get_js("window.__n")) - n, "| open after it:", open(d))
    expect_equal(as.numeric(d$get_js("window.__n")) - n, 1); expect_false(open(d))
    now <- hash(); both <- intersect(names(now), names(before))
    say("replaced by the import alone:", paste(both[now[both] != before[both]], collapse = " "), "| new:", paste(setdiff(names(now), names(before)), collapse = " "))
    e2e_click_process_import(d, omic); settle(d); say("the same file again asked:", open(d))
  }, finally = e2e_stop_driver(d))
}
