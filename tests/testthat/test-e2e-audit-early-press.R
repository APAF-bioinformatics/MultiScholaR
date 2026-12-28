library(testthat)
# Audit only: how far was the FASTA file when Import was pressed, with the upload step as it was before (the driver's own
# wait)? 20 first imports in new projects, made-up data. The page itself notes the bar at the press: no delay is added.
.early_upload <- function(driver, input_id, path) {
  e2e_wait_for_import_ready(driver, input_id, timeout = 120000L)
  args <- stats::setNames(list(path), input_id)
  suppressWarnings(do.call(driver$upload_file, c(args, list(wait_ = TRUE, timeout_ = .E2E_BROWSER_DEFAULT_TIMEOUT))))
}

for (round in 1:5) for (lane_id in c("prot_dia", "prot_dia_limpa", "prot_tmt", "prot_lfq")) local({
  lane_id <- lane_id
  case_id <- sprintf("EARLY-%s-%d", lane_id, round)
  test_that(case_id, {
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[[lane_id]]
    root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    paths <- e2e_proteomics_project_paths(root, case_id)
    id <- function(x) e2e_input_id("proteomics", "import", x)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    withr::defer(e2e_stop_driver(driver))
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(paths)
    driver$get_js(sprintf(paste0("(function(){window.__seen=[]; window.__press=[]; window.__arrived=null;",
      "var bar=function(){return document.querySelector('[id=\"%s_progress\"] .progress-bar');};",
      "document.addEventListener('click',function(e){if (e.target.closest && e.target.closest('[data-testid=\"prot-import-process\"]'))",
      "{var b=bar(); window.__press.push([Date.now(), b.textContent+' '+b.style.width]);}},true);",
      "new MutationObserver(function(){var b=bar(); if (b && b.textContent==='Upload complete' && !window.__arrived)",
      "window.__arrived=Date.now(); document.querySelectorAll('.shiny-notification').forEach(function(e){",
      "var t=e.innerText.replace(/\\s+/g,' ').trim(); if (t && window.__seen.indexOf(t)<0) window.__seen.push(t);});})",
      ".observe(document.body,{childList:true,subtree:true,characterData:true}); return true;})()"), id("fasta_file_standard")))
    .early_upload(driver, id("search_results_standard"), e2e_lane_seed_path(lane))
    .early_upload(driver, id("fasta_file_standard"),
      normalizePath(file.path(.e2e_fixture_root(), lane$fixture_dir, lane$fasta_file), mustWork = TRUE))
    e2e_set_input(driver, id("format_override"), lane$import_tool)
    if (identical(lane_id, "prot_dia_limpa"))
      e2e_set_input_and_idle(driver, id("dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(driver, "proteomics")
    done <- tryCatch({
      e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 60000L)
      TRUE
    }, error = function(e) FALSE)
    page <- jsonlite::fromJSON(driver$get_js("JSON.stringify({press: (window.__press[0]||['','no press'])[1], presses: window.__press.length, late: window.__arrived && window.__press[0] ? window.__arrived-window.__press[0][0] : null, seen: window.__seen})"))
    cat(sprintf("EARLY| %s | import finished %s | bar at the press: %s | presses %d | arrived %s ms after the press | notices: %s\n",
      case_id, done, page$press, page$presses, paste(page$late, collapse = ""), substr(paste(page$seen, collapse = " / "), 1L, 400L)))
    expect_true(TRUE)
  })
})
