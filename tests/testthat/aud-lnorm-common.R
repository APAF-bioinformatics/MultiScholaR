# Throwaway audit helper (later-norm audit, 28 Dec 2026): never merged.
aud_js <- function(x) jsonlite::toJSON(x, auto_unbox = TRUE)

aud_open <- function(case_id, lane_id, root_name = NULL) {
  root <- file.path(tempdir(), root_name %||% paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  a <- new.env()
  a$root <- root
  a$case_id <- case_id
  a$lane <- read_e2e_manifest()[[lane_id]]
  a$paths <- e2e_proteomics_project_paths(root, case_id)
  a$paths$protein_qc_dir <- file.path(a$paths$results_dir, "protein_qc")
  a$driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
  d <- a$driver
  a$qc <- function(id) e2e_input_id("proteomics", "qc", id)
  a$log <- function(...) cat("AUD", case_id, "|", ..., "\n")
  a$hist <- function() setdiff(e2e_digest_r6_state_history(e2e_state_digest(d, timeout = 180000L), "proteomics"), "initial")
  a$modal <- function() {
    x <- jsonlite::fromJSON(d$get_js(paste0("JSON.stringify(Array.from(document.querySelectorAll('.modal')).filter(function(m){",
      "return m.classList.contains('show') || m.classList.contains('in') || m.style.display==='block';}).map(function(m){",
      "return m.innerText.replace(/\\s+/g,' ').trim();}))")))
    as.character(unlist(x))
  }
  a$said <- function() as.character(d$get_js(paste0("Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){",
    "return e.innerText.replace(/\\s+/g,' ').trim();}).join(' || ')")))
  a$seen <- function() as.character(d$get_js("(window.__aud||[]).join(' || ')"))
  a$watch <- function() d$get_js(paste0("window.__aud=[]; if(!window.__audw){window.__audw=new MutationObserver(function(){",
    "document.querySelectorAll('.shiny-notification').forEach(function(e){var t=e.innerText.replace(/\\s+/g,' ').trim();",
    "if(t&&window.__aud.indexOf(t)<0)window.__aud.push(t);});});window.__audw.observe(document.body,{childList:true,subtree:true,",
    "characterData:true});} true"))
  a$clear <- function() d$get_js("document.querySelectorAll('.shiny-notification-close').forEach(function(e){e.click();}); true")
  a$press <- function(id) d$get_js(sprintf("(function(b){if(!b)return 'ABSENT'; if(b.disabled)return 'DISABLED'; b.click(); return 'pressed';})(document.getElementById(%s))", aud_js(id)))
  a$twice <- function(id) d$get_js(sprintf("(function(b){if(!b)return 'ABSENT'; b.click(); b.click(); return 'pressed twice';})(document.getElementById(%s))", aud_js(id)))
  a$goback <- function() {
    d$get_js("Array.from(document.querySelectorAll('.modal-footer button')).filter(function(b){return /go back/i.test(b.innerText);}).forEach(function(b){b.click();}); true")
    Sys.sleep(1.5)
    e2e_wait_for_idle(d, timeout = 120000L)
  }
  a$text <- function(id) as.character(d$get_js(sprintf("var e=document.getElementById(%s); e?e.textContent.trim():''", aud_js(id))))
  a$settle <- function(s = 3) { Sys.sleep(s); e2e_wait_for_idle(d, timeout = 240000L) }
  a$has <- function(state, seconds = 120) {
    until <- Sys.time() + seconds
    repeat { h <- a$hist(); if (state %in% h || Sys.time() > until) return(state %in% h); Sys.sleep(1) }
  }
  a$tab <- function(group, title) {
    tabs <- c("Peptide QC" = "peptide_qc-peptide_filter_tabs", "Protein QC" = "protein_qc-protein_filter_tabs")
    e2e_switch_workflow_tab(d, "proteomics", "quality_control")
    if (isTRUE(d$get_js(sprintf("!!document.getElementById(%s)", aud_js(a$qc("qc_tabs_lfq")))))) {
      e2e_set_input_and_idle(d, a$qc("qc_tabs_lfq"), group, timeout = 120000L)
    }
    e2e_set_input_and_idle(d, a$qc(tabs[[group]]), title, timeout = 120000L)
  }
  # One part of the journey: a failure is written down and the next part goes on.
  a$part <- function(name, code) tryCatch(force(code), error = function(e) {
    a$log("PART FAILED", name, ":", gsub("\\s+", " ", substr(conditionMessage(e), 1L, 500L)))
    testthat::fail(paste("part", name, "failed:", conditionMessage(e)))
  })
  a$start <- function() {
    e2e_wait_for_selector(d, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(d, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(d, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(d, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(a$paths)
    a$import()
    e2e_complete_prot_design_from_manifest(d, a$lane, timeout = 120000L)
    e2e_wait_for_step_status(d, "proteomics", "design_matrix", "complete", timeout = 180000L)
    a$settle()
    a$watch()
    a$log("ready; workflow type history:", paste(a$hist(), collapse = ","))
  }
  a$import <- function() {
    e2e_switch_workflow_tab(d, "proteomics", "setup_import")
    e2e_upload_lane_inputs(d, a$lane)
    if (!is.null(a$route)) e2e_set_input_and_idle(d, e2e_input_id("proteomics", "import", "dia_route"), a$route, timeout = 60000L)
    e2e_click_process_import(d, "proteomics")
    e2e_answer_start_again(d)
    e2e_wait_for_step_status(d, "proteomics", "setup_import", "complete", timeout = 180000L)
    a$settle(5)
  }
  a$save_design <- function() {
    tryCatch(e2e_complete_prot_design_from_manifest(d, a$lane, timeout = 60000L), error = function(e) {
      a$log("design helper after the new import:", gsub("\\s+", " ", substr(conditionMessage(e), 1L, 300L)))
      e2e_click_input_id(d, e2e_input_id("proteomics", "design", "builder-save_results"), timeout = 60000L)
    })
    a$settle(4)
    a$press(e2e_input_id("proteomics", "design", "confirm_design_resave"))
    a$settle(5)
    a$log("design status:", e2e_digest_step_status(e2e_state_digest(d), "proteomics", "design_matrix"))
  }
  a$files <- function() {
    f <- list.files(root, recursive = TRUE, all.files = TRUE, full.names = TRUE)
    f <- f[!grepl("[.]log$", f)]
    stats::setNames(unname(tools::md5sum(f)), sub(paste0(root, "/"), "", f, fixed = TRUE))
  }
  # What a press of a step's Apply did: question, message or the step itself.
  a$ask <- function(group, title, button, wait = 2) {
    a$tab(group, title)
    a$clear(); a$watch()
    pressed <- a$press(a$qc(button))
    a$settle(wait)
    m <- a$modal()
    a$log(title, ":", pressed, "| dialogs:", length(m), "|", paste(m, collapse = " ## "), "| said:", a$seen())
    m
  }
  a
}

AUD_Q <- "Q-value filter not applied"
