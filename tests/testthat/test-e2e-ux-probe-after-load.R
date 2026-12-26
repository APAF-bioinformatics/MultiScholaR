library(testthat)

# Probe, not for merge: after the comparisons are changed and analysed again, what Copy says, whether deleting the files
# it names lets it work, and what reopening and loading the own session shows. It records; it judges nothing.

if (!exists("e2e_answer_start_again")) e2e_answer_start_again <- function(driver) invisible(NULL)
source(testthat::test_path("uxn-newdata-body.R"), local = TRUE)

.uxp_probe <- function(omic, family, tag, prefix) {
  skip_if_no_e2e_browser()
  timeout <- 300000L
  label <- paste0("UXP-", tag)
  root <- file.path(tempdir(), paste0("E2E-", label, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- family$paths(root, label)
  prot <- identical(omic, "proteomics")
  note <- function(what, value) message(sprintf("---- %s %s: %s", label, what, paste(value, collapse = " ; ")))
  builder <- function(x) e2e_input_id(omic, "design", paste0("builder-", x))
  design_tab <- if (prot) "design_matrix" else "design"
  list_of <- function(driver) {
    e2e_switch_workflow_tab(driver, omic, design_tab, timeout = timeout)
    Sys.sleep(3)
    e2e_wait_for_idle(driver, timeout = timeout)
    note("design page list", as.character(driver$get_js(sprintf("var e=document.getElementById(%s); e ? e.textContent.trim() : ''",
      jsonlite::toJSON(builder("defined_contrasts_display"), auto_unbox = TRUE)))))
  }
  file_list <- function() {
    file <- file.path(paths$source_dir, "contrast_strings.tab")
    value <- if (file.exists(file)) readLines(file, warn = FALSE) else "(no file)"
    note("contrast_strings.tab", value)
    value
  }
  da_files <- function() sort(basename(list.files(paths$da_output_dir, recursive = TRUE)))
  watch <- function(driver) driver$get_js(paste0("window.__seen=[]; if (!window.__watch) { window.__watch=new ",
    "MutationObserver(function(){document.querySelectorAll('.shiny-notification, .modal-body').forEach(function(e){",
    "var t=e.textContent.trim(); if(t && window.__seen.indexOf(t)<0) window.__seen.push(t);});});",
    "window.__watch.observe(document.body,{childList:true,subtree:true,characterData:true}); } true"))
  seen <- function(driver) paste(as.character(driver$get_js("window.__seen.join(' | ')")), collapse = " ")
  first <- .uxn_start(omic, label, root)
  tryCatch(e2e_with_failure_artifacts(first, label, {
    family$analyse(first, family$seed, paths)
    listed <- file_list()
    note("DA files after the first run", da_files())
    e2e_switch_workflow_tab(first, omic, design_tab, timeout = timeout)
    e2e_set_input_and_idle(first, builder("main_tabs"), "Contrasts", timeout = timeout)
    pair <- regmatches(listed[[1L]], gregexpr("group[A-Za-z0-9.]+", listed[[1L]]))[[1L]]
    pair <- utils::tail(sub("^group", "", pair), 2L)
    for (i in 1:6) {
      first$get_js(sprintf("var e=document.getElementById(%s); var b=e&&e.querySelector('button'); if(b) b.click(); true",
        jsonlite::toJSON(builder("defined_contrasts_display"), auto_unbox = TRUE)))
      e2e_wait_for_idle(first, timeout = timeout)
    }
    choices <- e2e_selectize_option_values(first, builder("contrast_group1"), timeout = timeout)
    for (i in 1:2) e2e_set_selectize_values(first, builder(paste0("contrast_group", i)),
      e2e_match_available_values(rev(pair)[[i]], choices), timeout = timeout, multiple = FALSE)
    e2e_click_input_id(first, builder("add_contrast"), timeout = timeout)
    e2e_wait_for_idle(first, timeout = timeout)
    e2e_click_input_id(first, builder("save_results"), timeout = timeout)
    e2e_wait_for_idle(first, timeout = 600000L)
    e2e_click_optional_input_id(first, e2e_input_id(omic, "design", "confirm_design_resave"), timeout = 30000L)
    e2e_wait_for_idle(first, timeout = 600000L)
    note("DA files after the design save", da_files())
    e2e_switch_workflow_tab(first, omic, if (prot) "differential_expression" else "de", timeout = timeout)
    if (prot) {
      e2e_click_da_run(first, omic)
      e2e_click_optional_input_id(first, e2e_input_id(omic, "da", "acknowledge_qvalue_warning"), timeout = 240000L)
    } else {
      e2e_click_testid(first, paste0(prefix, "-da-run"), timeout = timeout)
    }
    Sys.sleep(10)
    e2e_wait_for_idle(first, timeout = 600000L)
    file_list()
    note("DA files after the second run", da_files())
    e2e_switch_workflow_tab(first, omic, if (prot) "session_summary" else "summary", timeout = timeout)
    if (prot) {
      watch(first)
      e2e_click_summary_action(first, omic, "save_workflow_args")
      e2e_wait_for_idle(first, timeout = 600000L)
      note("save said", seen(first))
    }
    for (round in 1:6) {
      watch(first)
      first$get_js("window.__seen=[]; true")
      if (prot) e2e_click_summary_action(first, omic, "copy_publication") else
        e2e_click_testid(first, paste0(prefix, "-summary-copy-publication"), timeout = timeout)
      Sys.sleep(10)
      e2e_wait_for_idle(first, timeout = 600000L)
      said <- seen(first)
      note(sprintf("copy %d said", round), said)
      note(sprintf("copy %d page lines", round), as.character(first$get_js(paste0("Array.from(document.querySelectorAll(",
        "'.tab-pane.active .shiny-text-output, .tab-pane.active .shiny-html-output, .tab-pane.active pre')).map(function(e){",
        "return e.innerText.trim();}).filter(function(t){return /cop|publication|differential/i.test(t);}).join(' / ').slice(0,1500)"))))
      hit <- regmatches(said, regexec("The results folder (.*?) holds differential analysis files[^(]*[(]([^)]*)[)]", said))[[1L]]
      if (!length(hit)) break
      named <- trimws(sub(" and [0-9]+ more$", "", strsplit(hit[[3L]], ", ", fixed = TRUE)[[1L]]))
      targets <- file.path(hit[[2L]], named)
      note(sprintf("copy %d deleting", round), sprintf("%s (there: %s)", named, file.exists(targets)))
      unlink(path.expand(targets))
    }
  }), finally = e2e_stop_driver(first))

  again <- .uxn_start(omic, label, root, reopen = TRUE)
  tryCatch(e2e_with_failure_artifacts(again, paste0(label, "-again"), {
    e2e_switch_workflow_tab(again, omic, if (prot) "differential_expression" else "de", timeout = timeout)
    watch(again)
    if (prot) e2e_click_da_load_session(again, omic) else
      e2e_click_testid(again, paste0(prefix, "-da-load-session"), timeout = timeout)
    until <- Sys.time() + 420
    said <- ""
    while (!grepl("loaded[.]|not loaded|not opened|Error|could not|No exported|not found", said) && Sys.time() < until) {
      Sys.sleep(2)
      for (confirm in c("confirm_load_session", "confirm_replace_session")) again$get_js(sprintf(
        "var b=document.getElementById(%s); if (b) b.click(); true",
        jsonlite::toJSON(e2e_input_id(omic, "da", confirm), auto_unbox = TRUE)))
      said <- seen(again)
    }
    e2e_wait_for_idle(again, timeout = 600000L)
    note("load said", said)
    file_list()
    before <- Sys.time()
    Sys.sleep(2)
    e2e_click_testid(again, paste0(prefix, "-da-run"), timeout = timeout)
    Sys.sleep(10)
    e2e_wait_for_idle(again, timeout = 600000L)
    made <- list.files(paths$da_output_dir, "[.]tsv$", recursive = TRUE, full.names = TRUE)
    note("tables written by Run after the load", sort(basename(made[file.mtime(made) > before])))
    note("tables in the folder", sort(basename(made)))
    file_list()
  }), finally = e2e_stop_driver(again))
  succeed()
}

test_that("probe lipidomics", { .uxp_probe("lipidomics", .uxn_wide("lipidomics"), "lipid", "lipid") })
test_that("probe metabolomics", { .uxp_probe("metabolomics", .uxn_wide("metabolomics"), "metab", "metab") })
