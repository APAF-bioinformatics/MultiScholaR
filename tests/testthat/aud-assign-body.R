# Audit tooling, never merge: both groups as the helper assigns them, then Assign followed by the next choice at set delays.
source(testthat::test_path("aud-select-body.R"), local = TRUE)
aud_table <- function(driver) as.character(driver$get_js("Array.from(document.querySelectorAll('[id$=builder-data_table] tbody tr')).map(function(r){return r.innerText.replace(/\\s+/g,' ').trim();}).join(' / ')"))
aud_both <- function(driver, family, file, lane, label, load_label) {
  omic <- "proteomics"; b <- function(input) e2e_input_id(omic, "design", paste0("builder-", input)); id <- function(x) jsonlite::toJSON(b(x), auto_unbox = TRUE)
  driver$get_js(aud_hook)
  upload <- e2e_upload_lane_inputs
  environment(upload) <- list2env(list(e2e_lane_seed_path = function(...) file), parent = environment(upload))
  e2e_switch_workflow_tab(driver, omic, "setup_import", timeout = 240000L)
  upload(driver, lane); e2e_click_process_import(driver, omic); e2e_answer_start_again(driver)
  e2e_wait_for_idle(driver, timeout = 240000L); e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 180000L)
  .uxn_watch(driver)
  now <- function() as.numeric(driver$get_js("Date.now()-window.__t0"))
  # exactly the helper's steps, with a short limit where it waits 180 s
  design <- e2e_read_lane_design(lane); groups <- unique(design$group)
  e2e_switch_workflow_tab(driver, omic, "design_matrix"); e2e_wait_for_selector(driver, "prot-tab-design", timeout = 180000L)
  e2e_set_input_and_idle(driver, b("main_tabs"), "Factors", timeout = 180000L)
  for (g in groups) { e2e_set_input_and_idle(driver, b("new_factor"), g, timeout = 180000L); e2e_click_input_id(driver, b("add_factor"), timeout = 180000L) }
  e2e_set_input_and_idle(driver, b("main_tabs"), "Assign Metadata", timeout = 180000L)
  available <- e2e_selectize_option_values(driver, b("selected_runs"), timeout = 180000L)
  runs <- lapply(stats::setNames(groups, groups), function(g) e2e_match_available_values(design$sample[design$group == g], available))
  kept <- TRUE
  for (g in groups) {
    from <- now(); step <- "choose"
    good <- tryCatch({
      e2e_set_selectize_values(driver, b("selected_runs"), runs[[g]], timeout = 20000L); step <- "start box"
      e2e_wait_for_input_id(driver, b("replicate_start"), timeout = 20000L); step <- "factor"
      e2e_set_selectize_values(driver, b("factor1_select"), g, timeout = 20000L, multiple = FALSE); step <- "assign"
      e2e_click_input_id(driver, b("assign_metadata"), timeout = 180000L); TRUE }, error = function(e) FALSE)
    cat(sprintf("AUDHELPER %s group=%s %s %s\n", label, g, if (good) "ok" else paste("LOST at", step), if (good) "" else aud_state(driver)))
    if (!good) { kept <- FALSE; aud_dump(driver, from - 6000); e2e_set_selectize_values(driver, b("factor1_select"), g, timeout = 20000L, multiple = FALSE)
      e2e_click_input_id(driver, b("assign_metadata"), timeout = 60000L); Sys.sleep(3); cat("AUDPRESS nothing chosen, Assign pressed:", aud_table(driver), "| notices:", as.character(driver$get_js("Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' | ')")), "\n")
      e2e_set_selectize_values(driver, b("selected_runs"), runs[[g]], timeout = 20000L); Sys.sleep(3); cat("AUDAGAIN", aud_state(driver), "\n") }
  }
  Sys.sleep(4); cat("AUDTABLE", label, aud_table(driver), "\n")
  # Assign, then the next choice after `delay` ms: how long after the press the box is emptied, and what is left of the choice
  press <- function(delay, first, rest, g, h) {
    e2e_set_selectize_values(driver, b("selected_runs"), runs[[g]], timeout = 20000L)
    e2e_set_selectize_values(driver, b("factor1_select"), h, timeout = 20000L, multiple = FALSE); Sys.sleep(2)
    from <- now()
    driver$get_js(sprintf(paste0("(function(){window.__audadd('TEST','assign pressed');document.getElementById(%s).click();var s=document.getElementById(%s).selectize;",
      "setTimeout(function(){window.__audadd('TEST','first chosen');%s.forEach(function(v){s.addItem(v);});},%d);",
      "setTimeout(function(){window.__audadd('TEST','rest chosen');%s.forEach(function(v){s.addItem(v);});},%d);return true;})()"),
      id("assign_metadata"), id("selected_runs"), jsonlite::toJSON(first), as.integer(delay), jsonlite::toJSON(rest), as.integer(delay + 2500)))
    Sys.sleep(6 + delay / 1000)
    left <- unlist(driver$get_js(sprintf("document.getElementById(%s).selectize.getValue()", id("selected_runs"))))
    log <- jsonlite::fromJSON(as.character(driver$get_js("JSON.stringify(window.__aud||[])")), simplifyVector = FALSE)
    log <- Filter(function(x) x[[1L]] >= from, log); t0 <- Find(function(x) identical(x[[3L]], "assign pressed"), log)[[1L]]
    emptied <- vapply(Filter(function(x) identical(x[[2L]], "server->box"), log), function(x) x[[1L]] - t0, 0)
    cat(sprintf("AUDDELAY %s delay=%d emptied_at_ms=%s left=%d of %d (%s)\n", label, as.integer(delay), paste(round(emptied), collapse = ","), length(left), length(first) + length(rest), paste(left, collapse = ",")))
    left
  }
  swap <- 0L
  for (delay in c(0, 50, 100, 200, 400, 800, 1500)) {
    swap <- swap + 1L; g <- groups[[1L]]; other <- runs[[2L]]; h <- groups[[1L + swap %% 2L]]
    left <- press(delay, other[1:2], other[-(1:2)], g, h)
    if (delay == 50) {
      # going on as a person who does not look at the box: label, Assign
      e2e_set_selectize_values(driver, b("factor1_select"), groups[[1L]], timeout = 20000L, multiple = FALSE); before <- aud_table(driver)
      e2e_click_input_id(driver, b("assign_metadata"), timeout = 60000L); Sys.sleep(3)
      cat("AUDGOON", label, "chosen", paste(other, collapse = ","), "for", groups[[1L]], "| before:", before, "| after:", aud_table(driver), "\n")
      e2e_set_selectize_values(driver, b("selected_runs"), other, timeout = 20000L); e2e_set_selectize_values(driver, b("factor1_select"), groups[[2L]], timeout = 20000L, multiple = FALSE)
      e2e_click_input_id(driver, b("assign_metadata"), timeout = 60000L); Sys.sleep(2)
    }
    driver$get_js(sprintf("document.getElementById(%s).selectize.clear();true", id("selected_runs"))); Sys.sleep(1)
  }
  kept
}
aud_one <- function(driver, family, file, lane, label, pause) aud_both(driver, family, file, lane, label)
