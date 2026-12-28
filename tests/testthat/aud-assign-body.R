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
  t <- e2e_design_table(driver, b("data_table")); right <- identical(as.character(t$group[match(unlist(runs), t$Run)]), rep(groups, lengths(runs)))
  cat("AUDGROUPS", label, if (right) "right" else "WRONG", "\n"); if (!right) aud_dump(driver, 0); kept <- kept && right
  # A person's order: Assign, then the next samples one by one, a label and the next Assign, at random moments. What the
  # boxes show at each press is read in the browser; the table must hold exactly that, and no choice made after the
  # first press may be gone at the second.
  groups_now <- function() { t <- e2e_design_table(driver, b("data_table")); stats::setNames(as.character(t$group), t$Run) }
  all <- sort(unlist(runs, use.names = FALSE)); set.seed(sum(utf8ToInt(label)))
  for (k in 1:12) {
    pick <- sample(all, 5L); first <- pick[1:2]; second <- pick[3:5]; l1 <- sample(groups, 1L); l2 <- setdiff(groups, l1)[[1L]]
    e2e_set_selectize_values(driver, b("selected_runs"), first, timeout = 20000L)
    e2e_set_selectize_values(driver, b("factor1_select"), l1, timeout = 20000L, multiple = FALSE); Sys.sleep(1)
    before <- groups_now(); from <- now()
    at <- cumsum(c(stats::runif(1, 5, 250), stats::runif(3, 15, 150))); lab <- stats::runif(1, 5, at[[3L]])
    add <- paste(sprintf("setTimeout(function(){q(%s).addItem('%s');},%d);", id("selected_runs"), second, as.integer(at[1:3])), collapse = "")
    driver$get_js(sprintf(paste0("(function(){var q=function(i){return document.getElementById(i).selectize;};var P=document.getElementById(%s);window.__p=null;",
      "var read=function(){return {runs:[].concat(q(%s).getValue()),label:q(%s).getValue()};};P.click();%s",
      "setTimeout(function(){q(%s).setValue('%s');},%d);setTimeout(function(){window.__p=read();P.click();},%d);return true;})()"),
      id("assign_metadata"), id("selected_runs"), id("factor1_select"), add, id("factor1_select"), l2, as.integer(lab), as.integer(at[[4L]])))
    Sys.sleep(5)
    p <- driver$get_js("window.__p"); shown <- unlist(p$runs); want <- before; want[first] <- l1
    if (length(shown) && nzchar(p$label)) want[shown] <- p$label
    got <- groups_now(); wrong <- names(want)[!mapply(identical, unname(want), unname(got[names(want)]))]
    gone <- setdiff(second, shown); extra <- setdiff(shown, second)
    log <- jsonlite::fromJSON(as.character(driver$get_js("JSON.stringify(window.__aud||[])")), simplifyVector = FALSE)
    emptied <- vapply(Filter(function(x) x[[1L]] >= from && identical(x[[2L]], "server->box"), log), function(x) x[[1L]] - from, 0)
    cat(sprintf("AUDTRIAL %s-%d picks_at=%s label_at=%d press2_at=%d clear_at=%s gone=%s label=%s still_first=%s table_wrong=%s\n", label, k, paste(as.integer(at[1:3]), collapse = ","),
      as.integer(lab), as.integer(at[[4L]]), paste(as.integer(emptied), collapse = ","), if (length(gone)) paste(gone, collapse = ",") else "none", if (identical(p$label, l2)) "kept" else "GONE",
      if (length(extra)) paste(extra, collapse = ",") else "none", if (length(wrong)) paste(wrong, collapse = ",") else "none"))
    driver$get_js(sprintf("(function(){document.getElementById(%s).selectize.clear();document.getElementById(%s).selectize.clear();return true;})()", id("selected_runs"), id("factor1_select"))); Sys.sleep(1)
  }
  kept
}
aud_one <- function(driver, family, file, lane, label, pause) aud_both(driver, family, file, lane, label)
