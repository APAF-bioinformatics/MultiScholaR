library(testthat)

# In the running app: two samples are picked for "Set sample type" right after an Assign. Both are set, and the saved
# design holds them. The order is first forced (the second sample is picked at the moment the browser applies the
# Assign's refresh, so the server cannot have seen it) and then left to random timing.

.uxs_lane <- function(lane_id, omic, tries = 60L, seed = 1227) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  root <- file.path(tempdir(), paste0("uxs-", lane_id, "-", Sys.getpid()))
  dir.create(root)
  prot <- identical(omic, "proteomics")
  log <- file.path(root, "server.log"); file.create(log); withr::local_envvar(AUDIT_ROLE_LOG = log)
  driver <- e2e_new_app_driver(case_id = paste0("UXS-", lane_id), launch_surface = "run_app", timeout = 90000L,
    load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  id <- function(input) e2e_input_id(omic, "design", paste0("builder-", input))
  idle <- function() e2e_wait_for_idle(driver, timeout = 120000L)
  set <- function(input, value) e2e_set_input_and_idle(driver, id(input), value, timeout = 90000L)
  click <- function(input) {
    e2e_click_input_id(driver, id(input), timeout = 90000L)
    idle()
  }
  pick <- function(input, value, multiple = TRUE) e2e_set_selectize_values(driver, id(input), value, timeout = 60000L,
    multiple = multiple)
  # as a user's pick: no wait for the server
  now <- function(input, values) driver$run_js(sprintf("document.getElementById('%s').selectize.setValue(%s);",
    id(input), jsonlite::toJSON(values)))
  forget <- function() driver$run_js(
    "document.querySelectorAll('.shiny-notification').forEach(function(e){e.remove();});")
  said <- function() paste(unlist(driver$get_js(
    "Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' | ')")),
    collapse = "")
  source_dir <- file.path(e2e_project_base_dir(root, "uxs"), "scripts", omic)
  e2e_with_failure_artifacts(driver, lane_id, {
    e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
    e2e_select_omics(driver, omic, assert_digest = TRUE, timeout = 60000L)
    e2e_complete_project_setup(driver, "uxs", root, timeout = 60000L)
    Sys.sleep(3)
    if (prot) {
      guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, "uxs"))
      e2e_wait_for_selector(driver, "prot-import-process", timeout = 180000L)
      idle()
    }
    if (identical(omic, "transcriptomics")) {
      e2e_upload_file(driver, e2e_input_id(omic, "import", "assay1_file_std"), e2e_lane_seed_path(lane))
      idle()
      e2e_click_testid(driver, "trx-import-process", timeout = 120000L)
    } else {
      e2e_upload_lane_inputs(driver, lane)
      e2e_click_process_import(driver, omic)
    }
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 180000L)
    design <- e2e_read_lane_design(lane)
    name_column <- intersect(c("sample", "Run"), names(design))[[1L]]
    e2e_switch_workflow_tab(driver, omic, if (prot) "design_matrix" else "design", timeout = 120000L)
    e2e_wait_for_input_id(driver, id("set_sample_role"), timeout = 120000L)
    idle()
    groups <- unique(design$group)[1:2]
    set("main_tabs", "Factors")
    for (group in groups) {
      set("new_factor", group)
      click("add_factor")
    }
    set("main_tabs", "Assign Metadata")
    runs <- e2e_selectize_option_values(driver, id("selected_runs"), timeout = 60000L)
    of_group <- lapply(stats::setNames(groups, groups),
      function(group) e2e_match_available_values(design[[name_column]][design$group == group], runs))
    assign <- function(sample, group, replicate = NULL) {
      pick("selected_runs", sample)
      e2e_wait_for_input_id(driver, id("replicate_start"), timeout = 60000L)
      pick("factor1_select", group, multiple = FALSE)
      if (!is.null(replicate)) set("replicate_start", replicate)
      click("assign_metadata")
    }
    for (group in groups) assign(of_group[[group]], group)
    set("main_tabs", "Contrasts")
    pick("contrast_group1", groups[[1L]], multiple = FALSE)
    pick("contrast_group2", groups[[2L]], multiple = FALSE)
    click("add_contrast")

    set("main_tabs", "Assign Metadata")
    two <- c(of_group[[1L]][[1L]], of_group[[2L]][[1L]])
    third <- of_group[[1L]][[2L]]
    set_two <- function(role, label) {
      click("set_sample_role")
      text <- said()
      held <- grepl(sprintf("\"%s\" set for 2 samples", label), text, fixed = TRUE) &&
        all(vapply(two, grepl, logical(1), x = text, fixed = TRUE))
      if (!held) cat("UXS", lane_id, "said:", gsub("[[:space:]]+", " ", text), "\n")
      held
    }
    # forced
    e2e_set_input_and_idle(driver, id("sample_role_type"), "pooled", timeout = 90000L)
    pick("selected_runs", third)
    e2e_wait_for_input_id(driver, id("replicate_start"), timeout = 60000L)
    pick("factor1_select", groups[[1L]], multiple = FALSE)
    set("replicate_start", 40L)
    pick("sample_role_runs", two[[1L]])
    driver$run_js(sprintf("$(document.getElementById('%s')).one('shiny:updateinput', function(){
      this.selectize.setValue(%s); });", id("sample_role_runs"), jsonlite::toJSON(two)))
    forget()
    click("assign_metadata")
    Sys.sleep(1)
    idle()
    forget()
    forced <- set_two("pooled", "Pooled")
    cat("UXS", lane_id, "forced: both set:", forced, "\n")
    expect_true(forced)

    # random timing, recorded
    set.seed(seed)
    driver$run_js(sprintf("window.aud=[]; window.au=function(k,t){window.aud.push(Math.round(performance.now())+' '+k+(t?' '+t:''));};
      document.addEventListener('click',function(e){var b=e.target.closest&&e.target.closest('.action-button'); if(b) au('click',b.id.split('-').pop()+(b.disabled?' DISABLED':'')+(b.classList.contains('msr-pressed')?' HELD':''));},true);
      $(document).on('shiny:inputchanged',function(e){if(/set_sample_role|sample_role_runs/.test(e.name)) au('sent',e.name.split('-').pop()+'='+JSON.stringify(e.value));});
      $(document).on('shiny:busy',function(){au('busy');}); $(document).on('shiny:idle',function(){au('idle');});
      new MutationObserver(function(m){m.forEach(function(x){x.addedNodes.forEach(function(n){if(n.nodeType==1&&n.classList.contains('shiny-notification')) au('NOTICE',n.innerText.replace(/\\s+/g,' ').slice(0,90));});});}).observe(document.body,{childList:true,subtree:true});"))
    early_only <- 0L; none <- 0L; lines_seen <- length(readLines(log))
    right <- 0L
    for (try in seq_len(tries)) {
      role <- if (try %% 2L) "qc" else "pooled"
      set("sample_role_type", role)
      pick("selected_runs", third)
      e2e_wait_for_input_id(driver, id("replicate_start"), timeout = 60000L)
      pick("factor1_select", groups[[1L]], multiple = FALSE)
      set("replicate_start", 40L + try)
      now("sample_role_runs", two[1L])
      forget()
      e2e_click_input_id(driver, id("assign_metadata"), timeout = 90000L)
      Sys.sleep(stats::runif(1L, 0, 0.6))
      now("sample_role_runs", two)
      Sys.sleep(stats::runif(1L, 0, 0.4))
      idle()
      forget()
      driver$run_js("window.aud=[];")
      label <- if (role == "qc") "QC" else "Pooled"
      early <- set_two(role, label)
      Sys.sleep(4)
      late <- gsub("[[:space:]]+", " ", said())
      late_ok <- grepl(sprintf("\"%s\" set for 2 samples", label), late, fixed = TRUE) && all(vapply(two, grepl, logical(1), x = late, fixed = TRUE))
      all_lines <- readLines(log); new <- all_lines[seq_along(all_lines) > lines_seen]; lines_seen <- length(all_lines)
      entered <- sum(grepl(" ENTER ", new)); held <- grep(" SET ", new, value = TRUE)
      stored <- length(held) == 1L && all(vapply(two, function(x) grepl(paste0(" ", x, "=", role, " "), paste0(gsub(" SET ", " SET  ", held), " "), fixed = TRUE), NA))
      right <- right + (late_ok && stored && entered == 1L); early_only <- early_only + (!early && late_ok && stored && entered == 1L); none <- none + (entered != 1L || !stored)
      if (!early || !late_ok || !stored || entered != 1L) cat("AUD ODD try", try, "| early", early, "| late", late_ok, "| server presses", entered, "| stored", stored, "| late text:", late, "| server:", paste(new, collapse = " // "), "| browser:", paste(unlist(driver$get_js("window.aud.join(' ; ')")), collapse = ""), "\n")
      else if (try %% 20L == 0L) cat("AUD sample try", try, "| browser:", paste(unlist(driver$get_js("window.aud.join(' ; ')")), collapse = ""), "\n")
    }
    cat("AUD RESULT", lane_id, "tries", tries, "| right", right, "| only the first look was too early", early_only, "| press missing, doubled or nothing stored", none, "\n")
  })
}
test_that("AUD", { p <- lapply(seq_len(2L * parallel::detectCores()), function(i) processx::process$new("sh", c("-c", "timeout 2400 sh -c 'while :; do :; done'"))); withr::defer(for (q in p) q$kill_tree()); .uxs_lane("prot_dia", "proteomics", 60L, 43); expect_true(TRUE) })
