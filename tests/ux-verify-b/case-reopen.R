# shell-02: what "Use Existing Project" brings back in a new session after a finished analysis, and whether Load Filtered Session works then.
status <- function(x, omic) { digest <- h$e2e_state_digest(x$driver, timeout = 60000L)
  list(steps = digest$step_status_per_omic[[omic]], state = digest$r6_current_state_per_omic[[omic]], history = digest$r6_state_history_per_omic[[omic]]) }

run_case <- function() {
  lane <- h$read_e2e_manifest()[[argument]]
  omic <- lane$omic_type
  stages <- switch(omic, proteomics = uxProtStages(lane), transcriptomics = uxTrxStages(lane), uxFeatureStages(lane))
  x <- context(paste0("ux_reopen_", omic))
  # the journey itself is captured elsewhere: no pictures here
  .ux$active <- FALSE
  start(x)
  done <- character()
  for (name in names(stages)) if (step(paste("journey", name), stages[[name]](x))) done <- c(done, name) else break
  note("journey stages finished", as.list(done))
  .ux$active <- TRUE
  step("finished", {
    settle(x, 60)
    note("step status when finished", status(x, omic))
    shot(x, "finished", "the finished analysis")
  })
  base <- h$e2e_project_base_dir(x$project_root, x$label)
  listing <- function(name) {
    files <- list.files(base, recursive = TRUE, all.files = TRUE)
    writeLines(sprintf("%s\t%.0f", files, file.size(file.path(base, files))), file.path(out, name))
  }
  listing("files-finished.tsv")
  uxRestart(x)
  h$e2e_wait_for_selector(x$driver, paste0("tile-", omic), timeout = 60000L)
  listing("files-after-close.tsv")
  step("reopen", {
    h$e2e_select_omics(x$driver, omic, timeout = 30000L)
    h$e2e_complete_project_setup(x$driver, x$label, x$project_root, timeout = 30000L)
    settle(x, 60)
    note("dialog", messages(x))
    shot(x, "exists_dialog", "Continue on the finished project")
    click(x, "btn-reuse-project", 120)
    settle(x, 120, 3000)
    note("after Use Existing Project", messages(x))
    shot(x, "reopened", "after Use Existing Project")
    note("step status after reopening", status(x, omic))
  })
  step("tabs after reopening", uxWalk(x$driver, function(driver, state) {
    title <- uxPageTitle(state)
    note(paste("tab", title), substr(sub("^.*?Log Output", "", state$main_text), 1L, 700L))
    if (length(state$tab_path) <= 2L) uxShot(driver, paste0("reopened_", substr(gsub("[^A-Za-z0-9]+", "-", title), 1L, 60L)), "after reopening", force = TRUE)
  }, max_clicks = 45L))
  if (omic != "transcriptomics") step("load the exported session", {
    h$e2e_switch_workflow_tab(x$driver, omic, if (omic == "proteomics") "differential_expression" else "de", timeout = 30000L)
    settle(x, 30)
    prefix <- switch(omic, proteomics = "prot", metabolomics = "metab", lipidomics = "lipid")
    waited <- click(x, paste0(prefix, "-da-load-session"), 150)
    Sys.sleep(3)
    note("after Load Filtered Session", list(seconds = waited, session_ended = gone(x), messages = messages(x)))
    shot(x, "loaded", "pressed Load Filtered Session in the new session")
    note("step status after loading", status(x, omic))
    waited <- click(x, paste0(prefix, "-da-run"), 240)
    Sys.sleep(5)
    settle(x, 240, 5000)
    note("after running the differential analysis on the loaded session", list(seconds = waited, session_ended = gone(x), messages = messages(x)))
    shot(x, "da_run_again", "ran the differential analysis on the loaded session")
    note("step status after the differential analysis", status(x, omic))
  })
  stop_app(x)
}
