library(testthat)

pr_prot <- function(tag, lane_id) {
  lane <- read_e2e_manifest()[[lane_id]]
  app <- pr_app(tag, "proteomics", env = parent.frame())
  app$lane <- lane
  app
}
qc_ <- function(x) e2e_input_id("proteomics", "qc", x)
nm_ <- function(x) e2e_input_id("proteomics", "norm", x)
pr_import <- function(app) {
  driver <- app$driver
  e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
  guiEntryInstallUniprotCache(e2e_proteomics_project_paths(app$root, app$tag))
  e2e_upload_lane_inputs(driver, app$lane)
  if (isTRUE(app$lane$use_limpa)) e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = T_)
  e2e_click_process_import(driver, "proteomics")
  e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = T_)
  e2e_complete_prot_design_from_manifest(driver, app$lane, timeout = T_)
  e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = T_)
  e2e_switch_workflow_tab(driver, "proteomics", "quality_control")
  e2e_wait_for_selector(driver, "prot-tab-qc", timeout = T_)
}
pr_apply <- function(app, group, tab, action, state, set = list()) pr_step(app$tag, paste("apply", action), {
  e2e_set_input_and_idle(app$driver, qc_(paste0(group, if (group == "peptide_qc") "-peptide_filter_tabs" else "-protein_filter_tabs")), tab, timeout = T_)
  for (n in names(set)) e2e_set_input_and_idle(app$driver, qc_(n), set[[n]], timeout = T_)
  id <- qc_(paste0(group, "-", action))
  if (grepl("apply_protein_replicate_filter", action)) e2e_trigger_action_input_id(app$driver, id, timeout = T_) else
    e2e_click_input_id(app$driver, id, timeout = T_)
  e2e_wait_for_r6_state(app$driver, "proteomics", state, timeout = T_)
})
pr_undo <- function(app, group, action, state) pr_step(app$tag, paste("undo", action), {
  id <- qc_(paste0(group, "-", action))
  e2e_click_input_id(app$driver, id, timeout = T_); Sys.sleep(2)
  e2e_click_optional_input_id(app$driver, paste0(id, "_confirm"), timeout = 5000L)
  until <- Sys.time() + 60
  repeat {
    history <- unlist(e2e_digest_r6_state_history(e2e_state_digest(app$driver), "proteomics"))
    if (!state %in% history) break
    if (Sys.time() > until) stop("state not undone: ", state)
    Sys.sleep(1)
  }
})
pr_reset <- function(app) pr_step(app$tag, "reset normalisation", {
  e2e_switch_workflow_tab(app$driver, "proteomics", "normalization")
  Sys.sleep(1); e2e_wait_for_idle(app$driver, timeout = T_)
  pr_clear(app$driver)
  e2e_click_input_id(app$driver, nm_("reset_normalization"), timeout = T_)
  Sys.sleep(4); e2e_wait_for_idle(app$driver, timeout = T_)
  pr_say(app$tag, "NOTES after reset: ", substr(pr_notes(app$driver), 1, 500))
  pr_say(app$tag, "history after reset: ", paste(unlist(e2e_digest_r6_state_history(e2e_state_digest(app$driver), "proteomics")), collapse = " "))
})
# design: a RUV design id; k: a typed number of factors, or NULL for the design's own rule
pr_norm <- function(app, design, k = NULL, correlation = TRUE) pr_step(app$tag, paste("normalise ruv", design, k %||% ""), {
  driver <- app$driver
  e2e_switch_workflow_tab(driver, "proteomics", "normalization")
  e2e_wait_for_selector(driver, "prot-tab-normalization", timeout = T_)
  e2e_set_input_and_idle(driver, nm_("ruv_design"), design, timeout = T_)
  if (!is.null(k)) {
    e2e_set_input_and_idle(driver, nm_("ruv_k_rule"), "user", timeout = T_)
    e2e_set_input_and_idle(driver, nm_("ruv_k_user"), k, timeout = T_)
  }
  pr_clear(driver)
  e2e_click_testid(driver, "prot-norm-run", timeout = T_)
  Sys.sleep(5); e2e_wait_for_idle(driver, timeout = T_); Sys.sleep(3)
  pr_say(app$tag, "NOTES after normalise: ", substr(pr_notes(driver), 1, 500))
  e2e_set_input_and_idle(driver, nm_("norm_qc_tabs"), "Correlation Filtering", timeout = T_)
  if (correlation) e2e_set_input_and_idle(driver, nm_("min_pearson_correlation_threshold"), 0.2, timeout = T_)
  e2e_click_input_id(driver, nm_(if (correlation) "apply_correlation_filter" else "skip_correlation_filter"), timeout = T_)
  e2e_wait_for_r6_state(driver, "proteomics", "correlation_filtered", timeout = T_)
  e2e_wait_for_idle(driver, timeout = T_)
})
pr_da <- function(app) pr_step(app$tag, "differential analysis", {
  driver <- app$driver
  e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
  e2e_wait_for_selector(driver, "prot-tab-da", timeout = T_)
  Sys.sleep(2); e2e_wait_for_idle(driver, timeout = T_)
  pr_clear(driver)
  e2e_click_da_run(driver, "proteomics")
  e2e_click_optional_input_id(driver, e2e_input_id("proteomics", "da", "acknowledge_qvalue_warning"), timeout = 60000L)
  Sys.sleep(5); e2e_wait_for_idle(driver, timeout = T_); Sys.sleep(5)
  pr_say(app$tag, "NOTES after DA: ", substr(pr_notes(driver), 1, 600))
  digest <- e2e_state_digest(driver)
  pr_say(app$tag, "steps after DA: ", substr(as.character(jsonlite::toJSON(digest$step_status %||% digest$steps, auto_unbox = TRUE)), 1, 600))
})
pr_finish <- function(app, label, save) {
  pr_step(app$tag, paste("summary", label), {
    e2e_switch_workflow_tab(app$driver, "proteomics", "session_summary")
    e2e_wait_for_selector(app$driver, "prot-tab-session-summary", timeout = T_)
    pr_name(app)
    if (save) pr_button(app, "save")
    pr_button(app, "copy")
    pr_report(app, label)
  })
}
prot_protein_common <- function(app) {
  cores <- list("protein_qc-replicate_filter-parallel_cores" = 1)
  intensity <- list("protein_qc-intensity_filter-use_strict_mode" = FALSE, "protein_qc-intensity_filter-min_reps_per_group" = 1,
    "protein_qc-intensity_filter-min_groups" = 1, "protein_qc-intensity_filter-proteins_intensity_cutoff_percentile" = 0.1)
  # accession cleanup applied; intensity filter applied then undone; duplicates applied; replicate filter never run
  pr_apply(app, "protein_qc", "Accession Cleanup", "cleanup-apply_accession_cleanup", "protein_accession_cleaned")
  pr_apply(app, "protein_qc", "Protein Intensity Filter", "intensity_filter-apply_protein_intensity_filter", "protein_intensity_filtered", intensity)
  pr_undo(app, "protein_qc", "intensity_filter-revert_protein_intensity_filter", "protein_intensity_filtered")
  pr_apply(app, "protein_qc", "Duplicate Removal", "duplicate_removal-apply_duplicate_removal", "duplicates_removed")
}

pr_lfq_data <- function(lane, factor) {
  path <- file.path(testthat::test_path("..", "testdata", "e2e"), lane$fixture_dir, lane$seed_file)
  table <- utils::read.delim(path, check.names = FALSE)
  columns <- grep("MaxLFQ Intensity$", names(table))
  set.seed(if (factor) 11 else 7)
  n <- nrow(table); base <- stats::rnorm(n, 14, 1.5)
  hidden <- rep(c(1, -1), length.out = length(columns)); loading <- stats::rnorm(n, 0, 1.2)
  for (j in seq_along(columns)) {
    value <- base + stats::rnorm(n, 0, 0.3) + if (factor) loading * hidden[[j]] else 0
    table[[columns[[j]]]] <- round(2^value, 1)
  }
  utils::write.table(table, path, sep = "\t", quote = FALSE, row.names = FALSE)
}

pr_lfq <- function(tag, factor, env = parent.frame()) {
  lane <- read_e2e_manifest()[["prot_lfq_fragpipe"]]
  pr_lfq_data(lane, factor)
  app <- pr_app(tag, "proteomics", env = env)
  app$lane <- lane
  app
}

pr_digest <- function(app, label) pr_say(app$tag, label, " history: ", paste(unlist(e2e_digest_r6_state_history(e2e_state_digest(app$driver), "proteomics")), collapse = " "))
test_that("messages without Save, and a re-import", {
  skip_if_no_e2e_browser()
  app <- pr_lfq("PRmsg", TRUE)
  e2e_with_failure_artifacts(app$driver, app$tag, {
    pr_import(app)
    e2e_set_input_and_idle(app$driver, qc_("qc_tabs_tmt"), "Protein QC", timeout = T_)
    prot_protein_common(app)
    pr_norm(app, "none")
    pr_da(app)
    pr_step(app$tag, "copy without save", {
      e2e_switch_workflow_tab(app$driver, "proteomics", "session_summary")
      e2e_wait_for_selector(app$driver, "prot-tab-session-summary", timeout = T_)
      pr_name(app)
      pr_button(app, "copy")
    })
    pr_step(app$tag, "locked publication copy, no save", {
      files <- list.files(app$summary, pattern = "^study_parameters[.]txt$", recursive = TRUE, full.names = TRUE)
      pr_say(app$tag, "publication copies: ", paste(files, collapse = ", "))
      for (file in files) Sys.chmod(file, "0444")
      pr_report(app, "locked-publication-copy-nosave", record = FALSE)
      for (file in files) Sys.chmod(file, "0644")
    })
    pr_step(app$tag, "locked settings file, no save", {
      settings <- file.path(app$source, "study_parameters.txt")
      pr_say(app$tag, "settings file present: ", file.exists(settings), "; record present: ", file.exists(file.path(app$source, "analysis_record.json")))
      Sys.chmod(settings, "0444"); pr_report(app, "locked-settings-nosave", record = FALSE); Sys.chmod(settings, "0644")
    })
    pr_step(app$tag, "good report", { pr_button(app, "save"); pr_button(app, "copy"); pr_report(app, "before-re-import", record = FALSE) })
    pr_step(app$tag, "re-import", {
      pr_digest(app, "before re-import")
      e2e_switch_workflow_tab(app$driver, "proteomics", "setup_import")
      Sys.sleep(2); pr_clear(app$driver)
      e2e_upload_lane_inputs(app$driver, app$lane)
      e2e_click_process_import(app$driver, "proteomics")
      Sys.sleep(8); e2e_wait_for_idle(app$driver, timeout = T_); Sys.sleep(8)
      pr_say(app$tag, "NOTES after re-import: ", substr(pr_notes(app$driver), 1, 900))
      pr_digest(app, "after re-import")
      pr_report(app, "leftover-re-import", record = FALSE)
    })
  })
  expect_true(TRUE)
})
