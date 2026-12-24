library(testthat)
# Proteomics routes: no load against export, close, load in a new project; the options put back; extra files.
zzProt <- function(lane_id) {
  skip_if_no_e2e_browser(); Sys.setenv(MULTISCHOLAR_E2E_RUV_PANEL = "1")
  lane <- read_e2e_manifest()[[lane_id]]; if (lane_id == "prot_tmt") { lane$fixture_dir <- "prot_tmt_pd"; lane$seed_file <- "pd_tmt_peptides.tsv" }; root <- file.path(tempdir(), paste0("ZZP-", lane_id)); dir.create(root); id <- function(tab, x) e2e_input_id("proteomics", tab, x)
  start <- function(label) { d <- e2e_new_app_driver(case_id = label, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L); e2e_wait_for_selector(d, "tile-proteomics", timeout = 60000L); e2e_select_omics(d, "proteomics", timeout = 60000L); e2e_complete_project_setup(d, label, root, timeout = 60000L); e2e_wait_for_selector(d, "prot-tab-setup", timeout = 60000L); guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, label)); d }
  values <- function(d, tag) { x <- list(norm = c("norm_method", "ruv_design", "ruv_k_rule", "ruv_k_user", "ruv_mode", "ruv_grouping_variable", "min_pearson_correlation_threshold"), da = c("da_q_val_thresh", "treat_lfc_cutoff", "formula_string"))
    for (t in names(x)) for (n in x[[t]]) cat(tag, t, n, "=", paste(tryCatch(d$get_value(input = id(t, n)), error = function(e) "<none>"), collapse = ","), "\n") }
  da <- function(d) { e2e_switch_workflow_tab(d, "proteomics", "differential_expression"); e2e_click_da_run(d, "proteomics", timeout = 240000L); Sys.sleep(3); zzClick(d, id("da", "acknowledge_qvalue_warning")); e2e_wait_for_step_status(d, "proteomics", "differential_expression", "complete", timeout = 240000L); e2e_wait_for_idle(d, timeout = 240000L) }
  journey <- function(label, method) { one <- start(label); p1 <- e2e_proteomics_project_paths(root, label)
  e2e_with_failure_artifacts(one, label, {
    e2e_upload_lane_inputs(one, lane)
    if (identical(lane_id, "prot_dia_limpa")) e2e_set_input_and_idle(one, id("import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(one, "proteomics"); e2e_wait_for_step_status(one, "proteomics", "setup_import", "complete", timeout = 180000L)
    e2e_complete_prot_design_from_manifest(one, lane, timeout = 180000L); e2e_wait_for_step_status(one, "proteomics", "design_matrix", "complete", timeout = 180000L)
    switch(lane_id, prot_dia = e2e_run_prot_dia_qc(one, timeout = 240000L), prot_dia_limpa = e2e_run_prot_dia_limpa_qc(one, timeout = 240000L), e2e_run_prot_protein_qc(one, timeout = 240000L))
    e2e_switch_workflow_tab(one, "proteomics", "normalization"); e2e_wait_for_selector(one, "prot-tab-normalization", timeout = 60000L); Sys.sleep(3)
    for (v in list(list("ruv_design", "groups_all_features"), list("ruv_k_rule", "user"), list("ruv_k_user", 1))) try(e2e_set_input_and_idle(one, id("norm", v[[1]]), v[[2]], timeout = 60000L))
    if (!identical(lane_id, "prot_dia_limpa")) try(e2e_set_input_and_idle(one, id("norm", "norm_method"), method, timeout = 60000L))
    e2e_click_testid(one, "prot-norm-run", timeout = 240000L); Sys.sleep(5); e2e_wait_for_idle(one, timeout = 240000L)
    e2e_set_input_and_idle(one, id("norm", "norm_qc_tabs"), "Correlation Filtering", timeout = 60000L); e2e_set_input_and_idle(one, id("norm", "min_pearson_correlation_threshold"), 0.4, timeout = 60000L)
    e2e_click_input_id(one, id("norm", "apply_correlation_filter"), timeout = 240000L); e2e_wait_for_r6_state(one, "proteomics", "correlation_filtered", timeout = 240000L)
    if (identical(lane_id, "prot_dia_limpa")) { e2e_click_input_id(one, id("norm", "apply_ruv_covariates"), timeout = 240000L); e2e_wait_for_r6_state(one, "proteomics", "ruv_covariates", timeout = 240000L) }
    e2e_click_norm_export(one, "proteomics"); zzWait(function() length(list.files(p1$source_dir, "[.]msdia[.]tar$")) > 0L, 300, "the session file"); Sys.sleep(3); e2e_wait_for_idle(one, timeout = 240000L); zzNotes(one, "one export"); e2e_switch_workflow_tab(one, "proteomics", "differential_expression"); for (v in list(list("da_q_val_thresh", 0.1), list("treat_lfc_cutoff", 0.2))) e2e_set_input_and_idle(one, id("da", v[[1]]), v[[2]], timeout = 60000L)
    da(one); zzNotes(one, "one da"); values(one, "one"); n <- length(list.files(p1$source_dir, "[.]msdia[.]tar$")); e2e_switch_workflow_tab(one, "proteomics", "normalization"); e2e_click_norm_export(one, "proteomics"); try(zzWait(function() length(list.files(p1$source_dir, "[.]msdia[.]tar$")) > n, 120, "the second session file")); Sys.sleep(3); e2e_wait_for_idle(one, timeout = 240000L); zzNotes(one, "one export after da")
  }); one }
  one <- journey("ZZPone", "quantile"); p1 <- e2e_proteomics_project_paths(root, "ZZPone"); e2e_stop_driver(one)
  t1 <- zzTables(p1$da_output_dir); archives <- list.files(p1$source_dir, "[.]msdia[.]tar$", full.names = TRUE); archives <- archives[order(file.mtime(archives))]
  cat("archives:", length(archives), "\n")
  stamp <- function(dir) { f <- list.files(dir, pattern = "[.](tsv|csv)$", recursive = TRUE); stats::setNames(as.numeric(file.mtime(file.path(dir, f))), f) }
  fresh <- function(label, archive, tag) { two <- start(label); on.exit(try(e2e_stop_driver(two)), add = TRUE); p2 <- e2e_proteomics_project_paths(root, label)
    e2e_with_failure_artifacts(two, label, {
      zzHead(lane_id, " ", tag); e2e_switch_workflow_tab(two, "proteomics", "differential_expression"); e2e_upload_file(two, id("da", "session_archive_standard"), archive); zzWait(function() identical(two$get_value(input = id("da", "session_archive_standard"))$name, basename(archive)), 120, "the file")
      e2e_click_testid(two, "prot-da-load-session", timeout = 240000L); Sys.sleep(5); e2e_wait_for_idle(two, timeout = 240000L); zzClick(two, id("da", "confirm_load_session")); Sys.sleep(8); e2e_wait_for_idle(two, timeout = 240000L); zzNotes(two, paste(tag, "load"))
      s0 <- stamp(p2$da_output_dir); cat(tag, ": DA tables in the project after the load, before Run:", length(s0), "\n"); for (v in list(list("da_q_val_thresh", 0.1), list("treat_lfc_cutoff", 0.2))) e2e_set_input_and_idle(two, id("da", v[[1]]), v[[2]], timeout = 60000L)
      Sys.sleep(2); da(two); Sys.sleep(5); s1 <- stamp(p2$da_output_dir); both <- intersect(names(s0), names(s1)); cat(tag, ": DA tables after Run:", length(s1), "new:", length(setdiff(names(s1), names(s0))), "written again:", sum(s1[both] > s0[both]), "left as loaded:", sum(s1[both] == s0[both]), "\n")
      zzSameTables(t1, zzTables(p2$da_output_dir), paste(lane_id, tag)); zzDaNumbers(p1$da_output_dir, p2$da_output_dir, paste(lane_id, tag)) }) }
  fresh("ZZPtwo", archives[[1]], "saved before the analysis"); if (length(archives) > 1L) fresh("ZZPfour", archives[[length(archives)]], "saved after the analysis")
  expect_true(TRUE)
}
lane <- "prot_lfq_fragpipe"
test_that(lane, zzProt(lane))
