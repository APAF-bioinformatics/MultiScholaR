# App probe: in one session, normalise with RUV, analyse, normalise again with the same settings, analyse again.
zzWaitNote <- function(driver, pattern, seconds, what) {
  zzWait(function() grepl(pattern, zzText(driver, ".shiny-notification")), seconds, what)
}
zzDaFiles <- function(dir) { files <- list.files(dir, "[.](tsv|csv)$", recursive = TRUE, full.names = TRUE); files }

zzTwiceProt <- function(lane_id) {
  skip_if_no_e2e_browser(); Sys.setenv(MULTISCHOLAR_E2E_RUV_PANEL = "1")
  lane <- read_e2e_manifest()[[lane_id]]; if (lane_id == "prot_tmt") { lane$fixture_dir <- "prot_tmt_pd"; lane$seed_file <- "pd_tmt_peptides.tsv" }
  root <- file.path(tempdir(), paste0("ZZW-", lane_id)); dir.create(root); id <- function(tab, x) e2e_input_id("proteomics", tab, x)
  d <- e2e_new_app_driver(case_id = "ZZWice", launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L); on.exit(try(e2e_stop_driver(d)))
  e2e_wait_for_selector(d, "tile-proteomics", timeout = 60000L); e2e_select_omics(d, "proteomics", timeout = 60000L)
  e2e_complete_project_setup(d, "ZZWice", root, timeout = 60000L); e2e_wait_for_selector(d, "prot-tab-setup", timeout = 60000L)
  p <- e2e_proteomics_project_paths(root, "ZZWice"); guiEntryInstallUniprotCache(p)
  normalise <- function() {
    e2e_switch_workflow_tab(d, "proteomics", "normalization"); e2e_wait_for_selector(d, "prot-tab-normalization", timeout = 60000L); Sys.sleep(3)
    for (v in list(list("ruv_design", "groups_all_features"), list("ruv_k_rule", "user"), list("ruv_k_user", 1))) try(e2e_set_input_and_idle(d, id("norm", v[[1]]), v[[2]], timeout = 60000L))
    if (!identical(lane_id, "prot_dia_limpa")) try(e2e_set_input_and_idle(d, id("norm", "norm_method"), "quantile", timeout = 60000L))
    zzClear(d); e2e_click_testid(d, "prot-norm-run", timeout = 240000L)
    zzWaitNote(d, "Normali[sz]ation.*(complete|finished|stage ready)|RUV.*complete|Error", 600, "the normalisation"); Sys.sleep(5); e2e_wait_for_idle(d, timeout = 240000L); zzNotes(d, "normalised")
    e2e_set_input_and_idle(d, id("norm", "norm_qc_tabs"), "Correlation Filtering", timeout = 60000L); e2e_set_input_and_idle(d, id("norm", "min_pearson_correlation_threshold"), 0.4, timeout = 60000L)
    zzClear(d); e2e_click_input_id(d, id("norm", "apply_correlation_filter"), timeout = 240000L)
    if (identical(lane_id, "prot_dia_limpa")) e2e_wait_for_r6_state(d, "proteomics", "correlation_filtered", timeout = 600000L) else zzWaitNote(d, "[Cc]orrelation filter.*(complete|finished)|Error|not ", 600, "the correlation filter"); Sys.sleep(8); e2e_wait_for_idle(d, timeout = 240000L); zzNotes(d, "filtered")
    if (identical(lane_id, "prot_dia_limpa")) { zzClear(d); e2e_click_input_id(d, id("norm", "apply_ruv_covariates"), timeout = 240000L); e2e_wait_for_r6_state(d, "proteomics", "ruv_covariates", timeout = 600000L); Sys.sleep(8); e2e_wait_for_idle(d, timeout = 240000L); zzNotes(d, "covariates") }
  }
  da <- function(tag) {
    e2e_switch_workflow_tab(d, "proteomics", "differential_expression"); unlink(zzDaFiles(p$da_output_dir)); zzClear(d)
    e2e_click_da_run(d, "proteomics", timeout = 240000L); Sys.sleep(3); zzClick(d, id("da", "acknowledge_qvalue_warning"))
    ok <- tryCatch({ zzWait(function() length(zzDaFiles(p$da_output_dir)) > 0L, 420, "the analysis tables"); TRUE }, error = function(e) FALSE)
    Sys.sleep(15); e2e_wait_for_idle(d, timeout = 240000L); zzNotes(d, tag); cat("analysis", tag, "done:", ok, "\n"); ok
  }
  e2e_with_failure_artifacts(d, "ZZWice", {
    e2e_upload_lane_inputs(d, lane)
    if (identical(lane_id, "prot_dia_limpa")) e2e_set_input_and_idle(d, id("import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(d, "proteomics"); e2e_wait_for_step_status(d, "proteomics", "setup_import", "complete", timeout = 180000L)
    e2e_complete_prot_design_from_manifest(d, lane, timeout = 180000L); e2e_wait_for_step_status(d, "proteomics", "design_matrix", "complete", timeout = 180000L)
    switch(lane_id, prot_dia = e2e_run_prot_dia_qc(d, timeout = 240000L), prot_dia_limpa = e2e_run_prot_dia_limpa_qc(d, timeout = 240000L), e2e_run_prot_protein_qc(d, timeout = 240000L))
    normalise(); first <- da("first"); t1 <- zzTables(p$da_output_dir)
    normalise(); second <- da("second"); t2 <- zzTables(p$da_output_dir)
    zzSameTables(t1, t2, paste(lane_id, "one against two normalisations"))
  })
  expect_true(first); expect_true(second); expect_gt(length(t1), 0L); expect_identical(t2, t1)
}
