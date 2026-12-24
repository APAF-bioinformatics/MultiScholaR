# Temporary app probe (not for merge): proteomics DIA with limpa, results files and Load Filtered Session.

test_that("app probe proteomics DIA limpa", {
    skip_if_no_e2e_browser()
    case_id <- "DA-APP-prot-limpa"
    lane <- read_e2e_manifest()[["prot_dia_limpa"]]
    project_root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(project_root, recursive = TRUE, showWarnings = FALSE)
    paths <- e2e_proteomics_project_paths(project_root, case_id)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    reached <- tryCatch({
        e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
        e2e_select_omics(driver, "proteomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, project_root, timeout = 60000L)
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
        guiEntryInstallUniprotCache(paths)
        e2e_upload_lane_inputs(driver, lane)
        e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
        e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
        e2e_run_prot_dia_limpa_qc(driver, timeout = 180000L)
        e2e_wait_for_r6_state(driver, "proteomics", "peptide_count_filtered", timeout = 60000L)
        e2e_switch_workflow_tab(driver, "proteomics", "normalization")
        e2e_wait_for_selector(driver, "prot-tab-normalization", timeout = 240000L)
        e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "norm", "norm_method"), "cyclicloess", timeout = 240000L)
        e2e_run_prot_dia_limpa_normalization_export(driver, timeout = 240000L)
        e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 240000L)
        e2e_run_prot_da(driver, timeout = 60000L)
        e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 600000L)
        TRUE
    }, error = function(e) {
        da_obs("journey stopped", conditionMessage(e))
        da_notices(driver, "stopped")
        FALSE
    })
    if (reached) {
        Sys.sleep(60)
        da_notices(driver, "after run")
        da_page(driver, "proteomics", "run")
        da_download(driver, "proteomics", "run")
        da_files(e2e_project_base_dir(project_root, case_id))
        pointer <- list.files(project_root, pattern = "^filtered_session_latest[.]json$", recursive = TRUE, full.names = TRUE)
        da_obs("session origin", pointer, unlist(MultiScholaR:::readSessionFileOrigin(pointer[[1L]])), "open", case_id)
        e2e_click_da_load_session(driver, "proteomics")
        Sys.sleep(15)
        da_notices(driver, "load again")
        da_dismiss(driver)
        da_obs("status after load again", da_text(driver, "#proteomics_workflow-differential_expression-da_status"))
        da_page(driver, "proteomics", "after-load")
    }
    da_logs(driver)
    expect_true(TRUE)
})
