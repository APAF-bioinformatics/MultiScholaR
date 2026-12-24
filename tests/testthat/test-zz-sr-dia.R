# Probe (not for merging): DIA and DIA-limpa in the real app with no sample marked; digests of every saved table.
library(testthat)

srDigests <- function(label, base) {
    files <- sort(list.files(base, recursive = TRUE, full.names = TRUE))
    for (path in grep("\\.(tsv|tab|csv|txt|parquet)$", files, value = TRUE)) {
        name <- gsub("[0-9]{8}_[0-9]{6}", "<TIME>", sub(paste0(base, "/"), "", path, fixed = TRUE))
        message("PROBE ", label, " ", name, " bytes=", file.size(path), " ", digest::digest(path, algo = "sha256", file = TRUE))
    }
}

srDia <- function(lane_id, limpa) {
    lane <- read_e2e_manifest()[[lane_id]]
    case_id <- paste0("PROBE-srh-", lane_id)
    root <- file.path(tempdir(), case_id)
    unlink(root, recursive = TRUE)
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    base <- e2e_project_base_dir(root, case_id)
    paths <- e2e_proteomics_project_paths(root, case_id)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
        e2e_select_omics(driver, "proteomics", assert_digest = TRUE, timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
        guiEntryInstallUniprotCache(paths)
        e2e_upload_lane_inputs(driver, lane)
        if (limpa) e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
        e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
        if (limpa) {
            e2e_run_prot_dia_limpa_qc(driver, timeout = 180000L)
            e2e_wait_for_r6_state(driver, "proteomics", "peptide_count_filtered", timeout = 60000L)
            e2e_run_prot_dia_limpa_normalization_export(driver, timeout = 240000L)
        } else {
            e2e_run_prot_dia_qc(driver, timeout = 180000L)
            e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
            e2e_run_prot_dia_normalization_export(driver, timeout = 240000L)
        }
        e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 240000L)
        e2e_run_prot_da(driver, timeout = 240000L)
        e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 240000L)
        e2e_wait_for_idle(driver, timeout = 240000L)
        srDigests(lane_id, base)
    })
}

test_that("probe: DIA table digests", { skip_if_no_e2e_browser(); srDia("prot_dia", FALSE); expect_true(TRUE) })
test_that("probe: DIA-limpa table digests", { skip_if_no_e2e_browser(); srDia("prot_dia_limpa", TRUE); expect_true(TRUE) })
