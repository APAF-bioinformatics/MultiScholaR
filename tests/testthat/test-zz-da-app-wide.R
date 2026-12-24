# Temporary app probe (not for merge): lipidomics and metabolomics, normalisation "None".

da_fixture <- function(lane, change) {
    seed <- e2e_lane_seed_path(lane)
    saved <- readLines(seed)
    change(seed)
    function() writeLines(saved, seed)
}

da_edit <- function(numeric_ids, drop_group) function(path) {
    separator <- if (grepl("[.]csv$", path)) "," else "\t"
    table <- utils::read.table(path, header = TRUE, sep = separator, quote = "\"", comment.char = "", check.names = FALSE,
        stringsAsFactors = FALSE)
    id <- intersect(c("LipidName", "Name", "Feature.Name"), names(table))[1L]
    if (numeric_ids) table[[id]] <- 1000L + seq_len(nrow(table))
    if (drop_group) table[1L, grep("^(KO|treat|Case)", names(table))] <- NA
    utils::write.table(table, path, sep = separator, row.names = FALSE, quote = FALSE, na = "")
}

da_lane <- function(omic, key, variant) {
    case_id <- paste("DA-APP", omic, variant, sep = "-")
    lane <- read_e2e_manifest()[[key]]
    restore <- da_fixture(lane, da_edit(numeric_ids = variant == "numeric", drop_group = variant == "missing"))
    on.exit(restore(), add = TRUE)
    da_obs("lane", case_id, basename(e2e_lane_seed_path(lane)), readLines(e2e_lane_seed_path(lane), n = 2L))
    project_root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(project_root, recursive = TRUE, showWarnings = FALSE)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    short <- if (omic == "lipidomics") "lipid" else "metab"
    reached <- tryCatch({
        e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
        e2e_select_omics(driver, omic, timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, project_root, timeout = 60000L)
        e2e_wait_for_selector(driver, paste0(short, "-tab-import"), timeout = 60000L)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, omic)
        e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 120000L)
        if (omic == "lipidomics") {
            e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
        } else {
            e2e_complete_metab_design_from_manifest(driver, lane, timeout = 180000L)
        }
        e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
        if (omic == "lipidomics") e2e_run_lipid_qc_finalize(driver, timeout = 120000L) else e2e_run_metab_qc_finalize(driver, timeout = 120000L)
        e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 120000L)
        if (omic == "lipidomics") e2e_run_lipid_normalization_export(driver, timeout = 240000L) else
            e2e_run_metab_normalization_export(driver, timeout = 240000L)
        e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = 240000L)
        e2e_switch_workflow_tab(driver, omic, "de", timeout = 120000L)
        e2e_click_da_load_session(driver, omic)
        Sys.sleep(15)
        da_obs("before run status", da_text(driver, paste0("#", omic, "_workflow-de-da_status")))
        da_obs("before run page", da_text(driver, paste0("[data-testid=", short, "-tab-de]")))
        da_notices(driver, "after load")
        e2e_click_da_run(driver, omic)
        if (variant == "numeric") for (i in 1:8) {
            Sys.sleep(3)
            da_notices(driver, paste("running", i))
            da_obs("running status", da_text(driver, paste0("#", omic, "_workflow-de-da_status")))
        }
        e2e_wait_for_step_status(driver, omic, "differential_analysis", "complete", timeout = 240000L)
        TRUE
    }, error = function(e) {
        da_obs("journey stopped", conditionMessage(e))
        da_notices(driver, "stopped")
        logs <- as.data.frame(driver$get_logs())
        da_obs("app log tail", utils::tail(grep("rror|ERROR|abort|failed", logs$message, value = TRUE), 30L))
        FALSE
    })
    if (reached) {
        Sys.sleep(20)
        da_page(driver, omic, "run")
        assay <- function(input) e2e_input_id(omic, "da", input)
        choices <- tryCatch(e2e_selectize_option_values(driver, assay("volcano_assay"), timeout = 20000L), error = function(e) character())
        da_obs("volcano assays", choices)
        e2e_set_input(driver, assay("volcano_interactive"), FALSE)
        e2e_set_input(driver, assay("table_max_rows"), 2)
        e2e_set_input(driver, assay("heatmap_show_labels"), TRUE)
        Sys.sleep(10)
        da_page(driver, omic, "static")
        da_download(driver, omic, "run")
        da_files(e2e_project_base_dir(project_root, case_id))
        e2e_click_da_load_session(driver, omic)
        Sys.sleep(10)
        da_notices(driver, "load again")
        da_dismiss(driver)
        da_obs("status after load again", da_text(driver, paste0("#", omic, "_workflow-de-da_status")))
        e2e_set_input(driver, assay("table_significance"), "significant")
        e2e_set_input(driver, assay("da_q_val_thresh"), 1e-12)
        Sys.sleep(10)
        da_page(driver, omic, "nothing-passes")
    }
    da_logs(driver)
    expect_true(TRUE)
}

test_that("app probe lipidomics standard headers", {
    skip_if_no_e2e_browser()
    da_lane("lipidomics", "lipid_canonical", "standard")
})
test_that("app probe metabolomics numeric", {
    skip_if_no_e2e_browser()
    da_lane("metabolomics", "metab_lc", "numeric")
})
