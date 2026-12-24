# Probe (not for merging): the real app on the MaxQuant LFQ lane, "sum" in the clean-up and Min Groups Required 1.
library(testthat)

probeText <- function(driver, id) {
    e2e_call_driver_method(driver, "get_js", script = sprintf(
        "(function(){var e=document.getElementById(%s);return e?e.textContent:'MISSING';})()",
        jsonlite::toJSON(id, auto_unbox = TRUE)))
}

test_that("probe: the app shows the shared number and writes what it says", {
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[["prot_lfq"]]
    case_id <- "PROBE-qcrules-lfq"
    project_root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(project_root, recursive = TRUE, showWarnings = FALSE)
    paths <- e2e_proteomics_project_paths(project_root, case_id)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
        e2e_select_omics(driver, "proteomics", assert_digest = TRUE, timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, project_root, timeout = 60000L)
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
        guiEntryInstallUniprotCache(paths)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
        e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
        e2e_switch_workflow_tab(driver, "proteomics", "quality_control")
        e2e_wait_for_selector(driver, "prot-tab-qc", timeout = 120000L)
        qc <- function(input) e2e_input_id("proteomics", "qc", input)
        e2e_set_input_and_idle(driver, qc("qc_tabs_tmt"), "Protein QC", timeout = 120000L)
        steps <- e2e_prot_protein_qc_steps(driver, 120000L)
        steps[[1L]]$configure <- function() e2e_set_input_and_idle(driver,
            qc("protein_qc-cleanup-aggregation_method"), "sum", timeout = 120000L)
        e2e_run_prot_protein_qc_steps(driver, steps, 120000L)
        e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 120000L)
        page <- probeText(driver, "shiny-tab-proteomics") 
        body <- e2e_call_driver_method(driver, "get_js", script = "document.body.textContent")
        for (sentence in c("'sum' adds the values on the original scale and takes log2 again",
            "The last QC step, Protein Replicate Filter, uses this number too",
            "Pooled, reference, QC and empty samples count as ordinary groups here",
            "at least as many groups as 'Min Groups Required' on the Protein Intensity Filter tab")) {
            message("PROBE page has [", sentence, "]: ", grepl(sentence, body, fixed = TRUE))
        }
        for (part in c("cleanup-accession_cleanup_results", "cleanup-protein_accession_cleanup_results",
            "intensity_filter-protein_intensity_filter_results", "replicate_filter-protein_replicate_filter_results")) {
            message("PROBE result ", part, ": ", probeText(driver, qc(paste0("protein_qc-", part))))
        }
        files <- list.files(project_root, recursive = TRUE, full.names = TRUE)
        tsv <- grep("remove_proteins_with_only_one_rep\\.tsv$", files, value = TRUE)
        for (path in tsv) {
            table <- utils::read.delim(path, check.names = FALSE)
            message("PROBE file ", basename(path), " rows=", nrow(table), " range=",
                paste(format(range(unlist(table[vapply(table, is.numeric, TRUE)]), na.rm = TRUE)), collapse = " "))
        }
        message("PROBE tsv count: ", length(tsv))
        e2e_assert_no_console_errors(driver)
        e2e_assert_no_error_notifications(driver)
    })
})
