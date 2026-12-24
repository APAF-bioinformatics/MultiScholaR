# Probe (not for merging): the real app, one sample marked pooled and one blank, then QC, normalisation and DA.
library(testthat)

srJs <- function(driver, script) e2e_call_driver_method(driver, "get_js", script = script)
srText <- function(driver, id) srJs(driver, sprintf(
    "(function(){var e=document.getElementById(%s);return e?e.textContent:'MISSING';})()", jsonlite::toJSON(id, auto_unbox = TRUE)))
srSay <- function(driver, when) message("PROBE ", when, " notifications: ", gsub("\\s+", " ", srJs(driver,
    "Array.from(document.querySelectorAll('.shiny-notification')).map(function(n){return n.textContent}).join(' | ')")))

srRun <- function(lane_id, omic) {
    lane <- read_e2e_manifest()[[lane_id]]
    case_id <- paste0("PROBE-sr-", lane_id)
    root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    paths <- switch(omic, proteomics = e2e_proteomics_project_paths(root, case_id),
        lipidomics = e2e_lipidomics_project_paths(root, case_id), metabolomics = e2e_metabolomics_project_paths(root, case_id))
    prefix <- switch(omic, proteomics = "prot", lipidomics = "lipid", metabolomics = "metab")
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
        e2e_select_omics(driver, omic, assert_digest = TRUE, timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        if (omic == "proteomics") e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
        if (omic == "proteomics") guiEntryInstallUniprotCache(paths)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, omic)
        e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 180000L)
        switch(omic, proteomics = e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L),
            lipidomics = e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 120000L),
            metabolomics = e2e_complete_metab_design_from_manifest(driver, lane, timeout = 120000L))
        e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 120000L)
        design <- e2e_read_lane_design(lane)
        builder <- function(input) e2e_input_id(omic, "design", paste0("builder-", input))
        sizes <- sort(table(design$group), decreasing = TRUE)
        runs <- e2e_selectize_option_values(driver, builder("sample_role_runs"), timeout = 60000L)
        pooled <- e2e_match_available_values(design$sample[design$group == names(sizes)[[1L]]][[1L]], runs)
        blank <- e2e_match_available_values(design$sample[design$group == names(sizes)[[min(2L, length(sizes))]]][[2L]], runs)
        message("PROBE ", lane_id, " groups ", paste(names(sizes), sizes, collapse = ", "), "; pooled ", pooled, "; blank ", blank)
        message("PROBE ", lane_id, " panel before: ", srText(driver, builder("sample_role_summary")))
        for (pair in list(c(pooled, "pooled"), c(blank, "blank"))) {
            e2e_set_selectize_values(driver, builder("sample_role_runs"), pair[[1L]], timeout = 60000L)
            e2e_set_input_and_idle(driver, builder("sample_role_type"), pair[[2L]], timeout = 60000L)
            e2e_click_input_id(driver, builder("set_sample_role"), timeout = 60000L)
        }
        message("PROBE ", lane_id, " panel after: ", srText(driver, builder("sample_role_summary")))
        e2e_click_input_id(driver, builder("save_results"), timeout = 180000L)
        Sys.sleep(5)
        srSay(driver, paste(lane_id, "after save"))
        saved <- utils::read.delim(file.path(paths$source_dir, "design_matrix.tab"))
        message("PROBE ", lane_id, " design_matrix.tab: ", paste(saved$Run, saved$group, saved$sample_role, sep = "/", collapse = "; "))
        if (omic == "proteomics") {
            e2e_run_prot_protein_qc(driver, timeout = 180000L)
            e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 180000L)
            for (part in c("intensity_filter-protein_intensity_filter_results", "replicate_filter-protein_replicate_filter_results")) {
                message("PROBE ", lane_id, " ", part, ": ", srText(driver, e2e_input_id(omic, "qc", paste0("protein_qc-", part))))
            }
            e2e_run_prot_normalization_export(driver, timeout = 240000L)
            e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = 240000L)
            e2e_run_prot_da(driver, timeout = 240000L)
        } else {
            if (omic == "lipidomics") e2e_run_lipid_qc_finalize(driver, timeout = 180000L) else
                e2e_run_metab_qc_finalize(driver, timeout = 180000L)
            message("PROBE ", lane_id, " filter results: ", gsub("\\s+", " ", srJs(driver,
                "Array.from(document.querySelectorAll('[id$=filter_results]')).map(function(n){return n.textContent}).join(' | ')")))
            if (omic == "lipidomics") e2e_run_lipid_normalization_export(driver, timeout = 240000L) else
                e2e_run_metab_normalization_export(driver, timeout = 240000L)
            if (omic == "lipidomics") e2e_run_lipid_da(driver, timeout = 240000L) else e2e_run_metab_da(driver, timeout = 240000L)
        }
        message("PROBE ", lane_id, " DA lists: ", gsub("\n", " / ", srJs(driver,
            "Array.from(document.querySelectorAll('[id$=contrasts_display],[id$=da_status]')).map(function(n){return n.textContent}).join(' | ')")))
        srSay(driver, paste(lane_id, "after DA"))
        files <- list.files(root, recursive = TRUE, full.names = TRUE)
        tables <- grep("(da_[a-z]+|de_[a-z]+).*long.*\\.tsv$", files, value = TRUE)
        for (path in utils::head(tables, 2L)) {
            table <- utils::read.delim(path, check.names = FALSE)
            message("PROBE ", lane_id, " ", basename(path), " rows=", nrow(table), " columns with the pooled sample: ",
                any(grepl(pooled, names(table), fixed = TRUE)), "; with the blank: ", any(grepl(blank, names(table), fixed = TRUE)),
                "; columns: ", paste(names(table), collapse = ","))
        }
        message("PROBE ", lane_id, " DA tables found: ", length(tables))
        e2e_assert_no_console_errors(driver)
    })
}

test_that("probe: sample types in the app, MaxQuant LFQ", { skip_if_no_e2e_browser(); srRun("prot_lfq", "proteomics"); expect_true(TRUE) })
test_that("probe: sample types in the app, lipidomics", { skip_if_no_e2e_browser(); srRun("lipid_canonical", "lipidomics"); expect_true(TRUE) })
test_that("probe: sample types in the app, metabolomics", { skip_if_no_e2e_browser(); srRun(grep("metab", names(read_e2e_manifest()), value = TRUE)[[1L]], "metabolomics"); expect_true(TRUE) })
