# Probe (not for merging): RNA counts in the real app, one sample marked pooled and one blank, then QC, normalisation, DA.
library(testthat)

srJs <- function(driver, script) e2e_call_driver_method(driver, "get_js", script = script)
srAll <- function(driver, selector) gsub("\\s+", " ", srJs(driver, sprintf(
    "Array.from(document.querySelectorAll('%s')).map(function(n){return n.textContent}).join(' | ')", selector)))

test_that("probe: sample types in the app, RNA counts", {
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[["trx_screen"]]
    design <- e2e_read_lane_design(lane)
    groups <- unlist(lane$groups)
    contrast <- strsplit(lane$expected_contrasts[[1L]], "_vs_", fixed = TRUE)[[1L]]
    case_id <- "PROBE-sr-trx"
    root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    base <- e2e_project_base_dir(root, case_id)
    source_dir <- file.path(base, "scripts", "transcriptomics")
    timeout <- 300000L
    trx <- function(step, input) e2e_input_id("transcriptomics", step, input)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, "tile-transcriptomics", timeout = 60000L)
        e2e_select_omics(driver, "transcriptomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "trx-tab-import", timeout = timeout)
        e2e_upload_file(driver, trx("import", "assay1_file_std"), e2e_lane_seed_path(lane))
        e2e_wait_for_idle(driver, timeout = timeout)
        e2e_click_testid(driver, "trx-import-process", timeout = timeout)
        e2e_wait_for_step_status(driver, "transcriptomics", "setup_import", "complete", timeout = timeout)
        builder <- function(input) trx("design", paste0("builder-", input))
        e2e_switch_workflow_tab(driver, "transcriptomics", "design", timeout = timeout)
        e2e_wait_for_selector(driver, "trx-tab-design", timeout = timeout)
        e2e_set_input_and_idle(driver, builder("main_tabs"), "Factors", timeout = timeout)
        for (group in groups) {
            e2e_set_input_and_idle(driver, builder("new_factor"), group, timeout = timeout)
            e2e_click_input_id(driver, builder("add_factor"), timeout = timeout)
        }
        e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = timeout)
        available <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = timeout)
        for (group in groups) {
            e2e_set_selectize_values(driver, builder("selected_runs"),
                e2e_match_available_values(design$sample[design$group == group], available), timeout = timeout)
            e2e_wait_for_input_id(driver, builder("replicate_start"), timeout = timeout)
            e2e_set_selectize_values(driver, builder("factor1_select"), group, timeout = timeout, multiple = FALSE)
            e2e_click_input_id(driver, builder("assign_metadata"), timeout = timeout)
        }
        add_contrast <- function() {
            e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = timeout)
            e2e_set_selectize_values(driver, builder("contrast_group1"), contrast[[1L]], timeout = timeout, multiple = FALSE)
            e2e_set_selectize_values(driver, builder("contrast_group2"), contrast[[2L]], timeout = timeout, multiple = FALSE)
            e2e_click_input_id(driver, builder("add_contrast"), timeout = timeout)
        }
        list_text <- function() srAll(driver, "[id$=defined_contrasts_display]")
        set_role <- function(samples, role) {
            runs <- e2e_selectize_option_values(driver, builder("sample_role_runs"), timeout = timeout)
            e2e_set_selectize_values(driver, builder("sample_role_runs"), e2e_match_available_values(samples, runs), timeout = timeout)
            e2e_set_input_and_idle(driver, builder("sample_role_type"), role, timeout = timeout)
            e2e_click_input_id(driver, builder("set_sample_role"), timeout = timeout)
        }
        add_contrast()
        # A whole group marked pooled: its comparison has to leave the list at once.
        whole <- design$sample[design$group == groups[[1L]]]
        message("PROBE trx list before: ", list_text())
        set_role(whole, "pooled")
        message("PROBE trx list after marking all of ", groups[[1L]], " pooled: ", list_text())
        message("PROBE trx notifications: ", srAll(driver, ".shiny-notification"))
        message("PROBE trx panel: ", srAll(driver, "[id$=sample_role_summary]"))
        set_role(whole, "sample")
        add_contrast()
        pooled <- design$sample[design$group == groups[[1L]]][[1L]]
        blank <- design$sample[design$group == groups[[2L]]][[2L]]
        set_role(pooled, "pooled")
        # The blank is not marked by hand: it goes into a group named Blank, so the name only suggests it and Save asks.
        e2e_set_input_and_idle(driver, builder("main_tabs"), "Factors", timeout = timeout)
        e2e_set_input_and_idle(driver, builder("new_factor"), "Blank", timeout = timeout)
        e2e_click_input_id(driver, builder("add_factor"), timeout = timeout)
        e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = timeout)
        available <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = timeout)
        e2e_set_selectize_values(driver, builder("selected_runs"), e2e_match_available_values(blank, available), timeout = timeout)
        e2e_wait_for_input_id(driver, builder("replicate_start"), timeout = timeout)
        e2e_set_selectize_values(driver, builder("factor1_select"), "Blank", timeout = timeout, multiple = FALSE)
        e2e_click_input_id(driver, builder("assign_metadata"), timeout = timeout)
        message("PROBE trx pooled ", pooled, "; blank ", blank)
        message("PROBE trx list before save: ", list_text())
        message("PROBE trx panel before save: ", srAll(driver, "[id$=sample_role_summary]"))
        e2e_click_input_id(driver, builder("save_results"), timeout = timeout)
        Sys.sleep(5)
        message("PROBE trx question at save: ", srAll(driver, ".modal-content"))
        message("PROBE trx design step before the answer: ", file.exists(file.path(source_dir, "design_matrix.tab")))
        e2e_click_input_id(driver, builder("sample_roles_use"), timeout = timeout)
        Sys.sleep(10)
        message("PROBE trx after save: ", srAll(driver, ".shiny-notification"))
        e2e_wait_for_step_status(driver, "transcriptomics", "design_matrix", "complete", timeout = timeout)
        saved <- utils::read.delim(file.path(source_dir, "design_matrix.tab"))
        message("PROBE trx design_matrix.tab: ", paste(saved[[1L]], saved$group, saved$sample_role, sep = "/", collapse = "; "))
        e2e_switch_workflow_tab(driver, "transcriptomics", "qc", timeout = timeout)
        e2e_wait_for_selector(driver, "trx-tab-qc", timeout = timeout)
        e2e_click_testid(driver, "trx-qc-apply-filter", timeout = timeout)
        e2e_wait_for_r6_state(driver, "transcriptomics", "trx_expression_filtered", timeout = timeout)
        message("PROBE trx filter text: ", srAll(driver, "[id$=filter_results],[id$=filter_summary]"))
        e2e_set_input_and_idle(driver, trx("qc", "trx_qc_tabs"), "Finalize QC", timeout = timeout)
        e2e_click_input_id(driver, trx("qc", "s4_finalize-finalize_qc"), timeout = timeout)
        e2e_wait_for_step_status(driver, "transcriptomics", "quality_control", "complete", timeout = timeout)
        e2e_switch_workflow_tab(driver, "transcriptomics", "norm", timeout = timeout)
        e2e_click_testid(driver, "trx-norm-run", timeout = timeout)
        e2e_wait_for_step_status(driver, "transcriptomics", "normalization", "complete", timeout = timeout)
        e2e_switch_workflow_tab(driver, "transcriptomics", "de", timeout = timeout)
        message("PROBE trx analysis page before run: ", srAll(driver, "[id$=contrasts_display],[id$=da_status]"))
        e2e_click_testid(driver, "trx-da-run", timeout = timeout)
        e2e_wait_for_step_status(driver, "transcriptomics", "differential_analysis", "complete", timeout = timeout)
        e2e_wait_for_idle(driver, timeout = timeout)
        message("PROBE trx analysis page after run: ", srAll(driver, "[id$=contrasts_display],[id$=da_status]"))
        record <- jsonlite::read_json(file.path(source_dir, "analysis_record.json"), simplifyVector = FALSE)
        message("PROBE trx DA record: source ", record$analyses$differential_abundance$source_state, "; model ",
            record$analyses$differential_abundance$model$model)
        files <- list.files(base, recursive = TRUE, full.names = TRUE)
        for (path in grep("\\.(tsv|tab|csv)$", files, value = TRUE)) {
            head_line <- readLines(path, n = 1L, warn = FALSE)
            if (!length(head_line)) next
            rows <- length(readLines(path, warn = FALSE)) - 1L
            message("PROBE trx file ", sub(paste0(base, "/"), "", path, fixed = TRUE), " rows=", rows,
                " names pooled: ", grepl(pooled, head_line, fixed = TRUE), "; names blank: ", grepl(blank, head_line, fixed = TRUE),
                "; header: ", substr(gsub("\t", ",", head_line), 1L, 400L))
        }
        e2e_assert_no_error_notifications(driver)
    })
    expect_true(TRUE)
})
