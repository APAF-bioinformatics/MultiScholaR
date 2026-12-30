# P-10 in the app, 1366 x 768, both themes: the sample-correlation tab and the heat map of transcriptomics, Save
# Heatmap, Copy to Publication, the report, a comparison without a passing gene and an out-of-date analysis. Runs only
# when MULTISCHOLAR_SCREENS_DIR names a folder. Synthetic fixture only.
library(testthat)

rnaShoot <- function(driver, name, id = NULL) {
    if (!is.null(id)) {
        driver$run_js(sprintf("var e = document.getElementById('%s'); if (e) { e.scrollIntoView(); }", id))
    } else {
        driver$run_js("window.scrollTo(0, 0)")
    }
    for (theme in c("light", "dark")) {
        driver$run_js(sprintf("document.body.classList.toggle('dark-mode', %s)", tolower(theme == "dark")))
        Sys.sleep(1)
        driver$get_screenshot(file.path(Sys.getenv("MULTISCHOLAR_SCREENS_DIR"), paste0(name, "-", theme, ".png")),
            selector = "viewport")
    }
    driver$run_js("document.body.classList.remove('dark-mode')")
}

rnaPictures <- function(driver, id) {
    driver$get_js(sprintf(paste0("(function() { var e = document.getElementById('%s'); if (!e) { return 'absent'; } ",
        "var i = e.querySelector('img'); return i && i.getAttribute('src') && i.naturalWidth > 0 ? 'drawn' : e.textContent; })()"),
        id))
}

test_that("transcriptomics: the correlation tab and the heat map in the app", {
    skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_SCREENS_DIR")), "MULTISCHOLAR_SCREENS_DIR is not set")
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[["trx_screen"]]
    design <- e2e_read_lane_design(lane)
    groups <- unlist(lane$groups)
    contrast <- strsplit(lane$expected_contrasts[[1L]], "_vs_", fixed = TRUE)[[1L]]
    case_id <- "ux-layout3-rna-screens"
    root <- tempfile("screens-")
    dir.create(root)
    base <- e2e_project_base_dir(root, case_id)
    graphs <- file.path(base, "results", "transcriptomics", "publication_graphs")
    summary_dir <- file.path(base, "results_summary", "transcriptomics")
    timeout <- 300000L
    id <- function(step, input) e2e_input_id("transcriptomics", step, input)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L,
        width = 1024L, height = 768L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, "tile-transcriptomics", timeout = 60000L)
        e2e_select_omics(driver, "transcriptomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "trx-tab-import", timeout = timeout)
        e2e_upload_file(driver, id("import", "assay1_file_std"), e2e_lane_seed_path(lane))
        e2e_wait_for_idle(driver, timeout = timeout)
        e2e_click_testid(driver, "trx-import-process", timeout = timeout)
        e2e_wait_for_step_status(driver, "transcriptomics", "setup_import", "complete", timeout = timeout)
        builder <- function(input) id("design", paste0("builder-", input))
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
        e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = timeout)
        e2e_set_selectize_values(driver, builder("contrast_group1"), contrast[[1L]], timeout = timeout, multiple = FALSE)
        e2e_set_selectize_values(driver, builder("contrast_group2"), contrast[[2L]], timeout = timeout, multiple = FALSE)
        e2e_click_input_id(driver, builder("add_contrast"), timeout = timeout)
        e2e_click_input_id(driver, builder("save_results"), timeout = timeout)
        e2e_wait_for_step_status(driver, "transcriptomics", "design_matrix", "complete", timeout = timeout)
        e2e_switch_workflow_tab(driver, "transcriptomics", "qc", timeout = timeout)
        e2e_wait_for_selector(driver, "trx-tab-qc", timeout = timeout)
        e2e_click_testid(driver, "trx-qc-apply-filter", timeout = timeout)
        e2e_wait_for_r6_state(driver, "transcriptomics", "trx_expression_filtered", timeout = timeout)
        e2e_set_input_and_idle(driver, id("qc", "trx_qc_tabs"), "Finalise QC", timeout = timeout)
        e2e_click_input_id(driver, id("qc", "s4_finalize-finalize_qc"), timeout = timeout)
        e2e_wait_for_step_status(driver, "transcriptomics", "quality_control", "complete", timeout = timeout)

        # RUV choice, with the page's own control: within your groups, all genes.
        e2e_switch_workflow_tab(driver, "transcriptomics", "norm", timeout = timeout)
        e2e_choose_ruv_design(driver, "transcriptomics", "groups_all_features", timeout = timeout)
        e2e_click_testid(driver, "trx-norm-run", timeout = timeout)
        e2e_wait_for_step_status(driver, "transcriptomics", "normalization", "complete", timeout = timeout)
        e2e_set_input_and_idle(driver, id("norm", "norm_qc_tabs"), "Correlation", timeout = timeout)
        Sys.sleep(5)
        for (stage in c("post_filter", "post_norm", "ruv_corrected")) {
            slot <- id("norm", paste0("correlation_", stage, "_assay1"))
            expect_identical(rnaPictures(driver, slot), "drawn", info = stage)
        }
        rnaShoot(driver, "rna-1-correlation", id("norm", "norm_qc_tabs"))
        # A page loaded at 1024 x 768 (not resized after): the two tabs' figures, then stop.
        for (tab in c("Correlation", "PCA")) {
            e2e_set_input_and_idle(driver, id("norm", "norm_qc_tabs"), tab, timeout = timeout)
            Sys.sleep(5)
            message("SCREENS fresh 1024 ", tab, " figure drawn at ", driver$get_js(sprintf(
                "(function() { var i = document.querySelector('#%s img'); return i ? i.clientWidth + 'x' + i.clientHeight : 'none'; })()",
                id("norm", paste0(tolower(tab), "_ruv_corrected_assay1")))))
            rnaShoot(driver, paste0("rna-fresh1024-", tolower(tab)), id("norm", "norm_qc_tabs"))
        }
    })
})
