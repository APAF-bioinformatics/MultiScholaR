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

# One project from the tile to the given window: at 1366 the whole walk, at 1024 (a page loaded at that size, not
# resized) the correlation, PCA and heat map only. The groups' names are long, so the comparison's title is.
rnaJourney <- function(width) {
    skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_SCREENS_DIR")), "MULTISCHOLAR_SCREENS_DIR is not set")
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[["trx_screen"]]
    design <- e2e_read_lane_design(lane)
    groups <- unlist(lane$groups)
    contrast <- strsplit(lane$expected_contrasts[[1L]], "_vs_", fixed = TRUE)[[1L]]
    long <- stats::setNames(paste0(groups, c("_glucose_limited_minimal_medium", "_heat_inactivated_donor_serum")), groups)
    case_id <- paste0("ux-layout3-rna-screens-", width)
    root <- tempfile("screens-")
    dir.create(root)
    base <- e2e_project_base_dir(root, case_id)
    graphs <- file.path(base, "results", "transcriptomics", "publication_graphs")
    summary_dir <- file.path(base, "results_summary", "transcriptomics")
    timeout <- 300000L
    id <- function(step, input) e2e_input_id("transcriptomics", step, input)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L,
        width = width, height = 768L)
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
            e2e_set_input_and_idle(driver, builder("new_factor"), long[[group]], timeout = timeout)
            e2e_click_input_id(driver, builder("add_factor"), timeout = timeout)
        }
        e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = timeout)
        available <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = timeout)
        for (group in groups) {
            e2e_set_selectize_values(driver, builder("selected_runs"),
                e2e_match_available_values(design$sample[design$group == group], available), timeout = timeout)
            e2e_wait_for_input_id(driver, builder("replicate_start"), timeout = timeout)
            e2e_set_selectize_values(driver, builder("factor1_select"), long[[group]], timeout = timeout, multiple = FALSE)
            e2e_click_input_id(driver, builder("assign_metadata"), timeout = timeout)
        }
        e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = timeout)
        e2e_set_selectize_values(driver, builder("contrast_group1"), long[[contrast[[1L]]]], timeout = timeout, multiple = FALSE)
        e2e_set_selectize_values(driver, builder("contrast_group2"), long[[contrast[[2L]]]], timeout = timeout, multiple = FALSE)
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
        width_of <- function(slot) driver$get_js(sprintf(
            "(function() { var i = document.querySelector('#%s img'); return i ? i.clientWidth + 'x' + i.clientHeight : 'none'; })()",
            slot))
        for (tab in c("Correlation", "PCA")) {
            e2e_set_input_and_idle(driver, id("norm", "norm_qc_tabs"), tab, timeout = timeout)
            Sys.sleep(5)
            for (stage in c("post_filter", "post_norm", "ruv_corrected")) {
                slot <- id("norm", paste0(tolower(tab), "_", stage, "_assay1"))
                expect_identical(rnaPictures(driver, slot), "drawn", info = paste(tab, stage))
            }
            message("SCREENS ", width, " ", tab, " figure drawn at ",
                width_of(id("norm", paste0(tolower(tab), "_ruv_corrected_assay1"))))
            rnaShoot(driver, paste0("rna-1-", tolower(tab), "-", width), id("norm", "norm_qc_tabs"))
        }

        e2e_switch_workflow_tab(driver, "transcriptomics", "de", timeout = timeout)
        e2e_click_testid(driver, "trx-da-run", timeout = timeout)
        e2e_wait_for_step_status(driver, "transcriptomics", "differential_analysis", "complete", timeout = timeout)
        Sys.sleep(5)
        tables <- function() tools::md5sum(list.files(file.path(base, "results", "transcriptomics", "da_genes"),
            full.names = TRUE))
        before <- tables()
        e2e_set_input_and_idle(driver, id("da", "da_results_tabs"), "Heatmap", timeout = timeout)
        e2e_set_input_and_idle(driver, id("da", "heatmap_show_labels"), TRUE, timeout = timeout)
        Sys.sleep(5)
        expect_identical(rnaPictures(driver, id("da", "heatmap_plot")), "drawn")
        rnaShoot(driver, paste0("rna-2-heatmap-", width), id("da", "da_results_tabs"))
        rnaShoot(driver, paste0("rna-3-heatmap-plot-", width), id("da", "heatmap_plot"))
        e2e_set_input_and_idle(driver, id("da", "heatmap_tree_cut_method"), "k_clusters", timeout = timeout)
        e2e_set_input_and_idle(driver, id("da", "heatmap_color_scheme"), "viridis", timeout = timeout)
        Sys.sleep(5)
        rnaShoot(driver, paste0("rna-4-heatmap-clusters-", width), id("da", "heatmap_plot"))
        if (width < 1366L) return(invisible(NULL))
        e2e_click_input_id(driver, id("da", "save_heatmap"), timeout = timeout)
        Sys.sleep(5)
        saved <- list.files(file.path(graphs, "Heatmap"))
        message("SCREENS saved heat map files: ", paste(saved, collapse = " "))
        expect_length(saved, 4L)
        expect_true(all(startsWith(saved, "trx_")))
        expect_identical(tables(), before)
        file.copy(file.path(graphs, "Heatmap", grep("[.]png$", saved, value = TRUE)),
            file.path(Sys.getenv("MULTISCHOLAR_SCREENS_DIR"), "rna-saved-heatmap.png"))

        e2e_switch_workflow_tab(driver, "transcriptomics", "summary", timeout = timeout)
        e2e_wait_for_selector(driver, "trx-tab-summary", timeout = timeout)
        e2e_set_input_and_idle(driver, id("summary", "experiment_label"), case_id, timeout = timeout)
        e2e_click_testid(driver, "trx-summary-save-args", timeout = timeout)
        e2e_click_testid(driver, "trx-summary-copy-publication", timeout = timeout)
        Sys.sleep(10)
        expect_setequal(list.files(file.path(summary_dir, "Publication_figures", "Heatmap")), saved)
        copied <- list.files(file.path(summary_dir, "QC_figures"), pattern = "_correlation[.]png$")
        expect_setequal(copied, paste0("trx_", c("raw", "tmm", "ruvs"), "_correlation.png"))
        rnaShoot(driver, "rna-5-copied")
        e2e_click_testid(driver, "trx-summary-generate-report", timeout = timeout)
        e2e_wait_for_selector(driver, "trx-summary-download-report", timeout = timeout)

        e2e_switch_workflow_tab(driver, "transcriptomics", "de", timeout = timeout)
        e2e_set_input_and_idle(driver, id("da", "da_q_val_thresh"), 0.001, timeout = timeout)
        e2e_set_input_and_idle(driver, id("da", "heatmap_tree_cut_method"), "none", timeout = timeout)
        Sys.sleep(5)
        rnaShoot(driver, "rna-6-heatmap-strict-threshold", id("da", "heatmap_plot"))

        e2e_switch_workflow_tab(driver, "transcriptomics", "norm", timeout = timeout)
        e2e_click_testid(driver, "trx-norm-run", timeout = timeout)
        Sys.sleep(5)
        e2e_wait_for_step_status(driver, "transcriptomics", "normalization", "complete", timeout = timeout)
        e2e_switch_workflow_tab(driver, "transcriptomics", "de", timeout = timeout)
        Sys.sleep(5)
        rnaShoot(driver, "rna-7-after-new-normalisation")
        e2e_assert_no_error_notifications(driver)
    })
}

for (width in c(1366L, 1024L)) test_that(sprintf("transcriptomics: the correlation tab and the heat map at %d pixels", width), {
    rnaJourney(width)
})
