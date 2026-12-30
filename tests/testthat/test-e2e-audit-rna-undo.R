library(testthat)

# Independent audit probe, in the app: Undo (Reset), a loaded session, a drawing that fails before Save Heatmap, and an
# analysis of a project whose pooled samples have a group of their own. It prints facts ("AUDU ..."). Synthetic data.
for (e in parse(testthat::test_path("test-e2e-audit-rna-worker.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
}

audu <- function(...) message("AUDU ", paste(..., collapse = " "))

auduTimeout <- 300000L

auduId <- function(step, input) e2e_input_id("transcriptomics", step, input)

auduText <- function(driver, selector) gsub("\\s+", " ", paste(unlist(driver$get_js(sprintf(
    "Array.from(document.querySelectorAll(%s)).map(function(e){return e.innerText;}).join(' | ')",
    jsonlite::toJSON(selector, auto_unbox = TRUE)))), collapse = " "))

auduStart <- function(driver, case_id, root, counts_file, runs, group, pooled = NULL) {
    timeout <- auduTimeout
    e2e_wait_for_selector(driver, "tile-transcriptomics", timeout = 60000L)
    e2e_select_omics(driver, "transcriptomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "trx-tab-import", timeout = timeout)
    e2e_upload_file(driver, auduId("import", "assay1_file_std"), counts_file)
    e2e_wait_for_idle(driver, timeout = timeout)
    e2e_click_testid(driver, "trx-import-process", timeout = timeout)
    e2e_wait_for_step_status(driver, "transcriptomics", "setup_import", "complete", timeout = timeout)
    builder <- function(input) auduId("design", paste0("builder-", input))
    e2e_switch_workflow_tab(driver, "transcriptomics", "design", timeout = timeout)
    e2e_wait_for_selector(driver, "trx-tab-design", timeout = timeout)
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Factors", timeout = timeout)
    groups <- unique(group)
    for (g in groups) {
        e2e_set_input_and_idle(driver, builder("new_factor"), g, timeout = timeout)
        e2e_click_input_id(driver, builder("add_factor"), timeout = timeout)
    }
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = timeout)
    available <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = timeout)
    for (g in groups) {
        e2e_set_selectize_values(driver, builder("selected_runs"), e2e_match_available_values(runs[group == g], available), timeout = timeout)
        e2e_wait_for_input_id(driver, builder("replicate_start"), timeout = timeout)
        e2e_set_selectize_values(driver, builder("factor1_select"), g, timeout = timeout, multiple = FALSE)
        e2e_click_input_id(driver, builder("assign_metadata"), timeout = timeout)
    }
    if (length(pooled)) {
        e2e_wait_for_idle(driver, timeout = timeout)
        e2e_set_input_and_idle(driver, builder("sample_role_type"), "pooled", timeout = timeout)
        e2e_set_selectize_values(driver, builder("sample_role_runs"), pooled, timeout = timeout)
        e2e_click_input_id(driver, builder("set_sample_role"), timeout = timeout)
        Sys.sleep(3)
        audu("sample type:", auduText(driver, ".shiny-notification"))
    }
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = timeout)
    e2e_set_selectize_values(driver, builder("contrast_group1"), groups[[2L]], timeout = timeout, multiple = FALSE)
    e2e_set_selectize_values(driver, builder("contrast_group2"), groups[[1L]], timeout = timeout, multiple = FALSE)
    e2e_click_input_id(driver, builder("add_contrast"), timeout = timeout)
    e2e_click_input_id(driver, builder("save_results"), timeout = timeout)
    Sys.sleep(5)
    audu("after Save Design:", substr(auduText(driver, ".shiny-notification"), 1, 400), "| question:", substr(auduText(driver, ".modal-body"), 1, 300))
    e2e_wait_for_step_status(driver, "transcriptomics", "design_matrix", "complete", timeout = timeout)
    e2e_switch_workflow_tab(driver, "transcriptomics", "qc", timeout = timeout)
    e2e_wait_for_selector(driver, "trx-tab-qc", timeout = timeout)
    e2e_click_testid(driver, "trx-qc-apply-filter", timeout = timeout)
    e2e_wait_for_r6_state(driver, "transcriptomics", "trx_expression_filtered", timeout = timeout)
    e2e_set_input_and_idle(driver, auduId("qc", "trx_qc_tabs"), "Finalise QC", timeout = timeout)
    e2e_click_input_id(driver, auduId("qc", "s4_finalize-finalize_qc"), timeout = timeout)
    e2e_wait_for_step_status(driver, "transcriptomics", "quality_control", "complete", timeout = timeout)
    e2e_switch_workflow_tab(driver, "transcriptomics", "norm", timeout = timeout)
    e2e_choose_ruv_design(driver, "transcriptomics", "groups_all_features", timeout = timeout)
    e2e_click_testid(driver, "trx-norm-run", timeout = timeout)
    e2e_wait_for_step_status(driver, "transcriptomics", "normalization", "complete", timeout = timeout)
    Sys.sleep(5)
}

auduCounts <- function(file, runs, group, genes = 1500L, seed = 5L) {
    set.seed(seed)
    base <- stats::rgamma(genes, shape = 1.5, rate = 0.004)
    up <- c(rep(1.6, 150L), rep(-1.4, 100L), rep(0, genes - 250L))
    batch <- stats::rnorm(length(runs), 0, 0.5)
    load <- stats::rnorm(genes, 0, 0.4)
    counts <- vapply(seq_along(runs), function(j) stats::rnbinom(genes, size = 9,
        mu = base * exp(load * batch[[j]] + up * (group[[j]] == "K2") + 0.5 * up * (group[[j]] == "Pool"))), numeric(genes))
    colnames(counts) <- runs
    utils::write.table(data.frame(GeneID = sprintf("GENE%05d", seq_len(genes)), GeneName = paste0("sym", seq_len(genes)), counts),
        file, sep = "\t", quote = FALSE, row.names = FALSE)
}

test_that("AUDIT 9 in the app: pooled samples in a group of their own", {
    skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_SCREENS_DIR")), "MULTISCHOLAR_SCREENS_DIR is not set")
    skip_if_no_e2e_browser()
    root <- tempfile("pooled-")
    dir.create(root)
    runs <- c(paste0("K1_", 1:4), paste0("K2_", 1:4), paste0("Pool_", 1:3))
    group <- c(rep("K1", 4), rep("K2", 4), rep("Pool", 3))
    auduCounts(file.path(root, "counts.tsv"), runs, group)
    driver <- e2e_new_app_driver(case_id = "audit-rna-pooled", launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L,
        width = 1366L, height = 768L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, "audit-rna-pooled", {
        auduStart(driver, "audit-rna-pooled", root, file.path(root, "counts.tsv"), runs, group, pooled = paste0("Pool_", 1:3))
        written <- list.files(root, pattern = "design_matrix.tab$", recursive = TRUE, full.names = TRUE)
        if (length(written)) audu("pooled: saved types:", paste(utils::read.delim(written[[1L]])$sample_role, collapse = ","))
        e2e_set_input_and_idle(driver, auduId("norm", "norm_qc_tabs"), "Correlation", timeout = auduTimeout)
        Sys.sleep(5)
        audwShoot(driver, "u1-pooled-correlation", auduId("norm", "norm_qc_tabs"), sizes = list(c(1366L, 768L)))
        e2e_switch_workflow_tab(driver, "transcriptomics", "de", timeout = auduTimeout)
        e2e_click_testid(driver, "trx-da-run", timeout = auduTimeout)
        Sys.sleep(40)
        audu("pooled: after 'Run differential expression':", substr(auduText(driver, ".shiny-notification"), 1, 600))
        audu("pooled: the page:", substr(auduText(driver, ".tab-pane.active [data-testid=\"omic-result-card\"]"), 1, 600))
        audwShoot(driver, "u2-pooled-analysis", sizes = list(c(1366L, 768L)))
    })
    expect_true(TRUE)
})

test_that("AUDIT 4 in the app: Undo, a loaded session, a failed drawing before Save Heatmap", {
    skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_SCREENS_DIR")), "MULTISCHOLAR_SCREENS_DIR is not set")
    skip_if_no_e2e_browser()
    root <- tempfile("undo-")
    dir.create(root)
    runs <- c(paste0("K1_", 1:4), paste0("K2_", 1:4))
    group <- rep(c("K1", "K2"), each = 4)
    auduCounts(file.path(root, "counts.tsv"), runs, group)
    driver <- e2e_new_app_driver(case_id = "audit-rna-undo", launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L,
        width = 1366L, height = 768L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    figures <- function(label) for (kind in c("pca", "correlation")) {
        e2e_set_input_and_idle(driver, auduId("norm", "norm_qc_tabs"), if (kind == "pca") "PCA" else "Correlation", timeout = auduTimeout)
        Sys.sleep(4)
        for (stage in c("post_filter", "post_norm", "ruv_corrected")) audu(label, kind, stage, audwPicture(driver, auduId("norm", paste0(kind, "_", stage, "_assay1"))))
        audu(label, kind, "third heading:", auduText(driver, paste0("#", auduId("norm", paste0("ruv_stage_heading_", kind, "_1")))))
    }
    one <- sizes <- list(c(1366L, 768L))
    e2e_with_failure_artifacts(driver, "audit-rna-undo", {
        auduStart(driver, "audit-rna-undo", root, file.path(root, "counts.tsv"), runs, group)
        figures("after normalisation:")
        e2e_click_testid(driver, "trx-norm-export-session", timeout = auduTimeout)
        Sys.sleep(20)
        e2e_switch_workflow_tab(driver, "transcriptomics", "de", timeout = auduTimeout)
        e2e_click_testid(driver, "trx-da-run", timeout = auduTimeout)
        e2e_wait_for_step_status(driver, "transcriptomics", "differential_analysis", "complete", timeout = auduTimeout)
        e2e_set_input_and_idle(driver, auduId("da", "da_results_tabs"), "Heatmap", timeout = auduTimeout)
        Sys.sleep(5)
        plot <- auduId("da", "heatmap_plot")
        audu("heat map:", audwPicture(driver, plot))
        # one gene, Pearson distance: the drawing cannot be made
        e2e_set_input_and_idle(driver, auduId("da", "heatmap_distance_method"), "pearson", timeout = auduTimeout)
        e2e_set_input_and_idle(driver, auduId("da", "heatmap_top_n"), 1, timeout = auduTimeout)
        Sys.sleep(5)
        audu("one gene, Pearson distance:", audwPicture(driver, plot))
        audwShoot(driver, "u3-one-gene-pearson", plot, sizes = one)
        e2e_click_input_id(driver, auduId("da", "save_heatmap"), timeout = auduTimeout)
        Sys.sleep(6)
        audu("Save Heatmap then says:", substr(auduText(driver, ".shiny-notification"), 1, 500))
        e2e_set_input_and_idle(driver, auduId("da", "heatmap_distance_method"), "euclidean", timeout = auduTimeout)
        e2e_set_input_and_idle(driver, auduId("da", "heatmap_top_n"), 50, timeout = auduTimeout)
        e2e_set_input_and_idle(driver, auduId("da", "heatmap_scaling"), "none", timeout = auduTimeout)
        Sys.sleep(5)
        audwShoot(driver, "u4-no-scaling", plot, sizes = one)
        # Undo of the normalisation
        e2e_switch_workflow_tab(driver, "transcriptomics", "norm", timeout = auduTimeout)
        driver$run_js(sprintf("document.getElementById('%s').click()", auduId("norm", "reset_normalization")))
        Sys.sleep(8)
        audu("after Undo, message:", substr(auduText(driver, ".shiny-notification"), 1, 400), "| question:", substr(auduText(driver, ".modal-body"), 1, 300))
        figures("after Undo:")
        audwShoot(driver, "u5-undo-correlation", auduId("norm", "norm_qc_tabs"), sizes = one)
        e2e_switch_workflow_tab(driver, "transcriptomics", "de", timeout = auduTimeout)
        Sys.sleep(5)
        audu("after Undo, heat map:", audwPicture(driver, plot))
        audwShoot(driver, "u6-undo-analysis", sizes = one)
        # the exported session, loaded into the same project
        archive <- list.files(root, pattern = "[.]msdia[.]tar$", recursive = TRUE, full.names = TRUE)
        audu("session files:", length(archive))
        e2e_upload_file(driver, auduId("da", "session_archive_standard"), archive[[1L]])
        Sys.sleep(8)
        e2e_click_testid(driver, "trx-da-load-session", timeout = auduTimeout)
        Sys.sleep(5)
        audu("load asks:", substr(auduText(driver, ".modal-dialog"), 1, 400))
        for (button in c("confirm_replace_session", "confirm_load_session")) {
            driver$run_js(sprintf("var b = document.getElementById('%s'); if (b) { b.click(); }", auduId("da", button)))
            Sys.sleep(5)
        }
        Sys.sleep(25)
        audu("after load, message:", substr(auduText(driver, ".shiny-notification"), 1, 600))
        audu("after load, heat map:", audwPicture(driver, plot))
        e2e_switch_workflow_tab(driver, "transcriptomics", "norm", timeout = auduTimeout)
        figures("after load:")
        audwShoot(driver, "u7-loaded-correlation", auduId("norm", "norm_qc_tabs"), sizes = one)
    })
    expect_true(TRUE)
})
