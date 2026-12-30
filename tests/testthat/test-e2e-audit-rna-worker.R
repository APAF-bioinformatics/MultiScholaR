library(testthat)

# Independent audit probe: the RNA heat map and correlation tab in the app with the separate worker process, 26,000
# synthetic genes x 24 samples in three groups, at 1366 x 768 and 1024 x 768, light and dark. It prints facts
# ("AUDW ...") and takes pictures; it runs only when MULTISCHOLAR_SCREENS_DIR names a folder.

audw <- function(...) message("AUDW ", paste(..., collapse = " "))

audwDriver <- function(case_id) {
    skip_if_no_e2e_browser()
    project <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
    app <- local({
        app_project_dir <- project
        function() {
            setwd(app_project_dir)
            options(multischolar.test_mode = TRUE, multischolar.workflow_launcher = "process")
            attachNamespace(loadNamespace("MultiScholaR"))
            application <- MultiScholaR:::WorkflowExecutionApplication$new()
            directory <- tempfile("application-")
            dir.create(directory)
            application$config <- MultiScholaR:::workflowProcessApplicationConfig(directory, FALSE, 0L)
            application$pid <- Sys.getpid()
            run_app(test_mode = TRUE, workflow_execution = application)
        }
    })
    shinytest2::AppDriver$new(app_dir = app, name = case_id, seed = 20261230L, timeout = 90000L,
        load_timeout = 180000L, width = 1366L, height = 768L, screenshot_args = list(selector = "viewport"),
        options = list(multischolar.test_mode = TRUE, shiny.testmode = TRUE))
}

audwShoot <- function(...) tryCatch(audwPictures(...), error = function(e) audw("pictures not taken:", conditionMessage(e)))

audwPictures <- function(driver, name, id = NULL, sizes = list(c(1366L, 768L), c(1024L, 768L))) {
    for (size in sizes) {
        driver$set_window_size(size[[1L]], size[[2L]], wait = FALSE)
        Sys.sleep(4)
        if (is.null(id)) driver$run_js("window.scrollTo(0, 0)") else
            driver$run_js(sprintf("var e = document.getElementById('%s'); if (e) { e.scrollIntoView(); }", id))
        for (theme in c("light", "dark")) {
            driver$run_js(sprintf("document.body.classList.toggle('dark-mode', %s)", tolower(theme == "dark")))
            Sys.sleep(1)
            driver$get_screenshot(file.path(Sys.getenv("MULTISCHOLAR_SCREENS_DIR"), paste0(name, "-", size[[1L]], "-", theme, ".png")),
                selector = "viewport")
        }
    }
    driver$run_js("document.body.classList.remove('dark-mode')")
    driver$set_window_size(1366L, 768L, wait = FALSE)
    Sys.sleep(3)
}

audwPicture <- function(driver, id) {
    driver$get_js(sprintf(paste0("(function() { var e = document.getElementById('%s'); if (!e) { return 'absent'; } ",
        "var i = e.querySelector('img'); return i && i.getAttribute('src') && i.naturalWidth > 0 ? ",
        "'drawn ' + i.clientWidth + 'x' + i.clientHeight + ' shown, ' + i.naturalWidth + 'x' + i.naturalHeight + ' file' : ",
        "'text: ' + e.innerText + ' | alt: ' + (i ? i.getAttribute('alt') : ''); })()"), id))
}

# Seconds from an input's change until the plot has a new picture (or an answer without one).
audwRedraw <- function(driver, plot, input, value, limit = 600) {
    driver$run_js(sprintf("window.audOld = (document.querySelector('#%s img') || {}).src || '';", plot))
    started <- proc.time()[["elapsed"]]
    driver$run_js(sprintf("Shiny.setInputValue('%s', %s)", input, jsonlite::toJSON(value, auto_unbox = TRUE)))
    done <- tryCatch({
        driver$wait_for_js(sprintf(paste0("(function() { var e = document.getElementById('%s'); var i = e.querySelector('img'); ",
            "return !e.classList.contains('recalculating') && ((i && i.src !== window.audOld) || !!e.querySelector('.shiny-output-error') || ",
            "e.classList.contains('shiny-output-error')); })()"), plot), timeout = limit * 1000)
        TRUE
    }, error = function(e) FALSE)
    sprintf("%.1f s%s", proc.time()[["elapsed"]] - started, if (done) "" else " (no new picture)")
}

audwMemory <- function(label) audw("memory", label, paste(system("ps -eo rss,etimes,args --sort=-rss | grep -i '[/]R/bin/exec/R\\|[R]script\\|[/]exec/R ' | head -4 | cut -c1-90", intern = TRUE), collapse = " || "))

test_that("AUDIT 8: the RNA heat map and correlation with the worker and 26,000 genes", {
    skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_SCREENS_DIR")), "MULTISCHOLAR_SCREENS_DIR is not set")
    case_id <- "audit-rna-worker"
    root <- tempfile("audit-")
    dir.create(root)
    set.seed(77L)
    genes <- 26000L
    groups <- c("K1", "K2", "K3")
    group <- rep(groups, each = 8L)
    runs <- paste0(group, "_s", rep(1:8, 3L))
    base <- stats::rgamma(genes, shape = 1.2, rate = 0.004)
    up2 <- c(rep(1.3, 1500L), rep(0, genes - 1500L))
    up3 <- c(rep(0, 1500L), rep(-1.4, 1500L), rep(0, genes - 3000L))
    batch <- stats::rnorm(length(runs), 0, 0.5)
    load <- stats::rnorm(genes, 0, 0.4)
    counts <- vapply(seq_along(runs), function(j) stats::rnbinom(genes, size = 9,
        mu = base * exp(load * batch[[j]] + up2 * (group[[j]] == "K2") + up3 * (group[[j]] == "K3"))), numeric(genes))
    colnames(counts) <- runs
    counts_file <- file.path(root, "counts.tsv")
    utils::write.table(data.frame(GeneID = sprintf("GENE%05d", seq_len(genes)), GeneName = paste0("sym", seq_len(genes)), counts),
        counts_file, sep = "\t", quote = FALSE, row.names = FALSE)
    project_base <- e2e_project_base_dir(root, case_id)
    results <- file.path(project_base, "results", "transcriptomics")
    summary_dir <- file.path(project_base, "results_summary", "transcriptomics")
    timeout <- 900000L
    id <- function(step, input) e2e_input_id("transcriptomics", step, input)
    driver <- audwDriver(case_id)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    on.exit({
        log <- utils::capture.output(print(driver$get_logs()))
        for (words in c("argument is of length zero", "did not confirm", "Error in", "Warning: Error")) {
            hits <- grep(words, log, fixed = TRUE, value = TRUE)
            audw("log lines with", shQuote(words), ":", length(hits), paste(utils::head(substr(hits, 1, 220), 4), collapse = " || "))
        }
    }, add = TRUE, after = FALSE)
    step <- function(name, status) {
        started <- proc.time()[["elapsed"]]
        e2e_wait_for_step_status(driver, "transcriptomics", status, "complete", timeout = timeout)
        audw(name, "complete after", round(proc.time()[["elapsed"]] - started, 1), "s")
    }
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, "tile-transcriptomics", timeout = 60000L)
        e2e_select_omics(driver, "transcriptomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "trx-tab-import", timeout = timeout)
        e2e_upload_file(driver, id("import", "assay1_file_std"), counts_file)
        e2e_wait_for_idle(driver, timeout = timeout)
        e2e_click_testid(driver, "trx-import-process", timeout = timeout)
        step("import", "setup_import")
        builder <- function(input) id("design", paste0("builder-", input))
        e2e_switch_workflow_tab(driver, "transcriptomics", "design", timeout = timeout)
        e2e_wait_for_selector(driver, "trx-tab-design", timeout = timeout)
        e2e_set_input_and_idle(driver, builder("main_tabs"), "Factors", timeout = timeout)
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
        e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = timeout)
        for (pair in list(c("K2", "K1"), c("K3", "K1"))) {
            e2e_set_selectize_values(driver, builder("contrast_group1"), pair[[1L]], timeout = timeout, multiple = FALSE)
            e2e_set_selectize_values(driver, builder("contrast_group2"), pair[[2L]], timeout = timeout, multiple = FALSE)
            e2e_click_input_id(driver, builder("add_contrast"), timeout = timeout)
        }
        e2e_click_input_id(driver, builder("save_results"), timeout = timeout)
        step("design", "design_matrix")
        e2e_switch_workflow_tab(driver, "transcriptomics", "qc", timeout = timeout)
        e2e_wait_for_selector(driver, "trx-tab-qc", timeout = timeout)
        e2e_click_testid(driver, "trx-qc-apply-filter", timeout = timeout)
        e2e_wait_for_r6_state(driver, "transcriptomics", "trx_expression_filtered", timeout = timeout)
        e2e_set_input_and_idle(driver, id("qc", "trx_qc_tabs"), "Finalise QC", timeout = timeout)
        e2e_click_input_id(driver, id("qc", "s4_finalize-finalize_qc"), timeout = timeout)
        step("QC", "quality_control")
        e2e_switch_workflow_tab(driver, "transcriptomics", "norm", timeout = timeout)
        e2e_choose_ruv_design(driver, "transcriptomics", "groups_all_features", timeout = timeout)
        e2e_click_testid(driver, "trx-norm-run", timeout = timeout)
        step("normalisation 1", "normalization")
        e2e_set_input_and_idle(driver, id("norm", "norm_qc_tabs"), "Correlation", timeout = timeout)
        Sys.sleep(15)
        slots <- function(label) for (stage in c("post_filter", "post_norm", "ruv_corrected")) audw(label, "correlation", stage,
            audwPicture(driver, id("norm", paste0("correlation_", stage, "_assay1"))))
        slots("after normalisation 1")
        audwMemory("after normalisation")
        audwShoot(driver, "w1-correlation", id("norm", "norm_qc_tabs"))

        e2e_switch_workflow_tab(driver, "transcriptomics", "de", timeout = timeout)
        e2e_click_testid(driver, "trx-da-run", timeout = timeout)
        step("DA 1", "differential_analysis")
        Sys.sleep(5)
        e2e_set_input_and_idle(driver, id("da", "da_results_tabs"), "Heatmap", timeout = timeout)
        Sys.sleep(10)
        plot <- id("da", "heatmap_plot")
        audw("first heat map:", audwPicture(driver, plot))
        audwShoot(driver, "w2-heatmap-controls", id("da", "da_results_tabs"))
        audwShoot(driver, "w3-heatmap", plot)
        for (n in c(51, 200, 1000, 3000)) audw("Top N", n, "redrawn in", audwRedraw(driver, plot, id("da", "heatmap_top_n"), n), audwPicture(driver, plot))
        audwMemory("after heat maps")
        audw("back to 30:", audwRedraw(driver, plot, id("da", "heatmap_top_n"), 30))
        audw("gene labels:", audwRedraw(driver, plot, id("da", "heatmap_show_labels"), TRUE))
        audwShoot(driver, "w4-heatmap-labels", plot)
        audw("other comparison:", audwRedraw(driver, plot, id("da", "heatmap_contrast"),
            utils::tail(e2e_selectize_option_values(driver, id("da", "heatmap_contrast"), timeout = timeout), 1L)[[1L]]))
        audwShoot(driver, "w5-heatmap-second", plot, sizes = list(c(1366L, 768L)))
        audw("Top N 0:", audwRedraw(driver, plot, id("da", "heatmap_top_n"), 0, limit = 30), audwPicture(driver, plot))
        audwShoot(driver, "w6-heatmap-top0", plot, sizes = list(c(1366L, 768L)))
        audw("back to 30:", audwRedraw(driver, plot, id("da", "heatmap_top_n"), 30))
        e2e_click_input_id(driver, id("da", "save_heatmap"), timeout = timeout)
        Sys.sleep(8)
        saved <- list.files(file.path(results, "publication_graphs", "Heatmap"))
        audw("saved:", paste(saved, collapse = " "))

        e2e_switch_workflow_tab(driver, "transcriptomics", "summary", timeout = timeout)
        e2e_wait_for_selector(driver, "trx-tab-summary", timeout = timeout)
        exported <- tryCatch({
            e2e_click_input_id(driver, id("summary", "run_ruviii_export"), timeout = timeout)
            Sys.sleep(45)
            "pressed"
        }, error = function(e) conditionMessage(e))
        audw("RUVIII export:", exported, "files:", paste(list.files(file.path(results, "gene_qc"), pattern = "ruviii"), collapse = " "))
        e2e_set_input_and_idle(driver, id("summary", "experiment_label"), case_id, timeout = timeout)
        e2e_click_testid(driver, "trx-summary-save-args", timeout = timeout)
        copy <- function(label) {
            e2e_click_testid(driver, "trx-summary-copy-publication", timeout = timeout)
            Sys.sleep(25)
            audw(label, "QC_figures:", paste(list.files(file.path(summary_dir, "QC_figures")), collapse = " "))
            audw(label, "Heatmap:", paste(list.files(file.path(summary_dir, "Publication_figures", "Heatmap")), collapse = " "))
        }
        copy("copy 1")
        audwShoot(driver, "w7-copied", sizes = list(c(1366L, 768L)))

        e2e_switch_workflow_tab(driver, "transcriptomics", "norm", timeout = timeout)
        e2e_choose_ruv_design(driver, "transcriptomics", "none", timeout = timeout)
        e2e_click_testid(driver, "trx-norm-run", timeout = timeout)
        Sys.sleep(20)
        step("normalisation 2", "normalization")
        Sys.sleep(15)
        slots("after normalisation 2")
        audwShoot(driver, "w8-correlation-k0", id("norm", "norm_qc_tabs"), sizes = list(c(1366L, 768L)))
        e2e_switch_workflow_tab(driver, "transcriptomics", "de", timeout = timeout)
        Sys.sleep(5)
        audw("heat map after normalisation 2, before the analysis:", audwPicture(driver, plot))
        audwShoot(driver, "w9-out-of-date", sizes = list(c(1366L, 768L)))
        e2e_click_testid(driver, "trx-da-run", timeout = timeout)
        Sys.sleep(20)
        step("DA 2", "differential_analysis")
        Sys.sleep(15)
        audw("heat map after the second analysis:", audwPicture(driver, plot))
        e2e_switch_workflow_tab(driver, "transcriptomics", "summary", timeout = timeout)
        copy("copy 2")
        audw("copy text:", gsub("\\s+", " ", driver$get_js(sprintf("(document.getElementById('%s') || {}).innerText || ''", id("summary", "copy_status")))))
        audwShoot(driver, "w10-copied-again", sizes = list(c(1366L, 768L)))
    })
    expect_true(length(saved) >= 3L)
})
