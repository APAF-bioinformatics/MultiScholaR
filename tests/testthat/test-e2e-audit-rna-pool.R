library(testthat)

# Independent audit probe, in the app on the joined layout: RNA with pooled samples in a group of their own, from the
# import to the report, and a session saved and loaded in a second app. It prints facts ("AUDU ..."). Synthetic data.
for (file in c("test-e2e-audit-rna-worker.R", "test-e2e-audit-rna-undo.R")) for (e in parse(testthat::test_path(file))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
}

audqDocx <- function(path) {
    body <- officer::docx_summary(officer::read_docx(path))
    trimws(body$text[!is.na(body$text) & nzchar(trimws(body$text))])
}

test_that("AUDIT pool 1: the whole walk with a pool group", {
    skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_SCREENS_DIR")), "MULTISCHOLAR_SCREENS_DIR is not set")
    skip_if_no_e2e_browser()
    root <- tempfile("pool-")
    dir.create(root)
    runs <- c(paste0("Pool_", 1:3), paste0("K1_", 1:4), paste0("K2_", 1:4))
    group <- c(rep("Pool", 3), rep("K1", 4), rep("K2", 4))
    auduCounts(file.path(root, "counts.tsv"), runs, group)
    # The builder's groups in the order K1, K2, Pool for the comparison boxes of `auduStart`.
    order <- c(4:11, 1:3)
    driver <- e2e_new_app_driver(case_id = "audit-pool-walk", launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L,
        width = 1366L, height = 768L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    one <- list(c(1366L, 768L))
    timeout <- auduTimeout
    e2e_with_failure_artifacts(driver, "audit-pool-walk", {
        auduStart(driver, "audit-pool-walk", root, file.path(root, "counts.tsv"), runs[order], group[order], pooled = paste0("Pool_", 1:3))
        audwShoot(driver, "p1-pca", auduId("norm", "norm_qc_tabs"), sizes = one)
        e2e_switch_workflow_tab(driver, "transcriptomics", "de", timeout = timeout)
        e2e_click_testid(driver, "trx-da-run", timeout = timeout)
        done <- tryCatch({
            e2e_wait_for_step_status(driver, "transcriptomics", "differential_analysis", "complete", timeout = 120000L)
            "complete"
        }, error = function(e) "not complete")
        audu("analysis:", done, "| notices:", substr(auduText(driver, ".shiny-notification"), 1, 700))
        audwShoot(driver, "p2-analysis", sizes = one)
        tab <- function(name) {
            e2e_set_input_and_idle(driver, auduId("da", "da_results_tabs"), name, timeout = timeout)
            Sys.sleep(6)
        }
        tab("Volcano Plot")
        audu("volcano static:", audwPicture(driver, auduId("da", "volcano_static")))
        audwShoot(driver, "p3-volcano", auduId("da", "da_results_tabs"), sizes = one)
        tab("Heatmap")
        audu("heat map:", audwPicture(driver, auduId("da", "heatmap_plot")))
        audwShoot(driver, "p4-heatmap", auduId("da", "heatmap_plot"), sizes = one)
        e2e_click_input_id(driver, auduId("da", "save_heatmap"), timeout = timeout)
        Sys.sleep(5)
        audu("heat map files:", paste(list.files(root, pattern = "heatmap", recursive = TRUE), collapse = " "))
        tab("Results Table")
        audu("summary:", auduText(driver, paste0("#", auduId("da", "da_summary_stats"))))
        audu("tables:", paste(list.files(root, pattern = "da_genes.*(csv|tsv|xlsx)$|^.*DA_.*(csv|tsv|xlsx)$", recursive = TRUE), collapse = " "))
        e2e_switch_workflow_tab(driver, "transcriptomics", "summary", timeout = timeout)
        e2e_wait_for_selector(driver, "trx-tab-summary", timeout = timeout)
        e2e_click_testid(driver, "trx-summary-ruviii-export", timeout = timeout)
        Sys.sleep(15)
        audu("RUVIII:", auduText(driver, paste0("#", auduId("summary", "ruviii_status"))))
        e2e_set_input_and_idle(driver, auduId("summary", "experiment_label"), "audit-pool-walk", timeout = timeout)
        e2e_click_testid(driver, "trx-summary-save-args", timeout = timeout)
        e2e_click_testid(driver, "trx-summary-copy-publication", timeout = timeout)
        Sys.sleep(15)
        audu("copy:", substr(auduText(driver, ".shiny-notification"), 1, 500))
        audwShoot(driver, "p5-copied", sizes = one)
        e2e_click_testid(driver, "trx-summary-generate-report", timeout = timeout)
        e2e_wait_for_selector(driver, "trx-summary-download-report", timeout = timeout)
        report <- e2e_get_download(driver, auduId("summary", "download_report"), artifact_dir = tempfile("report-"), filename = "report.docx")
        file.copy(report, file.path(Sys.getenv("MULTISCHOLAR_SCREENS_DIR"), "pool-report.docx"))
        lines <- audqDocx(report)
        for (line in grep("pool|quality control|group", lines, ignore.case = TRUE, value = TRUE)) audu("report:", substr(line, 1, 500))
        parameters <- list.files(root, pattern = "study_parameters.txt$", recursive = TRUE, full.names = TRUE)
        for (file in utils::head(parameters, 1)) for (line in grep("pool|group|sample", readLines(file, warn = FALSE), ignore.case = TRUE, value = TRUE))
            audu("study_parameters:", substr(line, 1, 300))
    })
    expect_true(TRUE)
})

test_that("AUDIT pool 2: a session with a pool group, closed and loaded in a second app", {
    skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_SCREENS_DIR")), "MULTISCHOLAR_SCREENS_DIR is not set")
    # The session journey of VAL-1254 with two pooled samples added to the counts, in a group of their own.
    text <- readLines(testthat::test_path("test-ux-fix-trx-session-e2e.R"))
    at <- grep("reference <- trxDeclReference(\"trx_edge_12\")", text, fixed = TRUE)
    stopifnot(length(at) == 1L)
    text[at] <- "  reference <- audqReference()"
    at <- grep("h <- .trx_session_journey_helpers()", text, fixed = TRUE)
    stopifnot(length(at) == 1L)
    text[at] <- "  h <- audqHelpers(.trx_session_journey_helpers())"
    journey <- new.env(parent = environment())
    audqReference <- function() {
        from <- trxDeclReference("trx_edge_12")$dir
        dir <- tempfile("pool-corpus-")
        dir.create(dir)
        counts <- utils::read.delim(file.path(from, "counts.tsv"), check.names = FALSE)
        design <- utils::read.delim(file.path(from, "design_matrix.tab"), stringsAsFactors = FALSE)
        counts$Pool_1 <- counts[[design$Run[design$group == "RPMI"][[1L]]]] + 1L
        counts$Pool_2 <- counts[[design$Run[design$group == "Sera"][[1L]]]] + 1L
        utils::write.table(counts, file.path(dir, "counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
        utils::write.table(design, file.path(dir, "design_matrix.tab"), sep = "\t", quote = FALSE, row.names = FALSE)
        list(dir = dir)
    }
    audqHelpers <- function(h) {
        h$.e2e_trx_design <- function(driver, design, timeout) {
            builder <- function(input) h$.e2e_trx("design", paste0("builder-", input))
            groups <- list(RPMI = design$Run[design$group == "RPMI"], Sera = design$Run[design$group == "Sera"], Pool = c("Pool_1", "Pool_2"))
            e2e_switch_workflow_tab(driver, "transcriptomics", "design", timeout = timeout)
            e2e_wait_for_selector(driver, "trx-tab-design", timeout = timeout)
            e2e_set_input_and_idle(driver, builder("main_tabs"), "Factors", timeout = timeout)
            for (group in names(groups)) {
                e2e_set_input_and_idle(driver, builder("new_factor"), group, timeout = timeout)
                e2e_click_input_id(driver, builder("add_factor"), timeout = timeout)
            }
            e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = timeout)
            available <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = timeout)
            for (group in names(groups)) {
                e2e_set_selectize_values(driver, builder("selected_runs"), e2e_match_available_values(groups[[group]], available), timeout = timeout)
                e2e_wait_for_input_id(driver, builder("replicate_start"), timeout = timeout)
                e2e_set_selectize_values(driver, builder("factor1_select"), group, timeout = timeout, multiple = FALSE)
                e2e_click_input_id(driver, builder("assign_metadata"), timeout = timeout)
            }
            e2e_set_selectize_values(driver, builder("sample_role_runs"), e2e_match_available_values(groups$Pool, available), timeout = timeout)
            e2e_set_input_and_idle(driver, builder("sample_role_type"), "pooled", timeout = timeout)
            e2e_click_input_id(driver, builder("set_sample_role"), timeout = timeout)
            e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = timeout)
            e2e_set_selectize_values(driver, builder("contrast_group1"), "Sera", timeout = timeout, multiple = FALSE)
            e2e_set_selectize_values(driver, builder("contrast_group2"), "RPMI", timeout = timeout, multiple = FALSE)
            e2e_click_input_id(driver, builder("add_contrast"), timeout = timeout)
            e2e_click_input_id(driver, builder("save_results"), timeout = timeout)
        }
        h
    }
    for (e in parse(text = text)) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, journey)
    journey$.trx_session_journey()
    message("AUDU session journey with a pool group: finished")
})
