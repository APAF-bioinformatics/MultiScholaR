# The Normalisation page with the background worker, as the installed app runs it: after each step the buttons are free
# within 10 seconds and no step is said to be unconfirmed. Synthetic fixtures only.
library(testthat)

normWorkerDriver <- function(case_id) {
    skip_if_no_e2e_browser()
    project <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
    app <- local({
        app_project_dir <- project
        function() {
            setwd(app_project_dir)
            options(multischolar.test_mode = TRUE, multischolar.workflow_launcher = "process")
            # the installed package, past the test run's own library(), which would load the source tree
            attachNamespace(loadNamespace("MultiScholaR"))
            application <- MultiScholaR:::WorkflowExecutionApplication$new()
            directory <- tempfile("application-")
            dir.create(directory)
            application$config <- MultiScholaR:::workflowProcessApplicationConfig(directory, FALSE, 0L)
            application$pid <- Sys.getpid()
            run_app(test_mode = TRUE, workflow_execution = application)
        }
    })
    shinytest2::AppDriver$new(app_dir = app, name = case_id, seed = 20260428L, timeout = 90000L,
        load_timeout = 180000L, width = 1366L, height = 768L, screenshot_args = list(selector = "viewport"),
        options = list(multischolar.test_mode = TRUE, shiny.testmode = TRUE))
}

normWorkerHas <- function(driver, words, timeout = 600000L) {
    e2e_wait_for_js(driver, sprintf(paste0("Array.from(document.querySelectorAll('.tab-pane.active ",
        "[data-testid=\"omic-result-card\"]')).some(function(e) { return e.offsetParent !== null && ",
        "e.innerText.replace(/\\s+/g, ' ').indexOf(%s) !== -1; })"), jsonlite::toJSON(words, auto_unbox = TRUE)),
        timeout = timeout)
}

# The result is on the card: the Run button comes back within 10 seconds and no press is still marked.
normWorkerFree <- function(driver, omic, label) {
    started <- proc.time()[["elapsed"]]
    run <- if (omic == "proteomics") "prot-norm-run" else "lipid-norm-run"
    driver$wait_for_js(sprintf(paste0("(function() { var b = document.querySelector('[data-testid=\"%s\"]'); ",
        "return !!b && !b.disabled && !b.classList.contains('disabled') && ",
        "!document.querySelector('.tab-pane.active .msr-pressed'); })()"), run), timeout = 10000L)
    message("NORMWORKER ", omic, " ", label, ": buttons free after ", round(proc.time()[["elapsed"]] - started, 1), " s")
    log <- utils::capture.output(print(driver$get_logs()))
    expect_false(any(grepl("did not confirm", log, fixed = TRUE)), info = paste(omic, label))
}

normWorkerRun <- function(driver, omic) {
    e2e_click_testid(driver, if (omic == "proteomics") "prot-norm-run" else "lipid-norm-run", timeout = 600000L)
}

normWorkerFilter <- function(driver, omic, tab, button, words) {
    e2e_click_input_id(driver, e2e_input_id(omic, tab, button), timeout = 600000L)
    normWorkerHas(driver, words)
    normWorkerFree(driver, omic, button)
}

normWorkerReset <- function(driver, omic, tab) {
    driver$run_js(sprintf("document.getElementById('%s').click()", e2e_input_id(omic, tab, "reset_normalization")))
    normWorkerHas(driver, "Undone.")
}

normWorkerCase <- function(case_id, code) {
    driver <- normWorkerDriver(case_id)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    done <- FALSE
    on.exit(if (!done) message(paste(utils::tail(utils::capture.output(print(driver$get_logs())), 150L),
        collapse = "\n")), add = TRUE, after = FALSE)
    e2e_with_failure_artifacts(driver, case_id, code(driver))
    done <- TRUE
}

test_that("proteomics with the worker: run, filter skipped and applied, RUV: the buttons come back at once", {
    lane <- read_e2e_manifest()[["prot_dia_limpa"]]
    case_id <- "ux-layout-norm-worker-prot"
    root <- tempfile("worker-")
    dir.create(root)
    paths <- e2e_proteomics_project_paths(root, case_id)
    normWorkerCase(case_id, function(driver) {
        e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
        e2e_select_omics(driver, "proteomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
        guiEntryInstallUniprotCache(paths)
        e2e_upload_lane_inputs(driver, lane)
        e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
        e2e_run_prot_dia_limpa_qc(driver, timeout = 300000L)
        e2e_wait_for_r6_state(driver, "proteomics", "peptide_count_filtered", timeout = 120000L)
        e2e_switch_workflow_tab(driver, "proteomics", "normalization")
        e2e_wait_for_selector(driver, "prot-tab-normalization", timeout = 120000L)
        e2e_choose_ruv_design(driver, "proteomics", "groups_all_features", timeout = 240000L)
        normWorkerRun(driver, "proteomics")
        normWorkerHas(driver, "Normalisation done")
        normWorkerFree(driver, "proteomics", "run")
        normWorkerFilter(driver, "proteomics", "norm", "skip_correlation_filter", "skipped, every sample kept")
        e2e_click_input_id(driver, e2e_input_id("proteomics", "norm", "apply_ruv_covariates"), timeout = 600000L)
        normWorkerHas(driver, "Unwanted variation (RUV):")
        normWorkerFree(driver, "proteomics", "ruv")
        normWorkerReset(driver, "proteomics", "norm")
        normWorkerRun(driver, "proteomics")
        normWorkerHas(driver, "Normalisation done")
        normWorkerFree(driver, "proteomics", "second run")
        normWorkerFilter(driver, "proteomics", "norm", "apply_correlation_filter", "Correlation filter: applied at")
    })
})

test_that("lipidomics with the worker: run with RUV, filter skipped and applied: the buttons come back at once", {
    lane <- read_e2e_manifest()[["lipid_canonical"]]
    case_id <- "ux-layout-norm-worker-lipid"
    root <- tempfile("worker-")
    dir.create(root)
    normWorkerCase(case_id, function(driver) {
        e2e_wait_for_selector(driver, "tile-lipidomics", timeout = 60000L)
        e2e_select_omics(driver, "lipidomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "lipid-tab-import", timeout = 60000L)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "lipidomics")
        e2e_wait_for_step_status(driver, "lipidomics", "setup_import", "complete", timeout = 120000L)
        e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
        e2e_run_lipid_qc_finalize(driver, timeout = 300000L)
        e2e_switch_workflow_tab(driver, "lipidomics", "norm", timeout = 120000L)
        e2e_set_input_and_idle(driver, e2e_input_id("lipidomics", "norm", "apply_itsd"), FALSE, timeout = 120000L)
        e2e_choose_ruv_design(driver, "lipidomics", "groups_all_features", timeout = 240000L)
        normWorkerRun(driver, "lipidomics")
        normWorkerHas(driver, "Normalisation done")
        normWorkerFree(driver, "lipidomics", "run")
        normWorkerFilter(driver, "lipidomics", "norm", "skip_correlation_filter", "skipped, every sample kept")
        normWorkerReset(driver, "lipidomics", "norm")
        normWorkerRun(driver, "lipidomics")
        normWorkerHas(driver, "Normalisation done")
        normWorkerFree(driver, "lipidomics", "second run")
        normWorkerFilter(driver, "lipidomics", "norm", "apply_correlation_filter", "Correlation filter: applied at")
    })
})
