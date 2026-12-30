# The app with the background worker: a first and a second normalisation run that fail are told on the page. The failure
# is made by the test (`normFailApp`): the worker gets an offset that is not a number. Run through
# ux-layout-norm-worker-fail-run.R. The second case ends the worker process
# during the step, from the test. Synthetic fixtures only.
library(testthat)

# One case: its project and application folders lie under this session's temporary folder, so that they can be saved.
normFailCase <- function(case_id, journey) {
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[["metab_lc"]]
    root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    application <- paste0(root, "-application")
    e2e_metabolomics_project_paths(root, case_id)
    flag <- file.path(root, "fail-the-run")
    driver <- normFailDriver(case_id, flag, worker = TRUE, directory = application)
    on.exit({
        normFailKeep(driver, case_id, c(root, application))
        e2e_stop_driver(driver)
    }, add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, "tile-metabolomics", timeout = 60000L)
        e2e_select_omics(driver, "metabolomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "metab-tab-import", timeout = 60000L)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "metabolomics")
        e2e_wait_for_step_status(driver, "metabolomics", "setup_import", "complete", timeout = 180000L)
        e2e_complete_metab_design_from_manifest(driver, lane, timeout = 180000L)
        e2e_wait_for_step_status(driver, "metabolomics", "design_matrix", "complete", timeout = 180000L)
        e2e_run_metab_qc_finalize(driver, timeout = 600000L)
        e2e_wait_for_step_status(driver, "metabolomics", "quality_control", "complete", timeout = 600000L)
        e2e_switch_workflow_tab(driver, "metabolomics", "norm", timeout = 600000L)
        e2e_wait_for_selector(driver, "metab-tab-norm", timeout = 600000L)
        e2e_set_input_and_idle(driver, e2e_input_id("metabolomics", "norm", "apply_itsd"), FALSE, timeout = 600000L)
        e2e_set_input_and_idle(driver, e2e_input_id("metabolomics", "norm", "norm_method"), "none", timeout = 600000L)
        e2e_choose_ruv_design(driver, "metabolomics", "none", timeout = 600000L)
        journey(driver, flag)
    })
}

test_that("metabolomics with the worker: a failed first and second run", {
    normFailCase("UXN-fail-metab", function(driver, flag)
        normFailJourney(driver, "metabolomics", "metab-norm-run", flag))
})

test_that("metabolomics with the worker: the worker process ends during the step", {
    normFailCase("UXN-kill-metab", function(driver, flag) {
        text <- function(id) paste(driver$get_js(sprintf(
            "((document.getElementById(%s) || {}).textContent || '').replace(/\\s+/g, ' ')",
            jsonlite::toJSON(e2e_input_id("metabolomics", "norm", id), auto_unbox = TRUE))), collapse = "")
        look <- function() paste(text("norm_card"), "| bar:", text("bar_status"))
        e2e_note_notices(driver)
        e2e_click_testid(driver, "metab-norm-run", timeout = 240000L)
        started <- proc.time()[["elapsed"]]
        repeat {
            workers <- normFailWorkers()
            if (length(workers$handle) || proc.time()[["elapsed"]] - started > 240) break
            Sys.sleep(0.05)
        }
        expect_true(length(workers$handle) > 0L)
        message("NORMFAIL metabolomics kill after ", round(proc.time()[["elapsed"]] - started, 1), " s: ",
            paste(workers$command, collapse = " ; "))
        for (handle in workers$handle) try(ps::ps_kill(handle))
        normFailWait(driver, "metabolomics", "4-worker-killed", "[Ee]rror|[Ff]ailed|did not|ended|could not", look)
        Sys.sleep(8)
        message("NORMFAIL metabolomics 4-worker-killed | ", look(), " | notices: ",
            paste(unlist(driver$get_js("window.__noted || []")), collapse = " // "))
        expect_match(look(), "The last run did not finish. Run it again.", fixed = TRUE)
        free <- driver$get_js(paste0("(function(){ var b = document.querySelector('[data-testid=\\\"metab-norm-run\\\"]');",
            " return !!b && !b.disabled && !b.classList.contains('disabled') && !b.classList.contains('msr-pressed'); })()"))
        expect_true(isTRUE(free))
    })
})
