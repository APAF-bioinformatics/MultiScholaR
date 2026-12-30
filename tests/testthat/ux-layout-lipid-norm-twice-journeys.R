# Lipid normalisation with the background worker, run twice in one session: each time the card must read "Normalisation
# done", and once the correlation filter is skipped the step list must mark Normalisation as done. Run through ux-layout-lipid-norm-twice-run.R. Synthetic
# fixtures only.
library(testthat)

# the driver and the timed press of the Normalisation worker journeys, without their tests
for (expr in parse(testthat::test_path("ux-layout-norm-worker-free-journeys.R"))) {
    if (identical(expr[[1L]], as.name("<-"))) eval(expr)
}

# What the step list shows on the Normalisation tab.
lipidTwiceStep <- function(driver) {
    as.character(driver$get_js(paste0("(function(){ var a = document.querySelector('ul.omic-steps > li > ",
        "a[data-value=\"norm\"]'); if (!a) return 'absent'; var w = a.querySelector('.omic-step-word'); ",
        "return a.getAttribute('data-omic-state') + ' | ' + (w ? w.textContent : ''); })()")))
}

test_that("lipidomics with the worker: normalisation run twice marks the step and finishes the card", {
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[["lipid_canonical"]]
    case_id <- "UXN-lipid-twice"
    root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    e2e_lipidomics_project_paths(root, case_id)
    driver <- normFreeDriver(case_id)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, "tile-lipidomics", timeout = 60000L)
        e2e_select_omics(driver, "lipidomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "lipid-tab-import", timeout = 60000L)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "lipidomics")
        e2e_wait_for_step_status(driver, "lipidomics", "setup_import", "complete", timeout = 180000L)
        e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
        e2e_run_lipid_qc_finalize(driver, timeout = 600000L)
        e2e_wait_for_step_status(driver, "lipidomics", "quality_control", "complete", timeout = 600000L)
        e2e_switch_workflow_tab(driver, "lipidomics", "norm", timeout = 600000L)
        e2e_wait_for_selector(driver, "lipid-tab-norm", timeout = 600000L)
        e2e_set_input_and_idle(driver, e2e_input_id("lipidomics", "norm", "apply_itsd"), FALSE, timeout = 600000L)
        e2e_choose_ruv_design(driver, "lipidomics", "groups_all_features", timeout = 600000L)
        normFreeFailed$list <- normFreeFailed$seen <- NULL
        # the step is done once the correlation filter is applied or skipped: until then it is the one to do
        for (run in c("run-1", "run-2")) {
            normFreePress(driver, "lipidomics", "run", "Normalisation done", run, quiet_end = run == "run-2")
            Sys.sleep(5)
            card <- normFreeLook(driver, normFreeIds("lipidomics")[c("run", "apply", "skip")])$card
            step <- lipidTwiceStep(driver)
            message("NORMTWICE ", run, ": step list '", step, "' | card '", substr(card, 1L, 200L), "'")
            normFreeShot(driver, paste("lipid-twice", run, "settled", sep = "-"))
            expect_match(card, "Normalisation done", fixed = TRUE, info = run)
            expect_no_match(card, "Normalisation is running", fixed = TRUE, info = run)
            expect_match(step, "^now [|]", info = run)
            normFreePress(driver, "lipidomics", "skip", "Correlation filter: skipped", paste0(run, "-skip"))
            Sys.sleep(5)
            step <- lipidTwiceStep(driver)
            message("NORMTWICE ", run, " after Skip: step list '", step, "'")
            expect_match(step, "^done [|]", info = run)
        }
        expect_identical(as.character(normFreeFailed$list), character())
    })
})
