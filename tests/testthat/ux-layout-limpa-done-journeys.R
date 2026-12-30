# DIA with limpa with the background worker, as the installed app runs it: Run, Apply, Compute, the export. After each
# step the page must not say that the run did not finish. Run through ux-layout-limpa-done-run.R. Synthetic data only.
library(testthat)

# The driver and the timed presses of the worker journeys.
for (part in parse(testthat::test_path("ux-layout-norm-worker-free-journeys.R")))
    if (is.call(part) && identical(part[[1L]], as.name("<-"))) eval(part)

test_that("DIA with limpa with the worker: a finished run counts as finished", {
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[["prot_dia_limpa"]]
    case_id <- "UXN-limpa"
    root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    paths <- e2e_proteomics_project_paths(root, case_id)
    driver <- normFreeDriver(case_id)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
        e2e_select_omics(driver, "proteomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
        guiEntryInstallUniprotCache(paths)
        e2e_upload_lane_inputs(driver, lane)
        e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 180000L)
        e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 180000L)
        e2e_run_prot_dia_limpa_qc(driver, timeout = 600000L)
        e2e_switch_workflow_tab(driver, "proteomics", "normalization", timeout = 600000L)
        e2e_wait_for_selector(driver, "prot-tab-normalization", timeout = 600000L)
        e2e_choose_ruv_design(driver, "proteomics", "groups_all_features", timeout = 600000L)
        normFreeFailed$list <- normFreeFailed$seen <- NULL
        ids <- normFreeIds("proteomics")
        clean <- function(step) {
            shown <- normFreeLook(driver, ids)
            message("LIMPADONE ", step, " | card: ", shown$card, " | bar: ", shown$bar)
            expect_no_match(paste(shown$card, shown$bar), "did not finish|Not run yet|No result yet", info = step)
        }
        normFreePress(driver, "proteomics", "run", "Normalisation done", "1-run")
        clean("after the run")
        normFreePress(driver, "proteomics", "apply", "Correlation filter: applied", "2-apply")
        clean("after the filter")
        e2e_click_input_id(driver, e2e_input_id("proteomics", "norm", "apply_ruv_covariates"), timeout = 240000L)
        e2e_wait_for_r6_state(driver, "proteomics", "ruv_covariates", timeout = 600000L)
        e2e_wait_for_idle(driver, timeout = 600000L)
        clean("after Compute")
        e2e_note_notices(driver)
        e2e_click_norm_export(driver, "proteomics")
        e2e_wait_for_noted(driver, "Filtered session data exported successfully", 600000L)
        normFreeShot(driver, "limpa-exported")
        expect_identical(as.character(normFreeFailed$list), character())
    })
})
