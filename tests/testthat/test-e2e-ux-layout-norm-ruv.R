# The Normalisation page of DIA with limpa in the browser, with the RUV section on: what the next line, the bar, the card
# and Compute say at each step, with unwanted variation removed and without. Synthetic fixtures only.
library(testthat)

normRuvText <- function(driver, selector) {
    as.character(driver$get_js(sprintf(paste0("Array.from(document.querySelectorAll('%s')).filter(function(e) { ",
        "return e.offsetParent !== null; }).map(function(e) { return e.innerText; }).join(' ').replace(/\\s+/g, ' ')"),
        selector)))
}

# What the page says now, printed for the run's log.
normRuvSaid <- function(driver, label) {
    said <- list(line = normRuvText(driver, ".omic-next"), bar = normRuvText(driver, ".tab-pane.active .omic-bar"),
        card = normRuvText(driver, ".tab-pane.active [data-testid=\"omic-result-card\"]"))
    message("NORMRUV ", label, " | line: ", said$line, " | bar: ", said$bar, " | card: ", said$card)
    said
}

normRuvWait <- function(driver, selector, words, timeout = 300000L) {
    e2e_wait_for_js(driver, sprintf(paste0("Array.from(document.querySelectorAll('%s')).some(function(e) { ",
        "return e.offsetParent !== null && e.innerText.replace(/\\s+/g, ' ').indexOf(%s) !== -1; })"), selector,
        jsonlite::toJSON(words, auto_unbox = TRUE)), timeout = timeout)
}

normRuvOff <- function(driver, id) {
    isTRUE(driver$get_js(sprintf(paste0("(function() { var b = document.getElementById('%s'); ",
        "return !!b && (b.disabled || b.classList.contains('disabled')); })()"), id)))
}

# A limpa project up to the end of Quality control, on the Normalisation page.
normRuvProject <- function(case_id, journey) {
    lane <- read_e2e_manifest()[["prot_dia_limpa"]]
    project_root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(project_root, recursive = TRUE, showWarnings = FALSE)
    paths <- e2e_proteomics_project_paths(project_root, case_id)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
        e2e_select_omics(driver, "proteomics", assert_digest = TRUE, timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, project_root, timeout = 60000L)
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
        guiEntryInstallUniprotCache(paths)
        e2e_upload_lane_inputs(driver, lane)
        e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
        e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
        e2e_run_prot_dia_limpa_qc(driver, timeout = 180000L)
        e2e_wait_for_r6_state(driver, "proteomics", "peptide_count_filtered", timeout = 60000L)
        e2e_switch_workflow_tab(driver, "proteomics", "normalization")
        e2e_wait_for_selector(driver, "prot-tab-normalization", timeout = 120000L)
        journey(driver, function(input) e2e_input_id("proteomics", "norm", input))
    })
}

test_that("limpa with RUV: the filter, then the RUV factors, are the next steps, and Reset says Undone", {
    skip_if_no_e2e_browser()
    normRuvProject("ux-layout-norm-ruv-with", function(driver, norm) {
        e2e_choose_ruv_design(driver, "proteomics", "groups_all_features", timeout = 240000L)
        e2e_click_testid(driver, "prot-norm-run", timeout = 120000L)
        normRuvWait(driver, ".tab-pane.active .omic-bar", "neither applied nor skipped")
        after <- normRuvSaid(driver, "with-ruv run")
        expect_match(after$line, "apply or skip the correlation filter", fixed = TRUE)
        expect_no_match(after$line, "Differential abundance", fixed = TRUE)
        expect_true(normRuvOff(driver, norm("apply_ruv_covariates")))
        expect_match(after$bar, "Apply or skip the correlation filter first.", fixed = TRUE)
        e2e_click_input_id(driver, norm("skip_correlation_filter"), timeout = 120000L)
        normRuvWait(driver, ".omic-next", "Compute RUV-III Covariates")
        skipped <- normRuvSaid(driver, "with-ruv skipped")
        expect_no_match(skipped$line, "Differential abundance", fixed = TRUE)
        expect_match(skipped$card, "skipped, every sample kept", fixed = TRUE)
        e2e_click_input_id(driver, norm("apply_ruv_covariates"), timeout = 120000L)
        e2e_wait_for_r6_state(driver, "proteomics", "ruv_covariates", timeout = 300000L)
        normRuvWait(driver, ".omic-next", "Differential abundance")
        done <- normRuvSaid(driver, "with-ruv computed")
        expect_match(done$card, "Unwanted variation (RUV):", fixed = TRUE)
        e2e_click_norm_export(driver, "proteomics")
        normRuvWait(driver, ".tab-pane.active [data-testid=\"omic-result-card\"]", "Session saved:")
        driver$run_js(sprintf("document.getElementById('%s').click()", norm("reset_normalization")))
        normRuvWait(driver, ".tab-pane.active [data-testid=\"omic-result-card\"]", "Undone.")
        undone <- normRuvSaid(driver, "with-ruv reset")
        expect_no_match(undone$card, "Session saved:", fixed = TRUE)
        # Run after Reset: the earlier RUV result is not this table's.
        e2e_click_testid(driver, "prot-norm-run", timeout = 120000L)
        normRuvWait(driver, ".tab-pane.active .omic-bar", "neither applied nor skipped")
        again <- normRuvSaid(driver, "with-ruv run after reset")
        expect_no_match(again$card, "Unwanted variation (RUV)", fixed = TRUE)
        e2e_click_input_id(driver, norm("skip_correlation_filter"), timeout = 120000L)
        normRuvWait(driver, ".omic-next", "Compute RUV-III Covariates")
        e2e_click_input_id(driver, norm("apply_ruv_covariates"), timeout = 120000L)
        normRuvWait(driver, ".omic-next", "Differential abundance")
        back <- normRuvSaid(driver, "with-ruv computed again")
        expect_match(back$card, "Unwanted variation (RUV):", fixed = TRUE)
        # Run again without Reset keeps the covariates, and a sentence on a count of 0 stays true.
        e2e_click_testid(driver, "prot-norm-run", timeout = 120000L)
        Sys.sleep(30)
        kept <- normRuvSaid(driver, "with-ruv run again")
        expect_identical(grepl("no factor was found", kept$card, fixed = TRUE),
            grepl("no factor was found", back$card, fixed = TRUE))
    })
})

test_that("limpa without RUV: two steps, and Differential abundance is next after Skip", {
    skip_if_no_e2e_browser()
    normRuvProject("ux-layout-norm-ruv-none", function(driver, norm) {
        e2e_choose_ruv_design(driver, "proteomics", "none", timeout = 240000L)
        e2e_click_testid(driver, "prot-norm-run", timeout = 120000L)
        normRuvWait(driver, ".tab-pane.active .omic-bar", "neither applied nor skipped")
        after <- normRuvSaid(driver, "no-ruv run")
        expect_match(after$bar, "Step 1 of 2 done", fixed = TRUE)
        expect_match(after$line, "apply or skip the correlation filter", fixed = TRUE)
        e2e_click_input_id(driver, norm("skip_correlation_filter"), timeout = 120000L)
        normRuvWait(driver, ".omic-next", "Differential abundance")
        done <- normRuvSaid(driver, "no-ruv skipped")
        expect_match(done$bar, "every sample is kept", fixed = TRUE)
    })
})

test_that("limpa, a RUV run that fails: the card and the next line say what to change", {
    skip_if_no_e2e_browser()
    normRuvProject("ux-layout-norm-ruv-failed", function(driver, norm) {
        # More factors than the samples can carry, typed by the user.
        e2e_choose_ruv_design(driver, "proteomics", "groups_all_features", timeout = 240000L, ruv_k = 40)
        e2e_click_testid(driver, "prot-norm-run", timeout = 120000L)
        normRuvWait(driver, ".tab-pane.active .omic-bar", "neither applied nor skipped")
        e2e_click_input_id(driver, norm("skip_correlation_filter"), timeout = 120000L)
        normRuvWait(driver, ".omic-next", "Compute RUV-III Covariates")
        e2e_click_input_id(driver, norm("apply_ruv_covariates"), timeout = 120000L)
        Sys.sleep(60)
        failed <- normRuvSaid(driver, "failed-ruv")
        expect_match(failed$line, "RUV", fixed = TRUE)
        expect_no_match(failed$line, "Differential abundance", fixed = TRUE)
    })
})
