# Screenshots at 1366 x 768, both themes, of the states of the Normalisation page, and at that size the filled button on
# the screen without scrolling. Runs only when MULTISCHOLAR_SCREENS_DIR names a folder. Synthetic fixtures only; RUV is
# set to no removal with the page's own control.
library(testthat)

screensDir <- function() Sys.getenv("MULTISCHOLAR_SCREENS_DIR")

# Both themes of what is on the screen now.
screensShoot <- function(driver, name) {
    for (theme in c("light", "dark")) {
        driver$run_js(sprintf("document.body.classList.toggle('dark-mode', %s)", tolower(theme == "dark")))
        Sys.sleep(1)
        driver$get_screenshot(file.path(screensDir(), paste0(name, "-", theme, ".png")), selector = "viewport")
    }
    driver$run_js("document.body.classList.remove('dark-mode')")
}

# The run has drawn its plots once Skip stands in the bar. The step itself is complete only after Apply or Skip.
screensWaitForRun <- function(driver, skip, timeout) {
    e2e_wait_for_js(driver, script = sprintf(paste0("(function() { var b = document.getElementById('%s'); ",
        "return !!b && b.offsetParent !== null && !b.disabled && !b.classList.contains('disabled'); })()"), skip),
        timeout = timeout)
}

# One line about the page as the browser has it, for the run's console and the folder.
screensNote <- function(name, text) {
    line <- paste0("SCREENS ", name, ": ", paste(text, collapse = " "))
    message(line)
    cat(line, "\n", sep = "", file = file.path(screensDir(), "checks.txt"), append = TRUE)
}

# The page from its top: what is filled, whether it is on the screen, what the bar says.
screensNormPage <- function(driver, omic, tab, name, filled = TRUE) {
    e2e_switch_workflow_tab(driver, omic, tab, timeout = 120000L)
    Sys.sleep(5)
    driver$run_js("window.scrollTo(0, 0)")
    screensShoot(driver, name)
    buttons <- driver$get_js(paste0("Array.from(document.querySelectorAll('.tab-pane.active .omic-bar button, ",
        ".tab-pane.active .omic-bar a.btn')).filter(function(e) { return e.offsetParent !== null; }).map(function(e) { ",
        "var r = e.getBoundingClientRect(); return e.id + ' ' + (e.closest('.omic-main') ? 'filled' : 'outlined') + ",
        "(e.disabled || e.classList.contains('disabled') ? ' off' : '') + ' ' + Math.round(r.top) + '-' + ",
        "Math.round(r.bottom); }).join('; ')"))
    said <- driver$get_js(paste0("Array.from(document.querySelectorAll('.tab-pane.active .omic-bar .omic-status'))",
        ".filter(function(e) { return e.offsetParent !== null; }).map(function(e) { return e.innerText; }).join(' ')"))
    screensNote(name, c("buttons:", buttons, "| bar:", gsub("[[:space:]]+", " ", said)))
    # No output of the page is left turning: nothing that is on the screen still waits for its first value.
    turning <- driver$get_js(paste0("Array.from(document.querySelectorAll('.tab-pane.active .recalculating'))",
        ".filter(function(e) { return e.offsetParent !== null; }).map(function(e) { return e.id; }).join(' ')"))
    screensNote(name, c("turning:", turning))
    expect_identical(as.character(turning), "", info = name)
    if (filled) expect_match(as.character(buttons), "filled", info = paste(name, buttons))
    driver$run_js("window.scrollTo(0, document.body.scrollHeight)")
    Sys.sleep(1)
    screensShoot(driver, paste0(name, "-scrolled"))
    driver$run_js("window.scrollTo(0, 0)")
    invisible(as.character(buttons))
}

# The app's log, printed when a journey stops.
screensWithLog <- function(driver, code) {
    done <- FALSE
    on.exit(if (!done) message(paste(utils::tail(utils::capture.output(print(driver$get_logs())), 150L), collapse = "\n")))
    force(code)
    done <- TRUE
}

screensDriver <- function(case_id) {
    e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L,
        width = 1366L, height = 768L)
}

screensNormJourney <- function(omic, lane_name, journey) {
    skip_if(!nzchar(screensDir()), "MULTISCHOLAR_SCREENS_DIR is not set")
    skip_if_no_e2e_browser()
    dir.create(screensDir(), showWarnings = FALSE, recursive = TRUE)
    case_id <- paste0("ux-layout-norm-screens-", omic)
    lane <- read_e2e_manifest()[[lane_name]]
    root <- tempfile("screens-")
    dir.create(root)
    driver <- screensDriver(case_id)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, screensWithLog(driver, {
        e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
        e2e_select_omics(driver, omic, timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        journey(driver, lane, case_id, root)
    }))
}

test_that("proteomics: states of the Normalisation page", {
    screensNormJourney("proteomics", "prot_dia", function(driver, lane, case_id, root) {
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
        guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
        # Quality control is not finished: Run is off and no button is filled
        before <- screensNormPage(driver, "proteomics", "normalization", "prot-norm-1-before-any-data", filled = FALSE)
        expect_match(before, "run_normalization outlined off", fixed = TRUE)
        expect_no_match(before, "filled", fixed = TRUE)
        e2e_switch_workflow_tab(driver, "proteomics", "setup_import", timeout = 120000L)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
        e2e_run_prot_dia_qc(driver, timeout = 180000L)
        e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
        screensNormPage(driver, "proteomics", "normalization", "prot-norm-2-ready")
        norm <- function(input) e2e_input_id("proteomics", "norm", input)
        e2e_set_input_and_idle(driver, norm("ruv_mode"), "skip", timeout = 120000L)
        driver$run_js(sprintf("document.getElementById('%s').click()", norm("run_normalization")))
        Sys.sleep(0.5)
        screensShoot(driver, "prot-norm-3-running")
        screensWaitForRun(driver, norm("skip_correlation_filter"), timeout = 900000L)
        Sys.sleep(20)
        screensNormPage(driver, "proteomics", "normalization", "prot-norm-4-filter-open", filled = FALSE)
        e2e_set_input_and_idle(driver, norm("min_pearson_correlation_threshold"), 1, timeout = 120000L)
        Sys.sleep(5)
        screensNormPage(driver, "proteomics", "normalization", "prot-norm-5-threshold-removes-all", filled = FALSE)
        e2e_set_input_and_idle(driver, norm("min_pearson_correlation_threshold"), 0.5, timeout = 120000L)
        e2e_click_input_id(driver, norm("skip_correlation_filter"), timeout = 240000L)
        Sys.sleep(15)
        screensNormPage(driver, "proteomics", "normalization", "prot-norm-6-done", filled = FALSE)
        # the page's own status line: an inner tab of another page is also an active pane
        expect_match(driver$get_js(sprintf("document.getElementById('%s').innerText", norm("bar_status"))),
            "Correlation filter skipped", fixed = TRUE)
    })
})

test_that("lipidomics: states of the Normalisation page", {
    screensNormJourney("lipidomics", "lipid_canonical", function(driver, lane, case_id, root) {
        e2e_wait_for_selector(driver, "lipid-tab-import", timeout = 60000L)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "lipidomics")
        e2e_wait_for_step_status(driver, "lipidomics", "setup_import", "complete", timeout = 120000L)
        e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
        e2e_run_lipid_qc_finalize(driver, timeout = 120000L)
        screensNormPage(driver, "lipidomics", "norm", "lipid-norm-1-ready")
        norm <- function(input) e2e_input_id("lipidomics", "norm", input)
        e2e_set_input_and_idle(driver, norm("apply_itsd"), FALSE, timeout = 120000L)
        e2e_set_input_and_idle(driver, norm("ruv_mode"), "skip", timeout = 120000L)
        e2e_click_testid(driver, "lipid-norm-run", timeout = 600000L)
        screensWaitForRun(driver, norm("skip_correlation_filter"), timeout = 600000L)
        Sys.sleep(20)
        screensNormPage(driver, "lipidomics", "norm", "lipid-norm-2-filter-open", filled = FALSE)
        e2e_click_input_id(driver, norm("apply_correlation_filter"), timeout = 240000L)
        Sys.sleep(15)
        screensNormPage(driver, "lipidomics", "norm", "lipid-norm-3-done", filled = FALSE)
    })
})
