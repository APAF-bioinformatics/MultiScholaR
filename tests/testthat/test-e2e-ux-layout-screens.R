# Screenshots at 1366 x 768, both themes, of every state of the Differential abundance page, for the owner to look at,
# and two checks at that size. Runs only when MULTISCHOLAR_SCREENS_DIR names a folder. Synthetic fixtures only.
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

# One line about the page as the browser has it, for the run's console and the folder.
screensNote <- function(name, text) {
    line <- paste0("SCREENS ", name, ": ", paste(text, collapse = " "))
    message(line)
    cat(line, "\n", sep = "", file = file.path(screensDir(), "checks.txt"), append = TRUE)
}

# The page from its top: the filled button is on the screen without scrolling, and the bar stays in view after it.
# The screenshots are taken first, so that a failed check still leaves a picture of what failed.
screensDaPage <- function(driver, omic, tab, name) {
    e2e_switch_workflow_tab(driver, omic, tab, timeout = 120000L)
    Sys.sleep(3)
    driver$run_js("window.scrollTo(0, 0)")
    run <- e2e_input_id(omic, "da", "run_da_analysis")
    place <- function() driver$get_js(sprintf(paste0("(function() { var e = document.getElementById('%s'); ",
        "if (!e) { return 'absent; present: ' + Array.from(document.querySelectorAll('[id$=run_da_analysis]')).map(",
        "function(x) { return x.id; }).join(','); } var r = e.getBoundingClientRect(); ",
        "return [r.top, r.bottom, r.height, window.innerHeight].map(Math.round).join(' '); })()"), run))
    inView <- function(text) {
        v <- suppressWarnings(as.numeric(strsplit(as.character(text), " ")[[1L]]))
        length(v) == 4L && !anyNA(v) && v[3L] > 0 && v[1L] >= 0 && v[2L] <= v[4L]
    }
    screensShoot(driver, name)
    top <- place()
    screensNote(name, c("button top bottom height window:", top))
    expect_true(inView(top), info = paste(name, top))
    driver$run_js("window.scrollTo(0, document.body.scrollHeight)")
    Sys.sleep(1)
    screensShoot(driver, paste0(name, "-scrolled"))
    scrolled <- place()
    screensNote(paste0(name, "-scrolled"), c("button top bottom height window:", scrolled))
    expect_true(inView(scrolled), info = paste(name, "scrolled", scrolled))
    driver$run_js("window.scrollTo(0, 0)")
}

# After a run the figures and the table are on the page: the tabset is shown and holds something drawn.
screensResults <- function(driver, omic, name) {
    tabs <- e2e_input_id(omic, "da", "da_result_tabs")
    found <- driver$get_js(sprintf(paste0("(function() { var e = document.getElementById('%s'); ",
        "if (!e) { return 'absent'; } if (!e.offsetParent) { return 'hidden'; } ",
        "return 'shown ' + e.querySelectorAll('img, table, svg, canvas, iframe').length; })()"), tabs))
    screensNote(paste(name, "results"), found)
    expect_match(as.character(found), "^shown [1-9]", info = name)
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

test_that("proteomics: every state of the Differential abundance page", {
    skip_if(!nzchar(screensDir()), "MULTISCHOLAR_SCREENS_DIR is not set")
    skip_if_no_e2e_browser()
    dir.create(screensDir(), showWarnings = FALSE, recursive = TRUE)
    case_id <- "ux-layout-screens-prot"
    lane <- read_e2e_manifest()[["prot_dia"]]
    root <- tempfile("screens-")
    dir.create(root)
    driver <- screensDriver(case_id)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, screensWithLog(driver, {
        e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
        e2e_select_omics(driver, "proteomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
        guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
        screensDaPage(driver, "proteomics", "differential_expression", "prot-1-opened-before-any-data")

        e2e_switch_workflow_tab(driver, "proteomics", "setup_import", timeout = 120000L)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
        e2e_run_prot_dia_qc(driver, timeout = 180000L)
        e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
        screensDaPage(driver, "proteomics", "differential_expression", "prot-2-not-ready-before-normalisation")

        e2e_run_prot_dia_normalization_export(driver, timeout = 240000L)
        e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 240000L)
        screensDaPage(driver, "proteomics", "differential_expression", "prot-3-ready")

        run <- e2e_input_id("proteomics", "da", "run_da_analysis")
        formula <- e2e_input_id("proteomics", "da", "formula_string")
        e2e_set_input_and_idle(driver, formula, "~ 0 + not_a_column", timeout = 60000L)
        e2e_click_input_id(driver, run, timeout = 60000L)
        Sys.sleep(10)
        screensDaPage(driver, "proteomics", "differential_expression", "prot-4-refused")

        e2e_set_input_and_idle(driver, formula, "~ 0 + group", timeout = 60000L)
        driver$run_js(sprintf("document.getElementById('%s').click()", run))
        Sys.sleep(0.5)
        screensShoot(driver, "prot-5-running")
        e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 240000L)
        Sys.sleep(15)
        screensDaPage(driver, "proteomics", "differential_expression", "prot-6-done")
        screensResults(driver, "proteomics", "prot-6-done")
    }))
})

test_that("lipidomics: ready and done", {
    skip_if(!nzchar(screensDir()), "MULTISCHOLAR_SCREENS_DIR is not set")
    skip_if_no_e2e_browser()
    dir.create(screensDir(), showWarnings = FALSE, recursive = TRUE)
    case_id <- "ux-layout-screens-lipid"
    lane <- read_e2e_manifest()[["lipid_canonical"]]
    root <- tempfile("screens-")
    dir.create(root)
    driver <- screensDriver(case_id)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, screensWithLog(driver, {
        e2e_wait_for_selector(driver, "tile-lipidomics", timeout = 60000L)
        e2e_select_omics(driver, "lipidomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "lipid-tab-import", timeout = 60000L)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "lipidomics")
        e2e_wait_for_step_status(driver, "lipidomics", "setup_import", "complete", timeout = 120000L)
        e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
        e2e_run_lipid_qc_finalize(driver, timeout = 120000L)
        e2e_run_lipid_normalization_export(driver, timeout = 240000L)
        e2e_wait_for_step_status(driver, "lipidomics", "normalization", "complete", timeout = 240000L)
        screensDaPage(driver, "lipidomics", "de", "lipid-1-ready")
        e2e_run_lipid_da(driver, timeout = 240000L)
        e2e_wait_for_step_status(driver, "lipidomics", "differential_analysis", "complete", timeout = 240000L)
        Sys.sleep(15)
        screensDaPage(driver, "lipidomics", "de", "lipid-2-done")
        screensResults(driver, "lipidomics", "lipid-2-done")
    }))
})
