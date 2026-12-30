# Screenshots at 1366 x 768, both themes, of every state of the Import page, and whether the button is on the screen.
# Runs only when MULTISCHOLAR_SCREENS_DIR names a folder. Synthetic fixtures only.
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


# The picture is taken first, so that a failed check still leaves one.
screensImport <- function(driver, omic, id, name) {
    Sys.sleep(3)
    driver$run_js("window.scrollTo(0, 0)")
    screensShoot(driver, name)
    place <- driver$get_js(sprintf(paste0("(function() { var e = document.getElementById('%s'); if (!e) return 'absent'; ",
        "var r = e.getBoundingClientRect(); return [r.top, r.bottom, r.height, window.innerHeight].map(Math.round)",
        ".join(' '); })()"), id))
    screensNote(name, c("button top bottom height window:", place))
    v <- suppressWarnings(as.numeric(strsplit(as.character(place), " ")[[1L]]))
    expect_true(length(v) == 4L && !anyNA(v) && v[3L] > 0 && v[1L] >= 0 && v[2L] <= v[4L], info = paste(name, place))
    driver$run_js("window.scrollTo(0, document.body.scrollHeight)")
    Sys.sleep(1)
    screensShoot(driver, paste0(name, "-scrolled"))
    driver$run_js("window.scrollTo(0, 0)")
}

screensDriver <- function(case_id) {
    e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L,
        width = 1366L, height = 768L)
}

for (screensLane in list(list(lane = "prot_dia", omic = "proteomics", tile = "prot-tab-setup", step = "setup_import"),
    list(lane = "lipid_canonical", omic = "lipidomics", tile = "lipid-tab-import", step = "setup_import"))) {
    local({
        spec <- screensLane
        test_that(paste(spec$omic, "states of the Import page"), {
            skip_if(!nzchar(screensDir()), "MULTISCHOLAR_SCREENS_DIR is not set")
            skip_if_no_e2e_browser()
            dir.create(screensDir(), showWarnings = FALSE, recursive = TRUE)
            case_id <- paste0("ux-layout-screens-import-", spec$omic)
            lane <- read_e2e_manifest()[[spec$lane]]
            root <- tempfile("screens-")
            dir.create(root)
            driver <- screensDriver(case_id)
            on.exit(e2e_stop_driver(driver), add = TRUE)
            e2e_with_failure_artifacts(driver, case_id, {
                e2e_wait_for_selector(driver, paste0("tile-", spec$omic), timeout = 60000L)
                e2e_select_omics(driver, spec$omic, timeout = 60000L)
                e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
                e2e_wait_for_selector(driver, spec$tile, timeout = 60000L)
                if (spec$omic == "proteomics") guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
                button <- e2e_input_id(spec$omic, "import",
                    if (spec$omic == "proteomics") "process_data" else "process_import")
                prefix <- if (spec$omic == "proteomics") "prot" else "lipid"
                screensImport(driver, spec$omic, button, paste0(prefix, "-import-1-not-ready"))
                e2e_upload_lane_inputs(driver, lane)
                screensImport(driver, spec$omic, button, paste0(prefix, "-import-2-ready"))
                e2e_click_process_import(driver, spec$omic)
                e2e_wait_for_step_status(driver, spec$omic, "setup_import", "complete", timeout = 180000L)
                Sys.sleep(5)
                screensImport(driver, spec$omic, button, paste0(prefix, "-import-3-done"))
                e2e_set_input_and_idle(driver, e2e_input_id(spec$omic, "import", "sanitize_names"), FALSE,
                    timeout = 60000L)
                screensImport(driver, spec$omic, button, paste0(prefix, "-import-4-out-of-date"))
            })
        })
    })
}
