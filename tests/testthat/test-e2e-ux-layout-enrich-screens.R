# Screenshots at 1366 x 768, both themes, of the states of the Enrichment page, for the owner to look at, and checks at
# that size. Runs only when MULTISCHOLAR_SCREENS_DIR names a folder. Synthetic fixtures only.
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

screensLog <- function(driver, code) {
    done <- FALSE
    on.exit(if (!done) message(paste(utils::tail(utils::capture.output(print(driver$get_logs())), 150L), collapse = "\n")))
    force(code)
    done <- TRUE
}

# The page from its top: picture first, then the Run button on screen, and what the next line and the bar say.
screensEnrich <- function(driver, name) {
    e2e_switch_workflow_tab(driver, "proteomics", "enrichment_analysis", timeout = 120000L)
    Sys.sleep(3)
    driver$run_js("window.scrollTo(0, 0)")
    screensShoot(driver, name)
    run <- e2e_input_id("proteomics", "enrich", "run_enrichment_analysis")
    place <- driver$get_js(sprintf(paste0("(function() { var r = document.getElementById('%s').getBoundingClientRect(); ",
        "return [r.top, r.bottom, r.height, window.innerHeight].map(Math.round).join(' '); })()"), run))
    v <- as.numeric(strsplit(as.character(place), " ")[[1L]])
    words <- driver$get_js(paste0("Array.from(document.querySelectorAll('.omic-next, .omic-bar, .omic-card'))",
        ".filter(function(e) { return e.offsetParent !== null; }).map(function(e) { return e.innerText; }).join(' || ')"))
    screensNote(name, c("button:", place, "|", gsub("[[:space:]]+", " ", words)))
    expect_true(v[3L] > 0 && v[1L] >= 0 && v[2L] <= v[4L], info = paste(name, place))
    driver$run_js("window.scrollTo(0, 500)")
    Sys.sleep(1)
    screensShoot(driver, paste0(name, "-scrolled"))
    driver$run_js("window.scrollTo(0, 0)")
}

test_that("proteomics: the states of the Enrichment page", {
    skip_if(!nzchar(screensDir()), "MULTISCHOLAR_SCREENS_DIR is not set")
    skip_if_no_e2e_browser()
    dir.create(screensDir(), showWarnings = FALSE, recursive = TRUE)
    case_id <- "ux-layout-enrich-screens"
    lane <- read_e2e_manifest()[["prot_dia"]]
    root <- tempfile("screens-")
    dir.create(root)
    paths <- e2e_proteomics_project_paths(root, case_id)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L,
        width = 1366L, height = 768L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    enrich <- function(id) e2e_input_id("proteomics", "enrich", id)
    set <- function(id, value) e2e_set_input_and_idle(driver, enrich(id), value, timeout = 120000L)
    seen <- 0L
    run <- function() {
        e2e_click_input_id(driver, enrich("run_enrichment_analysis"), timeout = 120000L)
        Sys.sleep(20)
        # what the app process said of the lists of this run, and the status text
        logs <- utils::capture.output(print(driver$get_logs()))
        fresh <- if (length(logs) > seen) logs[(seen + 1L):length(logs)] else logs
        seen <<- length(logs)
        screensNote("run-lists", grep("log2FC|About to analyze|[Nn]o .*list|ERROR", fresh, value = TRUE))
        screensNote("run-status", driver$get_js(sprintf("document.getElementById('%s').textContent",
            enrich("enrichment_status"))))
    }
    e2e_with_failure_artifacts(driver, case_id, screensLog(driver, {
        e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
        e2e_select_omics(driver, "proteomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
        guiEntryInstallUniprotCache(paths)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
        e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
        screensEnrich(driver, "enrich-1-not-ready")
        e2e_run_prot_dia_qc(driver, timeout = 180000L)
        e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
        e2e_run_prot_dia_normalization_export(driver, timeout = 900000L)
        e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 900000L)
        e2e_run_prot_da(driver, timeout = 240000L)
        e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 240000L)
        set("organism_taxid", "")
        screensEnrich(driver, "enrich-2-no-organism")
        set("organism_taxid", "9606")
        screensEnrich(driver, "enrich-3-ready")
        run()
        e2e_wait_for_step_status(driver, "proteomics", "enrichment_analysis", "complete", timeout = 240000L)
        screensEnrich(driver, "enrich-4-done")
        set("up_cutoff", 1000)
        set("down_cutoff", 1000)
        run()
        screensEnrich(driver, "enrich-5-nothing-tested")
        set("up_cutoff", 0)
        set("down_cutoff", 0)
        set("organism_taxid", "999999")
        run()
        screensEnrich(driver, "enrich-6-other-organism")
        e2e_switch_workflow_tab(driver, "proteomics", "differential_expression", timeout = 120000L)
        e2e_click_da_run(driver, "proteomics")
        Sys.sleep(60)
        screensEnrich(driver, "enrich-7-out-of-date")
        driver$run_js("document.querySelector('[data-testid=omic-enrich-to-summary]').click()")
        Sys.sleep(3)
        shown <- driver$get_js(paste0("Array.from(document.querySelectorAll('ul.nav li.active > a'))",
            ".map(function(a) { return a.getAttribute('data-value'); }).join(' ')"))
        screensNote("to-summary", shown)
        expect_match(shown, "session_summary", fixed = TRUE)
    }))
})
