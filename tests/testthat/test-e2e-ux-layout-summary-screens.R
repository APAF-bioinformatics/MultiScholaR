# Screenshots at 1366 x 768, both themes, of every state of the Summary and report page, for the owner to look at, and a
# check that the one filled button is on the screen without scrolling. Runs only when MULTISCHOLAR_SCREENS_DIR names a
# folder. Synthetic fixtures only.
library(testthat)

summaryScreensDir <- function() Sys.getenv("MULTISCHOLAR_SCREENS_DIR")

summaryShoot <- function(driver, name) {
    for (theme in c("light", "dark")) {
        driver$run_js(sprintf("document.body.classList.toggle('dark-mode', %s)", tolower(theme == "dark")))
        Sys.sleep(1)
        driver$get_screenshot(file.path(summaryScreensDir(), paste0(name, "-", theme, ".png")), selector = "viewport")
    }
    driver$run_js("document.body.classList.remove('dark-mode')")
}

summaryNote <- function(name, text) {
    line <- paste0("SCREENS ", name, ": ", paste(text, collapse = " "))
    message(line)
    cat(line, "\n", sep = "", file = file.path(summaryScreensDir(), "checks.txt"), append = TRUE)
}

# What the browser shows: the bar's words, every button with its place and whether it is filled, off, or shown.
summaryPage <- function(driver, omic, name) {
    Sys.sleep(3)
    driver$run_js("window.scrollTo(0, 0)")
    summaryShoot(driver, name)
    root <- e2e_input_id(omic, if (omic == "proteomics") "session_summary" else "summary", "")
    root <- sub("-$", "", root)
    seen <- driver$get_js(sprintf(paste0("(function() { var all = Array.from(document.querySelectorAll('.tab-pane.active ",
        ".btn')).filter(function(b) { return b.offsetParent !== null && (b.id || '').indexOf('%s') === 0; }); ",
        "return all.map(function(b) { var r = b.getBoundingClientRect(); var s = getComputedStyle(b); ",
        "return b.id.split('-').pop() + ' top=' + Math.round(r.top) + ' off=' + b.disabled + ' bg=' + s.backgroundColor; ",
        "}).join(' | '); })()"), root))
    bar <- driver$get_js(paste0("Array.from(document.querySelectorAll('.tab-pane.active .omic-bar')).filter(function(b) ",
        "{ return b.offsetParent !== null; }).map(function(b) { return b.innerText.replace(/\\s+/g, ' '); }).join(' || ')"))
    summaryNote(name, c("buttons:", seen))
    summaryNote(name, c("bar:", bar))
    driver$run_js("window.scrollTo(0, document.body.scrollHeight)")
    Sys.sleep(1)
    summaryShoot(driver, paste0(name, "-scrolled"))
    driver$run_js("window.scrollTo(0, 0)")
}

summaryWithLog <- function(driver, code) {
    done <- FALSE
    on.exit(if (!done) message(paste(utils::tail(utils::capture.output(print(driver$get_logs())), 150L), collapse = "\n")))
    force(code)
    done <- TRUE
}

summaryDriver <- function(case_id) {
    e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L,
        width = 1366L, height = 768L)
}

test_that("lipidomics: every state of the Summary and report page", {
    skip_if(!nzchar(summaryScreensDir()), "MULTISCHOLAR_SCREENS_DIR is not set")
    skip_if_no_e2e_browser()
    dir.create(summaryScreensDir(), showWarnings = FALSE, recursive = TRUE)
    case_id <- "ux-layout-summary-screens-lipid"
    lane <- read_e2e_manifest()[["lipid_canonical"]]
    root <- tempfile("screens-")
    dir.create(root)
    driver <- summaryDriver(case_id)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, summaryWithLog(driver, {
        omic <- "lipidomics"
        open <- function(name) {
            e2e_switch_workflow_tab(driver, omic, "summary", timeout = 120000L)
            summaryPage(driver, omic, name)
        }
        press <- function(action) {
            e2e_click_summary_action(driver, omic, action)
            e2e_wait_for_idle(driver, timeout = 240000L)
        }
        e2e_wait_for_selector(driver, "tile-lipidomics", timeout = 60000L)
        e2e_select_omics(driver, omic, timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "lipid-tab-import", timeout = 60000L)
        open("lipid-1-not-ready")

        e2e_switch_workflow_tab(driver, omic, "import", timeout = 120000L)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, omic)
        e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 120000L)
        e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
        e2e_run_lipid_qc_finalize(driver, timeout = 120000L)
        e2e_run_lipid_normalization_export(driver, timeout = 240000L)
        e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = 240000L)
        e2e_run_lipid_da(driver, timeout = 240000L)
        e2e_wait_for_step_status(driver, omic, "differential_analysis", "complete", timeout = 240000L)
        open("lipid-2-ready")

        e2e_set_input_and_idle(driver, e2e_input_id(omic, "summary", "experiment_label"), case_id, timeout = 60000L)
        e2e_seed_report_template(lane, e2e_project_base_dir(root, case_id))
        press("save_workflow_args")
        open("lipid-3-saved")
        press("copy_publication")
        open("lipid-4-copied")
        driver$run_js(sprintf("document.getElementById('%s').click()", e2e_input_id(omic, "summary", "generate_report")))
        Sys.sleep(0.5)
        summaryShoot(driver, "lipid-5-running")
        e2e_wait_for_selector(driver, "lipid-summary-download-report", timeout = 240000L)
        e2e_wait_for_idle(driver, timeout = 240000L)
        open("lipid-6-done")
        # the export button sits in a closed section: the journeys' click must still reach it
        press("export_session")
        e2e_wait_for_output_text(driver, e2e_input_id(omic, "summary", "export_state_status"), "Session state saved to",
            timeout = 120000L)
        summaryNote("export-click-while-closed", "Session state saved")
        driver$run_js("document.querySelectorAll('.tab-pane.active details').forEach(function(d) { d.open = true; })")
        summaryPage(driver, omic, "lipid-7-optional-open")

        e2e_run_lipid_da(driver, timeout = 240000L)
        e2e_wait_for_idle(driver, timeout = 240000L)
        Sys.sleep(10)
        open("lipid-8-after-new-analysis")
        # the three parts' words as the page shows them
        parts <- function() vapply(c(save = "part_save", copy = "part_copy", report = "part_report"), function(id) {
            as.character(driver$get_js(sprintf("(document.getElementById('%s') || {}).textContent || ''",
                e2e_input_id(omic, "summary", id))))
        }, character(1))
        # an identical repeat gives the same results, so everything made from them stands
        said <- parts()
        summaryNote("lipid-8-parts", gsub("[[:space:]]+", " ", said))
        for (part in names(said)) expect_match(said[[part]], "^[[:space:]]*Done", info = part)

        # a cutoff the fit uses alters the results, so the settings, the copy and the report are out of date
        e2e_switch_workflow_tab(driver, omic, "de", timeout = 240000L)
        e2e_set_input_and_idle(driver, e2e_input_id(omic, "da", "treat_lfc_cutoff"), 1, timeout = 120000L)
        e2e_click_da_run(driver, omic, timeout = 240000L)
        e2e_wait_for_idle(driver, timeout = 240000L)
        Sys.sleep(10)
        open("lipid-8b-after-other-settings")
        said <- parts()
        summaryNote("lipid-8b-parts", gsub("[[:space:]]+", " ", said))
        for (part in names(said)) expect_match(said[[part]], "Out of date", fixed = TRUE, info = part)

        results <- file.path(e2e_project_base_dir(root, case_id), "results_summary", omic)
        press("save_workflow_args")
        mode <- file.info(results)$mode
        Sys.chmod(results, "0500", use_umask = FALSE)
        press("copy_publication")
        open("lipid-9-copy-refused")
        Sys.chmod(results, mode, use_umask = FALSE)
    }))
})

# RNA to a differential run, then the Summary page; `ruv` is the RUV design chosen before normalisation, NULL for the
# page's default (no correction).
summaryTrxJourney <- function(case_id, ruv, page) {
    skip_if(!nzchar(summaryScreensDir()), "MULTISCHOLAR_SCREENS_DIR is not set")
    skip_if_no_e2e_browser()
    skipWithoutTrxDeclReference()
    dir.create(summaryScreensDir(), showWarnings = FALSE, recursive = TRUE)
    reference <- trxDeclReference("trx_edge_12")
    design <- utils::read.delim(file.path(reference$dir, "design_matrix.tab"), stringsAsFactors = FALSE)
    root <- tempfile("screens-")
    dir.create(root)
    timeout <- 300000L
    helpers <- new.env(parent = environment())
    for (e in parse(testthat::test_path("test-e2e-trx-journey.R"))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, helpers)
    }
    driver <- summaryDriver(case_id)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, summaryWithLog(driver, {
        omic <- "transcriptomics"
        e2e_wait_for_selector(driver, "tile-transcriptomics", timeout = 60000L)
        e2e_select_omics(driver, omic, timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        helpers$.e2e_trx_import(driver, file.path(reference$dir, "counts.tsv"), timeout)
        e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = timeout)
        helpers$.e2e_trx_design(driver, design, timeout)
        e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = timeout)
        helpers$.e2e_trx_qc(driver, timeout)
        e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = timeout)
        e2e_switch_workflow_tab(driver, omic, "norm", timeout = timeout)
        if (!is.null(ruv)) e2e_choose_ruv_design(driver, omic, ruv, timeout = timeout)
        e2e_click_testid(driver, "trx-norm-run", timeout = timeout)
        e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = timeout)
        e2e_switch_workflow_tab(driver, omic, "de", timeout = timeout)
        e2e_click_testid(driver, "trx-da-run", timeout = timeout)
        e2e_wait_for_step_status(driver, omic, "differential_analysis", "complete", timeout = timeout)
        e2e_switch_workflow_tab(driver, omic, "summary", timeout = timeout)
        page(driver, omic, timeout)
    }))
}

test_that("transcriptomics: without a correction there is no RUVIII export and the page says why", {
    summaryTrxJourney("ux-layout-summary-screens-trx-none", NULL, function(driver, omic, timeout) {
        summaryPage(driver, omic, "trx-0-no-correction")
        why <- as.character(driver$get_js(sprintf("(document.getElementById('%s') || {}).textContent || ''",
            e2e_input_id(omic, "summary", "export_not_needed_why"))))
        summaryNote("trx-0-no-correction", why)
        expect_true(nzchar(trimws(why)))
    })
})

test_that("transcriptomics: the RUVIII export comes first", {
    summaryTrxJourney("ux-layout-summary-screens-trx", "groups_all_features", function(driver, omic, timeout) {
        summaryPage(driver, omic, "trx-1-export-first")
        e2e_click_testid(driver, "trx-summary-ruviii-export", timeout = timeout)
        e2e_wait_for_output_text(driver, e2e_input_id(omic, "summary", "ruviii_status"),
            "Replicates used: groups of the design", timeout = timeout)
        summaryPage(driver, omic, "trx-2-exported")
    })
})
