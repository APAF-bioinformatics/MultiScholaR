# Screenshots at 1366 x 768, both themes, of the states of the proteomics Quality control page, for the owner to look at,
# and a check that the open step's Apply button is on the screen. Runs only when MULTISCHOLAR_SCREENS_DIR names a folder.
# Synthetic fixtures only.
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

# The open step from its top: its button is on the screen without scrolling, and the bar stays in view after it.
screensQcPage <- function(driver, button, name) {
    Sys.sleep(2)
    driver$run_js("window.scrollTo(0, 0)")
    id <- e2e_input_id("proteomics", "qc", button)
    place <- function() driver$get_js(sprintf(paste0("(function() { var e = document.getElementById('%s'); ",
        "if (!e) { return 'absent'; } var r = e.getBoundingClientRect(); ",
        "return [r.top, r.bottom, r.height, window.innerHeight].map(Math.round).join(' '); })()"), id))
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
    expect_true(inView(place()), info = paste(name, "scrolled", place()))
    driver$run_js("window.scrollTo(0, 0)")
}

# Open a step's tab.
screensQcTab <- function(driver, group, tab, tabset = "qc_tabs_lfq") {
    qc <- function(input) e2e_input_id("proteomics", "qc", input)
    e2e_set_input_and_idle(driver, qc(tabset), if (group == "peptide_qc") "Peptide QC" else "Protein QC", timeout = 60000L)
    e2e_set_input_and_idle(driver, qc(paste0(group, "-", if (group == "peptide_qc") "peptide_filter_tabs" else
        "protein_filter_tabs")), tab, timeout = 60000L)
}

screensQcRun <- function(driver, button, state) {
    e2e_click_input_id(driver, e2e_input_id("proteomics", "qc", button), timeout = 180000L)
    e2e_wait_for_r6_state(driver, "proteomics", state, timeout = 180000L)
    Sys.sleep(8)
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

# The outputs on the open step that are drawn with a busy circle, with the step's folds open.
screensCircles <- function(driver, name) {
    driver$run_js("$('.omic-substeps .tab-pane.active details').prop('open', true).trigger('shown.bs.collapse')")
    Sys.sleep(4)
    found <- driver$get_js(paste0("Array.from(document.querySelectorAll('.omic-substeps .tab-pane.active .recalculating'))",
        ".filter(function(e) { return e.offsetParent !== null && getComputedStyle(e, '::after').content !== 'none' && ",
        "getComputedStyle(e, '::after').display !== 'none'; }).map(function(e) { return e.id; }).join(' ')"))
    screensNote(name, c("busy circles:", found))
    expect_identical(as.character(found), "", info = name)
    driver$run_js("$('.omic-substeps .tab-pane.active details').prop('open', false)")
}

# The counts of an intensity filter are there on the first opening of its tab.
screensCounts <- function(driver, key, name) {
    driver$run_js("$('.omic-substeps .tab-pane.active details.omic-fold').prop('open', true).trigger('shown.bs.collapse')")
    Sys.sleep(4)
    for (output in c("calculated_groupwise_percent", "calculated_max_groups_percent")) {
        text <- driver$get_js(sprintf("(document.getElementById('%s') || {}).textContent || ''",
            e2e_input_id("proteomics", "qc", paste0(key, "-", output))))
        screensNote(name, c(output, ":", text))
        expect_true(nzchar(text), info = paste(name, output))
    }
    screensShoot(driver, paste0(name, "-counts"))
    driver$run_js("$('.omic-substeps .tab-pane.active details.omic-fold').prop('open', false)")
}

# Project, import and design of one lane; `before` is called while nothing is imported.
screensQcStart <- function(driver, case_id, lane, before = function() NULL, route = NULL) {
    root <- tempfile("screens-")
    dir.create(root)
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
    before()
    e2e_switch_workflow_tab(driver, "proteomics", "setup_import", timeout = 120000L)
    e2e_upload_lane_inputs(driver, lane)
    if (!is.null(route)) e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "import", "dia_route"), route,
        timeout = 60000L)
    e2e_click_process_import(driver, "proteomics")
    # On slow runners the press sometimes starts nothing: after a minute it is noted and pressed once more.
    for (wait in seq_len(30L)) {
        if (identical(e2e_digest_step_status(e2e_state_digest(driver), "proteomics", "setup_import"), "complete")) break
        Sys.sleep(2)
    }
    if (wait == 30L) {
        screensNote(case_id, "the Process press started nothing in a minute; pressed again")
        e2e_click_process_import(driver, "proteomics")
    }
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
    e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
    e2e_switch_workflow_tab(driver, "proteomics", "quality_control", timeout = 120000L)
    e2e_wait_for_selector(driver, "prot-tab-qc", timeout = 60000L)
}

# The app with its background worker, on the installed package: what the desktop app runs.
screensWorkerDriver <- function(case_id) {
    project <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
    app <- local({
        app_project_dir <- project
        function() {
            setwd(app_project_dir)
            options(multischolar.test_mode = TRUE, multischolar.workflow_launcher = "process")
            library(MultiScholaR)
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

# What the bar of the open step shows: its own words, or the browser's while the app cannot redraw.
screensBar <- function(driver) {
    as.character(driver$get_js(paste0("(function() { var e = Array.from(document.querySelectorAll(",
        "'.omic-substeps .omic-bar [id$=bar_status]')).filter(function(x) { return x.closest('.omic-bar').offsetParent ",
        "!== null; })[0]; if (!e) { return 'absent'; } var b = getComputedStyle(e, '::before').content; ",
        "return (b && b !== 'none' ? b + ' ' : '') + e.innerText; })()")))
}

# Press the IQ rollup while Imputation is not applied: the refusal stands in the bar.
screensQcRefused <- function(driver, name) {
    id <- e2e_input_id("proteomics", "qc", "protein_qc-rollup-apply_iq_rollup")
    # with the worker the step before holds the app until the page has confirmed it, and the button is off till then
    driver$wait_for_js(sprintf("!document.getElementById('%s').disabled", id), timeout = 120000L)
    driver$run_js(sprintf("document.getElementById('%s').click()", id))
    bar <- ""
    for (wait in seq_len(60L)) {
        Sys.sleep(1)
        bar <- screensBar(driver)
        if (grepl("Imputation step has not been applied", bar, fixed = TRUE)) break
    }
    screensNote(name, c("bar:", bar))
    screensNote(name, c("notices:", as.character(driver$get_js(paste0("Array.from(document.querySelectorAll(",
        "'.shiny-notification')).map(function(e) { return e.innerText; }).join(' | ')")))))
    screensNote(name, c("log:", utils::tail(grep("ERROR|WARN|refus|rollup", utils::capture.output(print(driver$get_logs())),
        value = TRUE), 25L)))
    screensShoot(driver, paste0(name, "-as-found"))
    expect_match(bar, "Imputation step has not been applied", fixed = TRUE, info = name)
    screensQcPage(driver, "protein_qc-rollup-apply_iq_rollup", name)
}

# Press a step's button and picture the page while it runs.
screensQcRunning <- function(driver, button, state, name) {
    driver$run_js(sprintf("document.getElementById('%s').click()", e2e_input_id("proteomics", "qc", button)))
    Sys.sleep(1.5)
    bar <- screensBar(driver)
    screensShoot(driver, name)
    screensNote(name, c("bar:", bar))
    expect_match(bar, "Running", fixed = TRUE, info = name)
    e2e_wait_for_r6_state(driver, "proteomics", state, timeout = 180000L)
    Sys.sleep(8)
}

# The first run of a step with another place opened at once (`away` leaves it): the browser still confirms it.
# A button on a closed tab is drawn anew only when its tab is opened, so `back` opens the place whose button (`free`)
# is then looked at.
screensQcLeft <- function(driver, button, state, away, name, free, back = function() NULL) {
    ack <- "window.MultiScholaRPerf107AckState"
    seen <- driver$get_js(sprintf("(%s || {received: 0}).received", ack))
    id <- e2e_input_id("proteomics", "qc", button)
    driver$wait_for_js(sprintf("!document.getElementById('%s').disabled", id), timeout = 120000L)
    driver$run_js(sprintf("document.getElementById('%s').click()", id))
    away()
    screensShoot(driver, paste0(name, "-away"))
    e2e_wait_for_r6_state(driver, "proteomics", state, timeout = 180000L)
    driver$wait_for_js(sprintf("%s.received > %d && %s.sent === true", ack, as.integer(seen), ack), timeout = 10000L)
    back()
    driver$wait_for_js(sprintf("!document.getElementById('%s').disabled", e2e_input_id("proteomics", "qc", free)),
        timeout = 10000L)
    log <- utils::capture.output(print(driver$get_logs()))
    expect_false(any(grepl("did not confirm", log, fixed = TRUE)), info = name)
    screensNote(name, "confirmed although left at once")
}

screensQcCase <- function(case_id, code, open = screensDriver) {
    skip_if(!nzchar(screensDir()), "MULTISCHOLAR_SCREENS_DIR is not set")
    skip_if_no_e2e_browser()
    dir.create(screensDir(), showWarnings = FALSE, recursive = TRUE)
    driver <- open(case_id)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, screensWithLog(driver, code(driver)))
}

protQcDiaTabs <- c(lapply(c("Q-Value Filter", "Intensity Filter", "Protein Evidence", "Precursor Rollup", "Sample Quality",
    "Replicate Filter", "Imputation"), \(tab) c("peptide_qc", tab)), lapply(c("IQ Protein Rollup", "Accession Cleanup",
    "Protein Intensity Filter", "Duplicate Removal", "Protein Replicate Filter"), \(tab) c("protein_qc", tab)))

test_that("DIA: the states of the Quality control page", {
    screensQcCase("ux-layout-qc-dia", function(driver) {
        set <- function(input, value) e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "qc", input), value,
            timeout = 60000L)
        screensQcStart(driver, "ux-layout-qc-dia", read_e2e_manifest()[["prot_dia"]], before = function() {
            e2e_switch_workflow_tab(driver, "proteomics", "quality_control", timeout = 120000L)
            Sys.sleep(3)
            screensShoot(driver, "dia-01-not-ready")
        })
        # before any step: the lists hold the design's columns, and a chosen column can be given back for "None"
        screensQcTab(driver, "peptide_qc", "Imputation")
        exclusion <- e2e_input_id("proteomics", "qc", "peptide_qc-imputation-exclusion_column")
        driver$wait_for_js(sprintf("document.getElementById('%s').options.length > 1", exclusion), timeout = 30000L)
        offered <- unlist(driver$get_js(sprintf(
            "Array.from(document.getElementById('%s').options).map(function(o) { return o.text; })", exclusion)))
        screensNote("dia-lists", c("exclusion column offers:", offered))
        expect_true(all(c("None", "group") %in% offered), info = paste(offered, collapse = " "))
        for (value in c("group", "")) {
            set("peptide_qc-imputation-exclusion_column", value)
            Sys.sleep(2)
            expect_identical(as.character(driver$get_js(sprintf("document.getElementById('%s').value", exclusion))), value)
        }
        screensShoot(driver, "dia-lists-before-first-step")
        screensQcTab(driver, "peptide_qc", "Q-Value Filter")
        screensQcPage(driver, "peptide_qc-qvalue_filter-apply_qvalue_filter", "dia-02-ready")
        # before the first run the figure takes no room on the card
        expect_identical(as.numeric(driver$get_js(sprintf("document.getElementById('%s').offsetHeight",
            e2e_input_id("proteomics", "qc", "peptide_qc-qvalue_filter-figure")))), 0)
        for (step in protQcDiaTabs) {
            screensQcTab(driver, step[[1L]], step[[2L]])
            if (step[[2L]] == "Intensity Filter") screensCounts(driver, "peptide_qc-intensity_filter", "dia-counts-peptide")
            if (step[[2L]] == "Protein Intensity Filter") {
                screensCounts(driver, "protein_qc-intensity_filter", "dia-counts-protein")
            }
            screensCircles(driver, paste("dia-circles", step[[2L]]))
        }
        screensQcTab(driver, "protein_qc", "Duplicate Removal")
        screensQcPage(driver, "protein_qc-duplicate_removal-apply_duplicate_removal", "dia-03-needs-protein-table")
        screensQcTab(driver, "peptide_qc", "Q-Value Filter")
        screensQcRun(driver, "peptide_qc-qvalue_filter-apply_qvalue_filter", "qvalue_filtered")
        screensQcPage(driver, "peptide_qc-qvalue_filter-apply_qvalue_filter", "dia-04-done")
        e2e_click_input_id(driver, e2e_input_id("proteomics", "qc", "peptide_qc-qvalue_filter-revert_qvalue"),
            timeout = 120000L)
        # Undo asks first
        screensShoot(driver, "dia-05a-undo-asks")
        e2e_click_input_id(driver, e2e_input_id("proteomics", "qc", "peptide_qc-qvalue_filter-revert_qvalue_confirm"),
            timeout = 120000L)
        Sys.sleep(8)
        screensQcPage(driver, "peptide_qc-qvalue_filter-apply_qvalue_filter", "dia-05-undone")
        screensQcRun(driver, "peptide_qc-qvalue_filter-apply_qvalue_filter", "qvalue_filtered")
        screensQcTab(driver, "peptide_qc", "Precursor Rollup")
        screensQcRun(driver, "peptide_qc-rollup-apply_rollup", "precursor_rollup")
        screensQcTab(driver, "peptide_qc", "Intensity Filter")
        set("peptide_qc-intensity_filter-min_reps_per_group", 1)
        set("peptide_qc-intensity_filter-min_groups", 1)
        screensQcPage(driver, "peptide_qc-intensity_filter-apply_intensity_filter", "dia-06-intensity-ready")
        screensQcRunning(driver, "peptide_qc-intensity_filter-apply_intensity_filter", "intensity_filtered",
            "dia-07-running")
        screensQcPage(driver, "peptide_qc-intensity_filter-apply_intensity_filter", "dia-08-intensity-done")
        screensQcTab(driver, "peptide_qc", "Sample Quality")
        set("peptide_qc-sample_filter-min_peptides_per_sample", 1)
        screensQcPage(driver, "peptide_qc-sample_filter-apply_sample_filter", "dia-09-sample-ready")
        screensQcTab(driver, "protein_qc", "IQ Protein Rollup")
        screensQcPage(driver, "protein_qc-rollup-apply_iq_rollup", "dia-09b-rollup-needs-imputation")
        screensQcRefused(driver, "dia-09c-rollup-refused")
        screensQcTab(driver, "peptide_qc", "Imputation")
        set("peptide_qc-imputation-proportion_missing_values", 1)
        screensQcRun(driver, "peptide_qc-imputation-apply_imputation", "imputed")
        screensQcTab(driver, "protein_qc", "IQ Protein Rollup")
        screensQcRun(driver, "protein_qc-rollup-apply_iq_rollup", "protein_s4_created")
        screensQcTab(driver, "protein_qc", "Protein Intensity Filter")
        screensQcPage(driver, "protein_qc-intensity_filter-apply_protein_intensity_filter", "dia-10-protein-intensity")
        screensQcTab(driver, "protein_qc", "Protein Replicate Filter")
        e2e_trigger_action_input_id(driver,
            e2e_input_id("proteomics", "qc", "protein_qc-replicate_filter-apply_protein_replicate_filter"),
            timeout = 180000L)
        e2e_wait_for_r6_state(driver, "proteomics", "protein_replicate_filtered", timeout = 180000L)
        Sys.sleep(8)
        screensQcPage(driver, "protein_qc-replicate_filter-apply_protein_replicate_filter", "dia-11-last-step")
    })
})

test_that("limpa: ready and done", {
    screensQcCase("ux-layout-qc-limpa", function(driver) {
        screensQcStart(driver, "ux-layout-qc-limpa", read_e2e_manifest()[["prot_dia_limpa"]], route = "DIA_LIMPA")
        screensQcTab(driver, "peptide_qc", "Q-Value Filter")
        screensQcPage(driver, "peptide_qc-qvalue_filter-apply_qvalue_filter", "limpa-01-ready")
        screensQcRun(driver, "peptide_qc-qvalue_filter-apply_qvalue_filter", "qvalue_filtered")
        screensQcPage(driver, "peptide_qc-qvalue_filter-apply_qvalue_filter", "limpa-02-done")
        screensQcTab(driver, "protein_qc", "DPC Quantification")
        screensQcPage(driver, "protein_qc-dpc_quant-apply_dpc_quant", "limpa-03-dpc")
    })
})

test_that("TMT: ready and done", {
    screensQcCase("ux-layout-qc-tmt", function(driver) {
        screensQcStart(driver, "ux-layout-qc-tmt", read_e2e_manifest()[["prot_tmt"]])
        screensQcTab(driver, "protein_qc", "Accession Cleanup", tabset = "qc_tabs_tmt")
        screensQcPage(driver, "protein_qc-cleanup-apply_accession_cleanup", "tmt-01-ready")
        screensQcRun(driver, "protein_qc-cleanup-apply_accession_cleanup", "protein_accession_cleaned")
        screensQcPage(driver, "protein_qc-cleanup-apply_accession_cleanup", "tmt-02-done")
    })
})

test_that("DIA with the background worker: running and refused", {
    screensQcCase("ux-layout-qc-worker", function(driver) {
        screensQcStart(driver, "ux-layout-qc-worker", read_e2e_manifest()[["prot_dia"]])
        screensQcTab(driver, "peptide_qc", "Q-Value Filter")
        screensQcLeft(driver, "peptide_qc-qvalue_filter-apply_qvalue_filter", "qvalue_filtered",
            function() screensQcTab(driver, "peptide_qc", "Protein Evidence"), "worker-01-qvalue",
            "peptide_qc-protein_peptide_filter-apply_protein_peptide_filter")
        screensQcTab(driver, "protein_qc", "IQ Protein Rollup")
        screensQcRefused(driver, "worker-02-rollup-refused")
        screensQcTab(driver, "peptide_qc", "Precursor Rollup")
        screensQcLeft(driver, "peptide_qc-rollup-apply_rollup", "precursor_rollup",
            function() e2e_switch_workflow_tab(driver, "proteomics", "design_matrix", timeout = 120000L),
            "worker-03-rollup", "peptide_qc-rollup-apply_rollup",
            back = function() e2e_switch_workflow_tab(driver, "proteomics", "quality_control", timeout = 120000L))
        screensQcTab(driver, "peptide_qc", "Imputation")
        screensQcRunning(driver, "peptide_qc-imputation-apply_imputation", "imputed", "worker-04-running")
        screensQcTab(driver, "protein_qc", "IQ Protein Rollup")
        screensQcLeft(driver, "protein_qc-rollup-apply_iq_rollup", "protein_s4_created",
            function() screensQcTab(driver, "protein_qc", "Accession Cleanup"), "worker-05-protein",
            "protein_qc-cleanup-apply_accession_cleanup")
        screensQcTab(driver, "protein_qc", "IQ Protein Rollup")
        screensQcPage(driver, "protein_qc-rollup-apply_iq_rollup", "worker-06-protein-done")
    }, open = screensWorkerDriver)
})
