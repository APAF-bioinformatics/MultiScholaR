# With the background worker (as the installed app runs) the counts of every Quality control step must still be there
# after the later steps: read from the figures' own saved data. Synthetic data.
library(testthat)

wc_driver <- function(case_id) {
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
    shinytest2::AppDriver$new(app_dir = app, name = case_id, seed = 20260428L, timeout = 90000L, load_timeout = 180000L,
        width = 1366L, height = 768L, options = list(multischolar.test_mode = TRUE, shiny.testmode = TRUE))
}

# With the worker a step holds the buttons until it is confirmed: wait for the button before a press.
wc_patient <- function() {
    env <- environment(e2e_run_prot_dia_qc)
    old <- env$e2e_click_input_id
    env$e2e_click_input_id <- function(driver, id, ...) {
        Sys.sleep(2)
        try(driver$wait_for_js(sprintf(paste0("(function() { var e = document.getElementById('%s');",
            " var said = Array.from(document.querySelectorAll('.shiny-notification')).some(function(n) {",
            " return /^Applying /.test(n.innerText); }); var a = window.MultiScholaRPerf107AckState;",
            " return !!e && !e.disabled && !e.classList.contains('disabled') && !said && (!a || !a.received || a.sent); })()"),
            id), timeout = 120000L), silent = TRUE)
        old(driver, id, ...)
    }
}

# What the result card of every step of the route says, each read with its tab open.
wc_cards <- function(driver, route) {
    ns <- asNamespace("MultiScholaR")
    qc <- function(input) e2e_input_id("proteomics", "qc", input)
    vapply(ns$protQcRouteSteps(route), function(step) {
        peptide <- step$group == "peptide_qc"
        e2e_set_input_and_idle(driver, qc(ns$omicGuiProteomicsQc()$tabset_id[[route]]),
            if (peptide) "Peptide QC" else "Protein QC", timeout = 60000L)
        e2e_set_input_and_idle(driver, qc(paste0(step$group, "-", if (peptide) "peptide_filter_tabs" else
            "protein_filter_tabs")), step$title, timeout = 60000L)
        Sys.sleep(2)
        as.character(driver$get_js(sprintf("(function() { var e = document.getElementById('%s'); return e ? e.innerText.trim() : ''; })()",
            qc(paste0(step$key, "-card_head")))))
    }, character(1))
}

# A card that says a step is done holds its count; at least `least` steps are done.
wc_expect_cards <- function(cards, least, case_id) {
    message(paste0("WC ", case_id, " card ", names(cards), ": ", gsub("\n+", " / ", cards), collapse = "\n"))
    done <- grep(" done", cards, value = TRUE)
    expect_gte(length(done), least)
    for (card in names(done)) expect_match(done[[card]], " done: [0-9]", info = paste(case_id, card))
}

wc_case <- function(case_id, lane_id, run, route, least) {
    skipIfLoadedFromSource()
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[[lane_id]]
    root <- tempfile("wc-")
    dir.create(root)
    paths <- e2e_proteomics_project_paths(root, case_id)
    driver <- wc_driver(case_id)
    on.exit(e2e_stop_driver(driver), add = TRUE)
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
    run(driver)
    Sys.sleep(10)
    wc_expect_cards(wc_cards(driver, route), least, case_id)
    # the request folders are in ".workflow-export", a hidden directory
    files <- list.files(root, "^display[.]rds$", recursive = TRUE, full.names = TRUE, all.files = TRUE)
    files <- files[order(file.info(files)$mtime)]
    # other actions keep a display of their own there, with no counts
    counts <- Filter(Negate(is.null), lapply(files, \(file) readRDS(file)$progress))
    for (i in seq_along(counts)) {
        message("WC ", case_id, " publication ", i, ": ", paste(counts[[i]]@steps, collapse = " "), " | proteins ",
            paste(counts[[i]]@proteins, collapse = " "))
    }
    expect_gt(length(counts), 0L)
    counts[[length(counts)]]@steps
}

test_that("DIA with the worker: the last step still holds the counts of every step", {
    wc_patient()
    steps <- wc_case("ux-wc-dia", "prot_dia", function(driver) e2e_run_prot_dia_qc(driver, timeout = 180000L),
        route = "DIA", least = 6L)
    expect_true(all(c("4_precursor_rollup", "5_intensity_filtered", "9_protein_s4_created",
        "10_protein_accession_cleaned", "11_protein_intensity_filtered", "13_protein_replicate_filtered") %in% steps),
        info = paste(steps, collapse = " "))
})

for (wc_lane in c("prot_lfq", "prot_tmt")) local({
    lane <- wc_lane
    test_that(paste(lane, "with the worker: the last step still holds the counts of every step"), {
        wc_patient()
        steps <- wc_case(paste0("ux-wc-", sub("_", "-", lane)), lane,
            function(driver) e2e_run_prot_protein_qc(driver, timeout = 180000L),
            route = if (lane == "prot_lfq") "LFQ" else "TMT", least = 3L)
        expect_true(all(c("10_protein_accession_cleaned", "11_protein_intensity_filtered",
            "13_protein_replicate_filtered") %in% steps), info = paste(steps, collapse = " "))
    })
})
