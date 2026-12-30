# Every Quality control step with the background worker (as the installed app runs): the step is over only once the
# browser has confirmed what it shows. After each step the button is free within 15 seconds and no confirmation is
# missed, also when a step removes nothing and its figure does not change.
library(testthat)

qcw_driver <- function(case_id) {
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

# Press a step's button, wait for its state, then measure how long until the button is free. What the browser is still
# waiting for, and why the button is off, is printed.
qcw_press <- function(driver, case_id, button, state) {
    id <- e2e_input_id("proteomics", "qc", button)
    ack <- "window.MultiScholaRPerf107AckState"
    free <- sprintf(paste0("(function() { var b = document.getElementById('%s'); var said = Array.from(",
        "document.querySelectorAll('.shiny-notification')).some(function(n) { return /^Applying /.test(n.innerText); });",
        " var a = %s; return !b.disabled && !b.classList.contains('disabled') && !said && (!a || !a.received || a.sent);",
        " })()"), id, ack)
    e2e_wait_for_input_id(driver, id, timeout = 120000L)
    driver$wait_for_js(sprintf("!document.getElementById('%s').disabled", id), timeout = 120000L)
    # every change of: confirmations asked and answered, the button, its reason; in seconds since the press
    driver$run_js(sprintf(paste0("window.__qcw = []; clearInterval(window.__qcwTimer); var t0 = Date.now(), last = '';",
        "window.__qcwTimer = setInterval(function() { var a = %s || {}, b = document.getElementById('%s'),",
        "w = document.getElementById('%s_why'); var v = [a.received, a.sent, b && b.disabled, w && w.textContent].join(' ; ');",
        "if (v !== last) { last = v; window.__qcw.push(((Date.now() - t0) / 1000).toFixed(1) + ' ; ' + v); } }, 100);"),
        ack, id, id))
    driver$run_js(sprintf("document.getElementById('%s').click()", id))
    e2e_wait_for_r6_state(driver, "proteomics", state, timeout = 240000L)
    begun <- Sys.time()
    ok <- tryCatch({
        driver$wait_for_js(free, timeout = 15000L)
        TRUE
    }, error = function(e) FALSE)
    seconds <- as.numeric(difftime(Sys.time(), begun, units = "secs"))
    seen <- as.character(driver$get_js(sprintf(paste0("(function() { var a = %s || {}; return JSON.stringify({",
        "received: a.received, sent: a.sent, text: a.text_ready, plot: a.plot_ready, image: a.image_ready,",
        " timed_out: a.timed_out, why: (document.getElementById('%s_why') || {}).textContent}); })()"), ack, id)))
    card <- as.character(driver$get_js(paste0("Array.from(document.querySelectorAll('.omic-card h3')).filter(function(h)",
        " { return h.offsetParent !== null; }).map(function(h) { return h.innerText; }).join(' | ')")))
    message(sprintf("QCW %s %s: free=%s after %.1f s; %s; card: %s", case_id, button, ok, seconds, seen, card))
    message(paste("QCWT", case_id, button, unlist(driver$get_js("window.__qcw")), collapse = "\n"))
    expect_true(ok, info = paste(case_id, button, seen))
    if (!ok) Sys.sleep(30)
}

qcw_case <- function(case_id, lane_id, steps) {
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[[lane_id]]
    root <- tempfile("qcw-")
    dir.create(root)
    paths <- e2e_proteomics_project_paths(root, case_id)
    driver <- qcw_driver(case_id)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(driver, lane)
    if (identical(lane_id, "prot_dia_limpa")) {
        e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    }
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
    e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
    e2e_switch_workflow_tab(driver, "proteomics", "quality_control")
    e2e_wait_for_selector(driver, "prot-tab-qc", timeout = 120000L)
    steps(driver)
    # the route the run itself recorded, not the choice pressed
    e2e_assert_state_digest(driver, selected_omics = "proteomics", initialized_omics = "proteomics",
        required_project_dir_keys = "proteomics", workflow_types = list(proteomics = lane$workflow_type), timeout = 60000L)
    message("QCW ", case_id, " route recorded: ", lane$workflow_type)
    lines <- grep("did not confirm", utils::capture.output(print(driver$get_logs())), value = TRUE, fixed = TRUE)
    expect_identical(lines, character(), info = case_id)
}

qcw_set <- function(driver, input, value) {
    e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "qc", input), value, timeout = 120000L)
}

# One step: its group, its sub-tab, its settings, its press.
qcw_step <- function(driver, case_id, group_tabs, group, tabs, tab, button, state, set = list()) {
    qcw_set(driver, group_tabs, group)
    qcw_set(driver, tabs, tab)
    for (name in names(set)) qcw_set(driver, name, set[[name]])
    qcw_press(driver, case_id, button, state)
}

qcw_peptide <- function(driver, case_id, tab, button, state, set = list()) {
    qcw_step(driver, case_id, "qc_tabs_lfq", "Peptide QC", "peptide_qc-peptide_filter_tabs", tab,
        paste0("peptide_qc-", button), state, set)
}

qcw_protein <- function(driver, case_id, group_tabs, tab, button, state, set = list()) {
    qcw_step(driver, case_id, group_tabs, "Protein QC", "protein_qc-protein_filter_tabs", tab,
        paste0("protein_qc-", button), state, set)
}

qcw_protein_steps <- function(driver, case_id, group_tabs) {
    intensity <- "protein_qc-intensity_filter-"
    qcw_protein(driver, case_id, group_tabs, "Accession Cleanup", "cleanup-apply_accession_cleanup",
        "protein_accession_cleaned")
    qcw_protein(driver, case_id, group_tabs, "Protein Intensity Filter", "intensity_filter-apply_protein_intensity_filter",
        "protein_intensity_filtered", stats::setNames(list(FALSE, 1, 1, 0.1), paste0(intensity, c("use_strict_mode",
            "min_reps_per_group", "min_groups", "proteins_intensity_cutoff_percentile"))))
    qcw_protein(driver, case_id, group_tabs, "Duplicate Removal", "duplicate_removal-apply_duplicate_removal",
        "duplicates_removed")
    qcw_protein(driver, case_id, group_tabs, "Protein Replicate Filter",
        "replicate_filter-apply_protein_replicate_filter", "protein_replicate_filtered",
        list(`protein_qc-replicate_filter-parallel_cores` = 1))
}

# Protein Evidence removes nothing with 1 and 1 (`evidence` = 1), or asks for more (`evidence` = 2).
qcw_dia <- function(case_id, evidence) {
    qcw_case(case_id, "prot_dia", function(driver) {
        protein <- "peptide_qc-protein_peptide_filter-"
        intensity <- "peptide_qc-intensity_filter-"
        qcw_peptide(driver, case_id, "Q-Value Filter", "qvalue_filter-apply_qvalue_filter", "qvalue_filtered")
        qcw_peptide(driver, case_id, "Precursor Rollup", "rollup-apply_rollup", "precursor_rollup")
        qcw_peptide(driver, case_id, "Intensity Filter", "intensity_filter-apply_intensity_filter", "intensity_filtered",
            stats::setNames(list(FALSE, 1, 1, 0.1), paste0(intensity, c("use_strict_mode", "min_reps_per_group",
                "min_groups", "intensity_cutoff_percentile"))))
        qcw_peptide(driver, case_id, "Protein Evidence", "protein_peptide_filter-apply_protein_peptide_filter",
            "protein_peptide_filtered", stats::setNames(list(evidence, evidence),
                paste0(protein, c("min_peptides_per_protein", "min_peptidoforms_per_protein"))))
        qcw_peptide(driver, case_id, "Sample Quality", "sample_filter-apply_sample_filter", "sample_filtered",
            list(`peptide_qc-sample_filter-min_peptides_per_sample` = 1))
        qcw_peptide(driver, case_id, "Replicate Filter", "replicate_filter-apply_replicate_filter", "replicate_filtered")
        qcw_peptide(driver, case_id, "Imputation", "imputation-apply_imputation", "imputed",
            list(`peptide_qc-imputation-proportion_missing_values` = 1))
        qcw_protein(driver, case_id, "qc_tabs_lfq", "IQ Protein Rollup", "rollup-apply_iq_rollup", "protein_s4_created")
        qcw_protein_steps(driver, case_id, "qc_tabs_lfq")
    })
}

test_that("DIA with the worker: every step is confirmed, Protein Evidence removing nothing", {
    qcw_dia("ux-qcw-dia-keeps", 1)
})

test_that("DIA with the worker: every step is confirmed, Protein Evidence removing proteins", {
    qcw_dia("ux-qcw-dia-removes", 2)
})

test_that("DIA with limpa with the worker: every step is confirmed", {
    case_id <- "ux-qcw-limpa"
    qcw_case(case_id, "prot_dia_limpa", function(driver) {
        qcw_peptide(driver, case_id, "Q-Value Filter", "qvalue_filter-apply_qvalue_filter", "qvalue_filtered")
        qcw_peptide(driver, case_id, "Precursor Rollup", "rollup-apply_rollup", "precursor_rollup")
        qcw_peptide(driver, case_id, "Log2 Matrix", "log2_matrix-apply_log2_matrix", "log2_matrix")
        qcw_peptide(driver, case_id, "Peptide Accession Cleanup", "accession_cleanup-apply_peptide_accession",
            "peptide_accession_cleaned")
        qcw_protein(driver, case_id, "qc_tabs_lfq", "DPC Quantification", "dpc_quant-apply_dpc_quant", "protein_dpc_quant")
        qcw_protein(driver, case_id, "qc_tabs_lfq", "Between-Sample Normalisation",
            "normalisation-apply_protein_normalisation", "protein_normalised")
        qcw_protein(driver, case_id, "qc_tabs_lfq", "Peptide Count Filter", "peptide_count-apply_peptide_count",
            "peptide_count_filtered")
    })
})

for (qcw_lane in c("prot_lfq", "prot_tmt")) local({
    lane <- qcw_lane
    test_that(paste(lane, "with the worker: every step is confirmed"), {
        case_id <- paste0("ux-qcw-", sub("_", "-", lane))
        qcw_case(case_id, lane, function(driver) qcw_protein_steps(driver, case_id, "qc_tabs_tmt"))
    })
})
