library(testthat)

# A button's off state that is sent once, before the button is drawn, is lost and the button stays on. Each of these
# sends it again when the control reports that it is there. Made-up data.

drawn_button <- function() structure(0L, class = c("integer", "shinyActionButtonValue"))

test_that("the QC Undo button's state is sent again when the button is drawn", {
    sent <- list()
    testthat::local_mocked_bindings(updateActionButton = function(session, inputId, label = NULL, icon = NULL, disabled = NULL) {
        sent[[length(sent) + 1L]] <<- list(label = label, disabled = disabled)
    }, .package = "shiny")
    workflow <- shiny::reactiveValues(state_manager = list())
    shiny::testServer(function(input, output, session) {
        installQcUndoGuard(input, "revert_x", workflow, undo = function() NULL)
    }, {
        session$flushReact()
        before <- length(sent)
        expect_gt(before, 0L)
        session$setInputs(revert_x = drawn_button())
        expect_gt(length(sent), before)
        expect_identical(sent[[length(sent)]], list(label = "Nothing to undo on this tab", disabled = TRUE))
    })
})

test_that("Undo is not offered back past the table quality control starts from", {
    owner <- function(history) list(getHistory = function() as.list(history))
    nothing <- "Nothing to undo on this tab"
    expect_identical(qcUndoLabel(owner(c("initial", "raw_data_s4"))), nothing)
    expect_identical(qcUndoLabel(owner(c("initial", "raw_data_s4", "protein_s4_initial"))), nothing)
    expect_null(qcUndoConfirmText(owner(c("initial", "raw_data_s4"))))
    expect_identical(qcUndoLabel(owner(c("initial", "raw_data_s4", "qvalue_filtered"))), sprintf("Undo last step (%s)", qcUndoStepTitle("qvalue_filtered")))
    expect_identical(qcUndoLabel(owner(c("initial", "raw_data_s4", "protein_s4_initial", "protein_accession_cleaned"))),
        "Undo last step (Accession Cleanup)")
})

test_that("the proteomics Run button's state is sent again when the button is drawn", {
    sent <- logical()
    testthat::local_mocked_bindings(toggleState = function(id, condition = TRUE, ...) {
        if (id == "run_da_analysis") sent[[length(sent) + 1L]] <<- condition
    }, .package = "shinyjs")
    tab <- omicDaPluginTabState()
    workflow <- shiny::reactiveValues(state_manager = NULL)
    shiny::testServer(function(id) shiny::moduleServer(id, function(input, output, session) {
        registerOmicDaPage(session, output, input, tab, workflow, omicGuiConfig("proteomics")$da, NULL)
    }), {
        session$flushReact()
        before <- length(sent)
        expect_gt(before, 0L)
        session$setInputs(run_da_analysis = drawn_button())
        expect_gt(length(sent), before)
        expect_false(sent[[length(sent)]])
    })
})

test_that("the co-regulation factor and top N boxes' state is sent again when they are drawn", {
    sent <- list()
    bus <- do.call(shiny::reactiveValues, omicWorkflowInitialBus(integrationGuiConfig()$shell))
    shiny::testServer(mod_integration_coregulation_server, args = list(workflow_data = bus, paths = list(),
        probe = function(code) invisible(NULL), toggle = function(id, enabled) sent[[length(sent) + 1L]] <<- list(id, enabled)), {
        session$flushReact()
        before <- length(sent)
        session$setInputs(factor = "", top_n = 50)
        session$flushReact()
        expect_identical(sent[-seq_len(before)], list(list("factor", FALSE), list("top_n", FALSE)))
    })
})

# One proteomics route in the app: Run before any data; every QC Undo button on the first opening of QC after Save Design,
# and again after the only applied step has been undone.
button_state_journey <- function(lane_id, buttons, tabs, tab, action, state) {
    skip_if_no_e2e_browser()
    case_id <- paste0("ux-fix2-button-state-", lane_id)
    lane <- read_e2e_manifest()[[lane_id]]
    root <- tempfile("button-state-")
    dir.create(root)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L,
        load_timeout = 180000L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
        e2e_select_omics(driver, "proteomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
        guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
        js <- function(code) driver$get_js(code, timeout = 20000)
        qc <- function(input) e2e_input_id("proteomics", "qc", input)
        # Waits for every element the selector finds to be off, and says which are on when they are not.
        off <- function(selector, least, when) {
            all <- sprintf("Array.from(document.querySelectorAll('%s'))", selector)
            try(driver$wait_for_js(sprintf("%s.length >= %d && %s.every(b => b.disabled)", all, least, all),
                timeout = 60000), silent = TRUE)
            expect_gte(js(sprintf("%s.length", all)), least)
            on <- unlist(js(sprintf("%s.filter(b => !b.disabled).map(b => b.id + ': ' + b.textContent.trim())", all)))
            expect_identical(as.character(on), character(), info = when)
        }
        undo <- "button[id^=\"proteomics_workflow-\"][id*=\"-revert_\"]:not([id$=\"_confirm\"])"
        undo_off <- function(when) {
            off(undo, buttons, when)
            labels <- unlist(js(sprintf("Array.from(document.querySelectorAll('%s')).map(b => b.textContent.trim())", undo)))
            expect_identical(unique(labels), "Nothing to undo on this tab", info = when)
        }
        e2e_switch_workflow_tab(driver, "proteomics", "differential_expression", timeout = 120000L)
        off("button[id^=\"proteomics_workflow-\"][id$=\"-run_da_analysis\"]", 1L, "Run before any data")

        e2e_switch_workflow_tab(driver, "proteomics", "setup_import", timeout = 120000L)
        e2e_upload_lane_inputs(driver, lane)
        # The press is lost when it arrives while the uploads are still being taken in.
        e2e_wait_for_idle(driver, timeout = 180000L)
        Sys.sleep(3)
        e2e_wait_for_idle(driver, timeout = 180000L)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
        e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)

        # The QC page is drawn here for the first time.
        e2e_switch_workflow_tab(driver, "proteomics", "quality_control", timeout = 120000L)
        undo_off("first opening after Save Design")

        e2e_set_input_and_idle(driver, qc(tabs[[1L]]), tabs[[2L]], timeout = 60000L)
        e2e_set_input_and_idle(driver, qc(tabs[[3L]]), tab, timeout = 60000L)
        e2e_click_input_id(driver, qc(action[[1L]]), timeout = 60000L)
        e2e_wait_for_r6_state(driver, "proteomics", state, timeout = 180000L)
        revert <- sprintf("document.getElementById('%s')", qc(action[[2L]]))
        driver$wait_for_js(sprintf("!%s.disabled", revert), timeout = 60000)
        e2e_click_input_id(driver, qc(action[[2L]]), timeout = 60000L)
        e2e_click_input_id(driver, qc(paste0(action[[2L]], "_confirm")), timeout = 60000L)
        undo_off("after the only step was undone")
    })
}

test_that("DIA: Run before data, and QC Undo after Save Design and after the last undo, are off", {
    button_state_journey("prot_dia", 10L, c("qc_tabs_lfq", "Peptide QC", "peptide_qc-peptide_filter_tabs"), "Q-Value Filter",
        c("peptide_qc-qvalue_filter-apply_qvalue_filter", "peptide_qc-qvalue_filter-revert_qvalue"), "qvalue_filtered")
})

for (route in list(c("TMT", "prot_tmt"), c("LFQ", "prot_lfq"))) {
    test_that(sprintf("%s: Run before data, and QC Undo after Save Design and after the last undo, are off", route[[1L]]), {
        button_state_journey(route[[2L]], 4L, c("qc_tabs_tmt", "Protein QC", "protein_qc-protein_filter_tabs"),
            "Accession Cleanup", c("protein_qc-cleanup-apply_accession_cleanup", "protein_qc-cleanup-revert_accession_cleanup"),
            "protein_accession_cleaned")
    })
}
