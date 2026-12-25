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
    expect_identical(qcUndoLabel(owner(c("initial", "raw_data_s4", "qvalue_filtered"))), "Undo last step (Q-value Filter)")
    expect_identical(qcUndoLabel(owner(c("initial", "raw_data_s4", "protein_s4_initial", "protein_accession_cleaned"))),
        "Undo last step (Accession Cleanup)")
})

test_that("the proteomics Run button's state is sent again when the button is drawn", {
    sent <- logical()
    testthat::local_mocked_bindings(toggleState = function(id, condition = TRUE, ...) sent[[length(sent) + 1L]] <<- condition,
        .package = "shinyjs")
    tab <- omicDaPluginTabState()
    workflow <- shiny::reactiveValues(state_manager = NULL)
    shiny::testServer(function(id) shiny::moduleServer(id, function(input, output, session) {
        registerOmicDaPluginRunGate(session, tab, workflow)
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

test_that("proteomics Run is off before any data, and every QC Undo button on the first opening of QC", {
    skip_if_no_e2e_browser()
    case_id <- "ux-fix2-button-state"
    lane <- read_e2e_manifest()[["prot_dia"]]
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
        # Waits for every element the selector finds to be off, and says which are on when they are not.
        off <- function(selector, least) {
            all <- sprintf("Array.from(document.querySelectorAll('%s'))", selector)
            try(driver$wait_for_js(sprintf("%s.length >= %d && %s.every(b => b.disabled)", all, least, all),
                timeout = 60000), silent = TRUE)
            found <- js(sprintf("%s.length", all))
            expect_gte(found, least)
            expect_identical(as.character(unlist(js(sprintf("%s.filter(b => !b.disabled).map(b => b.id)", all)))),
                character())
            found
        }
        e2e_switch_workflow_tab(driver, "proteomics", "differential_expression", timeout = 120000L)
        off("button[id^=\"proteomics_workflow-\"][id$=\"-run_da_analysis\"]", 1L)

        e2e_switch_workflow_tab(driver, "proteomics", "setup_import", timeout = 120000L)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
        e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)

        # The QC page is drawn here for the first time.
        e2e_switch_workflow_tab(driver, "proteomics", "quality_control", timeout = 120000L)
        undo <- "button[id^=\"proteomics_workflow-\"][id*=\"-revert_\"]:not([id$=\"_confirm\"])"
        cat("Undo buttons on the QC page:", off(undo, 10L), "\n")
        labels <- unlist(js(sprintf("Array.from(document.querySelectorAll('%s')).map(b => b.textContent.trim())", undo)))
        expect_identical(unique(labels), "Nothing to undo on this tab")
    })
})
