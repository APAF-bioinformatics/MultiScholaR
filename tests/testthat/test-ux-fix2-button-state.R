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

test_that("proteomics opened for the first time: every QC Undo button and Run are off before any data", {
    skip_if_no_e2e_browser()
    root <- tempfile("button-state-")
    dir.create(root)
    driver <- e2e_new_app_driver(case_id = "ux-fix2-button-state", launch_surface = "run_app", timeout = 90000L,
        load_timeout = 180000L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, "button_state", root, timeout = 60000L)
    js <- function(code) driver$get_js(code, timeout = 20000)
    undo <- "Array.from(document.querySelectorAll('button[id^=\"proteomics_workflow-\"][id*=\"-revert_\"]:not([id$=\"_confirm\"])'))"
    e2e_switch_workflow_tab(driver, "proteomics", "quality_control", timeout = 120000L)
    Sys.sleep(30)
    cat("PROBE", js(sprintf("JSON.stringify(%s.map(b => [b.id, b.disabled, b.textContent.trim(), b.className]))", undo)), "\n")
    cat("PROBE run", js("JSON.stringify(Array.from(document.querySelectorAll('[id*=run_da_analysis]')).map(b => [b.id, b.disabled, b.className]))"), "\n")
    logs <- as.data.frame(e2e_call_driver_method(driver, "get_logs"))
    cat(paste(utils::head(grep("UNDOPROBE|rror", logs$message, value = TRUE), 120L), collapse = "\n"), "\n")
    driver$wait_for_js(sprintf("%s.length > 0 && %s.every(b => b.disabled)", undo, undo), timeout = 60000)
    ids <- unlist(js(sprintf("%s.map(b => b.id)", undo)))
    cat("Undo buttons on the QC page:", length(ids), "\n")
    expect_gte(length(ids), 15L)
    expect_identical(unique(unlist(js(sprintf("%s.map(b => b.textContent.trim())", undo)))), "Nothing to undo on this tab")
    e2e_switch_workflow_tab(driver, "proteomics", "differential_expression", timeout = 120000L)
    run <- "document.querySelector('button[id$=\"-run_da_analysis\"][id^=\"proteomics_workflow-\"]')"
    driver$wait_for_js(sprintf("%s !== null && %s.disabled", run, run), timeout = 60000)
    expect_true(js(sprintf("%s.disabled", run)))
})
