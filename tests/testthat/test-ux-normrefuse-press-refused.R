# A press that would change the data, the project or the session while a managed step runs changes nothing: the server's
# half of the greyed buttons. Each test calls the real handler with a step running.
runningStep <- function(session, operation = "lipid_log2") {
    session$userData$workflow_steps <- list(list(label = "step", active = function() list(operation = operation)))
    session$userData$workflow_steps_changed <- function(...) 0L
}
fakeSession <- function(operation = "lipid_log2") {
    session <- shiny::MockShinySession$new() # isolate() needs a real reactive domain
    runningStep(session, operation)
    session
}
touched <- new.env(parent = emptyenv())
touch <- function(...) {
    touched$count <- touched$count + 1L
    stop("touched")
}
# Runs `code` as a press in a session with a running step; returns the notices shown and how often anything was touched.
pressed <- function(code, operation = "lipid_log2") {
    touched$count <- 0L
    notices <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ...) notices <<- c(notices, ui), .package = "shiny")
    shiny::withReactiveDomain(fakeSession(operation), try(force(code), silent = TRUE))
    list(notices = notices, touched = touched$count)
}
stepText <- function() "The step is still running, so nothing was done. Press the button again when it has finished."
refused <- function(result) {
    expect_identical(result$touched, 0L)
    expect_identical(result$notices, stepText())
}
manager <- function() list(getHistory = touch, getState = touch, current_state = "x")
bus <- function() list(state_manager = manager(), config_list = list())
flags <- function() list(normalization_complete = TRUE, ruv_complete = TRUE, ruv_run_stopped = FALSE,
    correlation_filtering_complete = FALSE, post_norm_obj = 1, post_filter_obj = 1)

test_that("a step refuses a press, a picture-only step does not, and a load is refused by either", {
    testthat::local_mocked_bindings(showNotification = function(...) NULL, .package = "shiny")
    expect_true(workflowPressRefused(fakeSession()))
    expect_false(workflowPressRefused(fakeSession("lipid_final_pca")))
    expect_true(workflowPressRefused(fakeSession("lipid_final_pca"), any_step = TRUE))
    idle <- list(userData = new.env(parent = emptyenv()))
    expect_false(workflowPressRefused(idle))
    expect_false(workflowPressRefused(NULL))
})

test_that("Apply, Skip and Reset of the omics change nothing while a step runs", {
    testthat::local_mocked_bindings(assertOmicNormHeadIsResult = touch, omicNormResetStartHeld = touch,
        omicNormStoppedNotice = touch, commitWorkflowOmicsStoreStep = touch)
    config <- list(binding = list(binding = list(prefix = "lipid")), norm = list(reset = touch))
    data <- flags()
    refused(pressed(applyOmicNormCorrelation(list(), bus(), data, touch, config)))
    refused(pressed(skipOmicNormCorrelation(bus(), data, touch, config)))
    refused(pressed(resetOmicNorm(bus(), data, touch, config)))
    refused(pressed(resetOmicNormHandler(bus(), data, touch, config)))
})

test_that("Apply, Skip and Reset of proteomics change nothing while a step runs", {
    testthat::local_mocked_bindings(withDIAStateScope = touch, getDIAActiveManager = function() NULL,
        workflowOmicsManagedActions = function(...) NULL)
    refused(pressed(runProtNormApplyCorrelationObserver(list(), list(), bus(), flags(), list(), "proteomics", "x",
        touch, touch, touch)))
    refused(pressed(runProtNormSkipCorrelationObserver(list(), bus(), flags(), list(), "proteomics", "x", touch, touch)))
    refused(pressed(runProtNormResetObserver(bus(), flags(), list())))
})

test_that("Compute RUV-III Covariates and its choice of no RUV change nothing while a step runs", {
    workflow <- list(state_manager = c(manager(), workflow_type = "DIA_LIMPA"), config_list = list())
    ready <- utils::modifyList(flags(), list(correlation_filtering_complete = TRUE))
    for (mode in c("covariates", "skip")) {
        press <- function(operation) pressed(runProtNormRuvCovariatesObserver(list(ruv_mode = mode), list(), workflow, ready,
            list(), "proteomics", "x", touch, touch), operation)
        refused(press("lipid_log2"))
        second <- press("protein_ruv_covariates")
        expect_identical(second$touched, 0L)
        expect_identical(second$notices, workflowBusyTexts()$same)
    }
})

test_that("Finalize QC changes nothing while a step runs, and a second click on it says it is running", {
    testthat::local_mocked_bindings(assertOmicQcHeadNotNormalised = touch, commitWorkflowOmicsStoreStep = touch)
    config <- list(binding = list(binding = list(prefix = "trx")), qc = list())
    refused(pressed(runOmicQcFinalize(bus(), "transcriptomics", NULL, list(), config)))
    session <- fakeSession("trx_filtering_metrics")
    session$userData$trx_finalising <- TRUE
    touched$count <- 0L
    notices <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ...) notices <<- c(notices, ui), .package = "shiny")
    shiny::withReactiveDomain(session, runOmicQcFinalize(bus(), "transcriptomics", NULL, list(), config))
    expect_identical(notices, workflowBusyTexts()$same)
    expect_identical(touched$count, 0L)
})

test_that("Revert, the design's imports and Save Design change nothing while a step runs", {
    notices <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ...) notices <<- c(notices, ui), .package = "shiny")
    touched$count <- 0L
    server <- function(input, output, session) {
        runningStep(session)
        registerOmicQcRevertObserver(input, output, "revert_filter", bus(), "filter_results", touch, "Reverted to")
    }
    shiny::testServer(server, {
        session$setInputs(revert_filter = 0)
        session$setInputs(revert_filter = 1)
    })
    expect_identical(touched$count, 0L)
    expect_gte(length(notices), 1L)
    expect_true(all(notices == stepText()))

    # The builder's other registrations need the whole design state, and an observer that errors ends the test session.
    testthat::local_mocked_bindings(runOmicsDesignOnlyImport = touch, registerOmicsDesignImportAdoption = function(...) NULL,
        registerOmicsDesignSelectionInputs = function(...) NULL, registerOmicsDesignOutputs = function(...) NULL,
        registerOmicsDesignEdits = function(...) NULL, runOmicsDesignGuardedSave = touch)
    notices <- character()
    server <- function(input, output, session) {
        runningStep(session)
        registerOmicsDesignFileChoice(input, session, bus(), list(), NULL, list())
        registerOmicsDesignBuilderObservers(input, output, session, shiny::reactive(NULL), shiny::reactive(NULL), NULL,
            NULL, list(), list(on_start = function(...) NULL), list(), "x", function(...) NULL)
    }
    shiny::testServer(server, {
        session$flushReact()
        session$setInputs(design_choice_dir = tempdir(), design_file_choice = "d.tab")
        session$setInputs(confirm_design_file = 1)
        session$setInputs(save_results = 1)
    })
    expect_identical(touched$count, 0L)
    expect_identical(notices, rep(stepText(), 2L))
})

test_that("a saved session is not loaded while a step runs, picture-only steps included", {
    notices <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ...) notices <<- c(notices, ui), .package = "shiny")
    testthat::local_mocked_bindings(loadOmicDaSession = touch, omicsDaSessionDir = touch, sessionOriginQuestion = touch)
    touched$count <- 0L
    server <- function(input, output, session) {
        runningStep(session, "lipid_final_pca")
        registerOmicDaSessionLoad(input, session, bus(), list(), list(), list(), list())
        da_server_load_session_handler(input, output, session, list(), bus(), list(source_dir = tempdir()))
    }
    shiny::testServer(server, {
        session$setInputs(load_filtered_session = 0)
        session$setInputs(load_filtered_session = 1)
        session$setInputs(confirm_load_session = 1)
    })
    expect_identical(touched$count, 0L)
    expect_gte(length(notices), 2L)
    expect_true(all(notices == stepText()))
})

test_that("the proteomics design import is not run while a step runs", {
    handler <- NULL
    registerProtDesignImportConfirmationObserver(list(import_dir_text = "x"), NULL, NULL, bus(), list(), list(),
        observeEventFn = function(event, code, ...) handler <<- function() code, reqFn = touch,
        runImportObserverShell = touch)
    testthat::local_mocked_bindings(is_test_mode = function() TRUE)
    refused(pressed(handler()))
})

test_that("each import handler starts with the running-step check", {
    first <- function(f) paste(deparse(body(f)), collapse = "\n")
    expect_match(first(registerProtImportObservers), "runImport <- function\\(psmRollup = NULL\\) \\{\\s*if \\(workflowPressRefused\\(\\)\\)")
    expect_match(first(registerProtDesignImportConfirmationObserver), "workflowPressRefused\\(\\)")
    expect_match(first(mod_integration_import_server), "workflowPressRefused\\(session\\)")
    expect_match(first(registerOmicsDesignFeatureImport), "workflowPressRefused\\(session\\)")
})

test_that("a commit button first bound while a step runs is greyed with the reason, and opens again after it", {
    calls <- list()
    inserted <- character()
    testthat::local_mocked_bindings(workflowOmicsManagedActions = function(...) list())
    testthat::local_mocked_bindings(toggleState = function(id, condition, ...) calls[[length(calls) + 1L]] <<- condition,
        .package = "shinyjs")
    testthat::local_mocked_bindings(insertUI = function(selector, where, ui, ...) inserted <<- c(inserted, as.character(ui)),
        removeUI = function(...) NULL, .package = "shiny")
    active <- shiny::reactiveVal(list(operation = "trx_qc_figures"))
    changed <- shiny::reactiveVal(0L)
    server <- function(input, output, session) {
        session$userData$workflow_steps <- list(list(label = "step", active = active))
        session$userData$workflow_steps_changed <- changed
        registerOmicCommitButtonState("transcriptomics", "finalize_qc")
    }
    shiny::testServer(server, {
        session$flushReact()
        session$setInputs(finalize_qc = 0)
        expect_identical(unlist(calls), c(FALSE, FALSE))
        expect_match(inserted[[2L]], omicNormRunButtonTexts()$busy, fixed = TRUE)
        active(NULL)
        session$flushReact()
        expect_identical(unlist(calls), c(FALSE, FALSE, TRUE))
    })
})

# The queue gap: a step that saves and waits behind a picture refuses a press; a waiting picture does not.
queueFixture <- function(waiting) {
    session <- shiny::MockShinySession$new()
    session$userData$workflow_steps <- list(list(label = "lipidomics step", active = function() list(operation = "lipid_final_pca"),
        queued_saves = function() waiting))
    session$userData$workflow_steps_changed <- function(...) 0L
    session
}

test_that("a saving step queued behind a picture refuses a press and is named", {
    notices <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ...) notices <<- c(notices, ui), .package = "shiny")
    expect_false(workflowPressRefused(queueFixture(FALSE)))
    expect_true(workflowPressRefused(queueFixture(TRUE)))
    expect_identical(notices, "The lipidomics step is still running, so nothing was done. Press the button again when it has finished.")
})

test_that("a second press of the step that runs is told it is already running", {
    notices <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ...) notices <<- c(notices, ui), .package = "shiny")
    expect_true(workflowPressRefused(fakeSession("lipid_pearson_pairs"), own = "pearson|correlation"))
    expect_identical(notices, workflowBusyTexts()$same)
})

# The real runner over a fake step, so that what is queued, announced and dropped is the runner's own.
runnerFixture <- function(env = parent.frame()) {
    held <- new.env(parent = emptyenv())
    held$active <- NULL
    held$notices <- character()
    testthat::local_mocked_bindings(workflowSessionApplication = function(session) TRUE,
        .env = env)
    testthat::local_mocked_bindings(installWorkflowManagedStep = function(session, input, workflow_data, operation,
        publication, ui, deliver, read_result) {
        step <- new.env(parent = emptyenv())
        step$active <- function() held$active
        step$pending <- function() NULL
        step$apply <- function(parameters, operation_name, ...) held$active <- list(operation = operation_name)
        held$failed <- ui$failed
        held$delivered <- ui$delivered
        session$userData$workflow_steps <- list(step)
        session$userData$workflow_steps_changed <- shiny::reactiveVal(0L)
        step
    }, .env = env)
    testthat::local_mocked_bindings(showNotification = function(ui, ...) held$notices <- c(held$notices, ui),
        .package = "shiny", .env = env)
    held$session <- shiny::MockShinySession$new()
    held$runner <- installWorkflowOmicsActions(held$session, list(), "lipidomics", "x", list())
    held
}
action <- function(operation) list(omicsManagedProduct(operation, list(), function(result) NULL))

test_that("the runner holds the buttons while a saving step waits, and releases them when it is dropped", {
    held <- runnerFixture()
    held$runner$run(workflowPictureActions(action("lipid_final_pca")))
    held$runner$run(workflowPictureActions(action("lipid_volcano_page")))
    expect_false(workflowPressRefused(held$session))
    before <- shiny::isolate(held$session$userData$workflow_steps_changed())
    held$runner$run(action("lipid_intensity_filter"))
    expect_gt(shiny::isolate(held$session$userData$workflow_steps_changed()), before)
    expect_true(workflowPressRefused(held$session))
    held$notices <- character()
    held$active <- NULL
    held$failed(simpleError("the worker stopped"))
    expect_identical(held$notices, workflowDroppedText())
    expect_false(workflowPressRefused(held$session))
})

test_that("the design question is not confirmed while a step runs", {
    saved <- 0L
    testthat::local_mocked_bindings(showNotification = function(...) NULL, .package = "shiny")
    testthat::local_mocked_bindings(runOmicsDesignGuardedSave = function(...) saved <<- saved + 1L)
    server <- function(input, output, session) {
        runningStep(session)
        assign(omicsDesignResaveKey(session), function() NULL, envir = session$userData)
        registerOmicsDesignResaveConfirmation(session)
    }
    shiny::testServer(server, {
        session$flushReact()
        session$setInputs(confirm_design_resave = 1)
    })
    expect_identical(saved, 0L)
})

test_that("an omics design import and the omics and integration data imports change nothing while a step runs", {
    notices <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ...) notices <<- c(notices, ui), .package = "shiny")
    touched$count <- 0L
    testthat::local_mocked_bindings(runOmicsDesignOnlyImport = touch, registerOmicsDesignImportAdoption = function(...) NULL)
    server <- function(input, output, session) {
        runningStep(session)
        registerOmicsDesignFileChoice(input, session, bus(), list(), NULL, list())
    }
    shiny::testServer(server, {
        session$flushReact()
        session$setInputs(design_choice_dir = tempdir(), design_file_choice = "d.tab")
        session$setInputs(confirm_design_file = 1)
    })
    expect_identical(touched$count, 0L)
    expect_identical(notices, stepText())

    testthat::local_mocked_bindings(processOmicImportFeatureTable = touch)
    notices <- character()
    server <- function(input, output, session) {
        runningStep(session)
        omicImportFeatureTableServer(input, output, session, workflow_data = list(tab_status = list()),
            experiment_paths = list(), volumes = character(), config = omicGuiConfig("metabolomics"), complete = touch)
    }
    shiny::testServer(server, {
        session$flushReact()
        session$setInputs(process_import = 1)
    })
    expect_identical(touched$count, 0L)
    expect_identical(notices, stepText())

    testthat::local_mocked_bindings(integrationImportRequest = touch,
        integrationScanProject = function(...) list(dir = tempdir(), omics = data.frame()))
    notices <- character()
    server <- function(input, output, session) {
        runningStep(session)
        workflow_data <- shiny::reactiveValues()
        mod_integration_import_server("import", workflow_data, list(integration_dir = tempdir()))
    }
    shiny::testServer(server, {
        session$flushReact()
        session$setInputs(`import-import` = 1)
    })
    expect_identical(touched$count, 0L)
    expect_identical(notices, stepText())
})
