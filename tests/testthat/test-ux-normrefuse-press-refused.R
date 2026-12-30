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

test_that("Finalise QC changes nothing while a step runs, and a second click on it says it is running", {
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
    # Nor may a question open: "Undo last step?" after the refusal would be a press that did something.
    testthat::local_mocked_bindings(showModal = function(...) {
        touched$count <- touched$count + 1L
        invisible(NULL)
    }, .package = "shiny")
    # The button's label is read from the history again after any press, so reading it is no change; the rest still counts.
    history <- function() list("a_design_matrix", "a_qc_filtered")
    readable <- utils::modifyList(bus(), list(state_manager = list(getHistory = history)))
    server <- function(input, output, session) {
        runningStep(session)
        registerOmicQcRevertObserver(input, output, "revert_filter", readable, "filter_results", touch, "Reverted to")
    }
    shiny::testServer(server, {
        session$setInputs(revert_filter = 0)
        touched$count <- 0L # what the server reads as it starts is not the press's
        session$setInputs(revert_filter = 1)
    })
    expect_identical(touched$count, 0L)
    expect_gte(length(notices), 1L)
    expect_true(all(notices == stepText()))

    # The builder's other registrations need the whole design state, and an observer that errors ends the test session.
    testthat::local_mocked_bindings(runOmicsDesignOnlyImport = touch, registerOmicsDesignImportAdoption = function(...) NULL,
        registerOmicsDesignSelectionInputs = function(...) NULL, registerOmicsDesignOutputs = function(...) NULL,
        registerOmicsDesignEdits = function(...) NULL, registerOmicsSampleRoleObservers = function(...) NULL,
        runOmicsDesignGuardedSave = touch)
    notices <- character()
    touched$count <- 0L
    server <- function(input, output, session) {
        runningStep(session)
        registerOmicsDesignFileChoice(input, session, bus(), list(), NULL, list())
        registerOmicsDesignBuilderObservers(input, output, session, shiny::reactive(NULL), shiny::reactive(NULL), NULL,
            shiny::reactive(list()), list(), list(on_start = function(...) NULL), list(), "x", function(...) NULL)
    }
    shiny::testServer(server, {
        session$flushReact()
        session$setInputs(design_choice_dir = tempdir(), design_file_choice = "d.tab")
        session$setInputs(confirm_design_file = 1)
        session$setInputs(save_results = 1)
        # The answers to the sample type question save the design too.
        session$setInputs(sample_roles_use = 1)
        session$setInputs(sample_roles_keep = 1)
    })
    expect_identical(touched$count, 0L)
    expect_identical(notices, rep(stepText(), 4L))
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

test_that("the answers about TMT channels and repeated names are not taken while a step runs", {
    handlers <- list()
    registerProtImportObservers(input = list(), output = list(), session = list(ns = identity),
        workflowData = bus(), localData = new.env(), experimentPaths = list(), useShinyFiles = FALSE,
        searchResultsPathReactive = function() "x", fastaPathReactive = function() "x",
        activeFormatReactive = function() "pd_tmt", reqFn = touch,
        observeEventFn = function(eventExpr, handlerExpr, ...) {
            code <- substitute(handlerExpr)
            env <- parent.frame()
            handlers[[deparse(substitute(eventExpr))[[1L]]]] <<- function() eval(code, env)
        })
    for (button in c("tmt_keep_channels", "tmt_drop_channels", "tmt_repeats_different", "tmt_repeats_same")) {
        refused(pressed(handlers[[paste0("input$", button)]]()))
    }
})

test_that("each import handler starts with the running-step check", {
    first <- function(f) paste(deparse(body(f)), collapse = "\n")
    expect_match(first(registerProtImportObservers), "runImport <- function\\(psmRollup = NULL,\\s+unreadChannels = NULL,\\s+repeatedPlexes = NULL(,\\s+restart = function\\(\\) invisible\\(NULL\\))?\\) \\s*\\{\\s*if \\(workflowPressRefused\\(\\)\\)")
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

    # The "Import again" answer of the integration's question is refused too.
    notices <- character()
    shiny::testServer(server, {
        session$flushReact()
        session$setInputs(`import-import_again` = 1)
    })
    expect_identical(touched$count, 0L)
    expect_identical(notices, stepText())
})

# ------------------------------------------------------------------------------------------------
# One double press per button: the second press arrives while the step the first one started runs. It is told that the
# step is already running and reaches nothing.
# ------------------------------------------------------------------------------------------------

second <- function(result) {
    expect_identical(result$touched, 0L)
    expect_identical(result$notices, workflowBusyTexts()$same)
}

# The press of `button` on a module or observer server, with `operation` running.
doublePress <- function(server, button, operation, args = NULL, set = list()) {
    notices <- character()
    touched$count <- 0L
    testthat::local_mocked_bindings(showNotification = function(ui, ...) notices <<- c(notices, ui), .package = "shiny")
    body <- as.call(list(quote(shiny::testServer), server, quote({
        session$flushReact()
        runningStep(session, operation)
        if (length(set)) do.call(session$setInputs, set)
        touched$count <- 0L # what the server reads as it starts is not the press's
        do.call(session$setInputs, stats::setNames(list(1L), button))
    })))
    if (!is.null(args)) body$args <- args
    eval(body)
    list(notices = notices, touched = touched$count)
}

test_that("double press: Apply Filter, Resolve Duplicates and Remove Samples of the omics", {
    testthat::local_mocked_bindings(omicQcHeadMetadata = touch, assertOmicQcHeadNotNormalised = touch)
    for (omic in c("lipidomics", "metabolomics")) {
        prefix <- if (omic == "lipidomics") "lipid" else "metab"
        args <- list(workflow_data = bus(), omic_type = omic, experiment_label = "x", config = omicGuiConfig(omic))
        second(doublePress(mod_omic_qc_intensity_server, "apply_filter", paste0(prefix, "_intensity_filter"), args))
        second(doublePress(mod_omic_qc_duplicates_server, "resolve_duplicates", paste0(prefix, "_duplicate_resolution"), args))
        second(doublePress(mod_omic_qc_samples_server, "remove_samples", paste0(prefix, "_remove_samples"), args,
            list(samples_to_remove = "A_1")))
    }
})

test_that("double press: the RNA expression filter", {
    testthat::local_mocked_bindings(runTrxQcExpressionFilter = touch, isDIASessionOwnerPending = function(...) FALSE)
    second(doublePress(mod_trx_qc_filter_server, "apply_filter", "trx_expression_filter",
        list(workflow_data = bus(), omic_type = "transcriptomics", experiment_label = "x")))
})

test_that("double press: proteomics Run Normalisation and session export, and the omics session export", {
    handlers <- list()
    register <- function(event, code, ...) handlers[[deparse(substitute(event))]] <<- function() code
    registerProtNormServerObservers(input = list(), output = list(), session = NULL, selectedTab = NULL,
        workflowData = bus(), normData = flags(), experimentPaths = list(), omicType = "proteomics", experimentLabel = "x",
        observeEventFn = register, observeFn = function(...) NULL, runNormalizationWorkflowFn = touch,
        runExportObserverFn = touch, renderUIFn = function(...) NULL)
    second(pressed(handlers[["input$run_normalization"]](), "normalization-ruv"))
    refused(pressed(handlers[["input$export_filtered_session"]]()))
    second(pressed(exportOmicNormSession(list(), bus(), list(), "x", flags(), touch, list()), "export_session"))
})

test_that("double press: differential analysis, enrichment and the RNA export of the Summary", {
    testthat::local_mocked_bindings(omicDaRunData = touch)
    second(pressed(runOmicDaAnalysis(list(), NULL, bus(), list(), list(), list(), list()), "lipid_da_contrast"))
    refused(pressed(runOmicEnrichAnalysis(list(), list(), bus(), list(), list())))
    testthat::local_mocked_bindings(runWorkflowSummaryExportStep = touch)
    server <- function(input, output, session) registerOmicSummaryExportStep(input, output, session,
        list(button = list(input = "run_ruviii_export"), choice = list(input = "m", output = "m_ui", available = function(...) TRUE,
            choices = function(...) "a", selected = "a", label = "m"), status = list(output = "status", idle = ""),
            figure = list(output = "figure", dir = "d", file = "f", alt_idle = "")), bus(), list(), "transcriptomics")
    second(doublePress(server, "run_ruviii_export", "trx_ruviii_export"))
})

test_that("Summary: saving, copying, the report and the session state change nothing while a step runs", {
    testthat::local_mocked_bindings(omicSummarySave = touch, omicSummaryCopy = touch, omicSummaryReport = touch,
        omicSummaryGithub = touch, writeWorkflowSummarySessionState = touch)
    for (button in c("save_workflow_args", "copy_to_publication", "generate_report", "push_to_github",
        "export_session_state")) {
        result <- doublePress(mod_omic_summary_server, button, "lipid_integration_export",
            list(project_dirs = list(), omic_type = "lipidomics", experiment_label = "x",
                workflow_data = shiny::reactiveValues(state_manager = manager(), tab_status = list()),
                config = omicGuiConfig("lipidomics")), list(experiment_label = "x"))
        expect_identical(result$touched, 0L, label = button)
        expect_identical(result$notices, stepText(), label = button)
    }
})

test_that("reference mapping and the peptide checkpoint change nothing while a step runs", {
    testthat::local_mocked_bindings(referenceMappingKeepInput = touch, runReferenceMappingImport = touch,
        saveDIAPeptideCheckpoint = touch, openDIAPeptideCheckpoint = touch)
    server <- function(input, output, session) referenceMappingImportServer(input, output, session, bus(), list(),
        list(shell = list(omic_type = "proteomics")))
    refused(doublePress(server, "refmap_run", "lipid_log2"))
    checkpoint <- function(input, output, session) protPeptideCheckpointServer(input, output, session,
        list(workflow_data = bus(), experiment_paths = list()))
    refused(doublePress(checkpoint, "save_peptide_checkpoint", "lipid_log2"))
    refused(doublePress(checkpoint, "open_peptide_checkpoint", "lipid_log2"))
})

test_that("integration: confirm, match, model run, saves and enrichment change nothing while a step runs", {
    testthat::local_mocked_bindings(integrationWriteRecordBundle = touch, integrationSaveResults = touch,
        integrationReadSampleMatch = touch, integrationAlignmentPreview = touch, integrationImportedObject = touch,
        integrationModelParameters = touch, integrationSaveEnrichment = touch, integrationEnrichmentRequest = touch)
    data <- function() shiny::reactiveValues(state_manager = manager(), tab_status = list())
    paths <- list(results_dir = tempdir())
    cases <- list(list(mod_integration_record_server, "save"), list(mod_integration_results_server, "save"),
        list(mod_integration_alignment_server, "confirm"), list(mod_integration_alignment_server, "match_clear"),
        list(mod_integration_model_server, "run"), list(mod_integration_enrichment_server, "run"),
        list(mod_integration_enrichment_server, "save"))
    for (case in cases) {
        result <- doublePress(case[[1L]], case[[2L]], "lipid_log2", list(workflow_data = data(), paths = paths))
        expect_identical(result$touched, 0L, label = case[[2L]])
        expect_identical(result$notices, stepText(), label = case[[2L]])
    }
})

test_that("a proteomics Quality Control step repeats one notice, names the running step and it is taken away when none runs", {
    shown <- list()
    removed <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ..., id = NULL) shown[[length(shown) + 1L]] <<- list(ui, id),
        removeNotification = function(id, ...) removed <<- c(removed, id), .package = "shiny")
    testthat::local_mocked_bindings(workflowSessionApplication = function(session) list(),
        beginWorkflowGUIAction = function(...) cli::cli_abort("another", class = "workflow_execution_busy"))
    other <- shiny::reactiveVal(list(operation = "pearson-pairs"))
    server <- function(input, output, session) {
        session$userData$workflow_steps <- list(list(label = "proteomics step", active = other))
        session$userData$workflow_steps_changed <- shiny::reactiveVal(0L)
        step <- installWorkflowManagedStep(session, input, list(state_manager = NULL), "op", publication = NULL,
            ui = list(notification = "n", label = "sample quality filter"), deliver = identity)
    }
    shiny::testServer(server, {
        step$apply(list())
        step$apply(list())
        expect_length(shown, 2L)
        for (note in shown) expect_identical(note, list(paste("The proteomics correlation filter is still running,",
            "so nothing was done. Press the button again when it has finished."), "workflow_press_refused"))
        session$flushReact()
        expect_false("workflow_press_refused" %in% removed)
        other(NULL)
        session$flushReact()
        expect_true("workflow_press_refused" %in% removed)
    })
})

test_that("double press: Finalise QC and its question, and the runs that ask first", {
    testthat::local_mocked_bindings(omicQcNoFilterApplied = touch, runOmicQcFinalize = touch, runOmicNormPipeline = touch,
        omicNormItsdQuestion = touch, qcQvalueLimitApplied = touch)
    finalise <- list(workflow_data = bus(), omic_type = "lipidomics", experiment_label = "x", config = omicGuiConfig("lipidomics"))
    for (button in c("finalize_qc", "finalize_without_filter")) {
        result <- doublePress(mod_omic_qc_finalize_server, button, "lipid_duplicate_resolution", finalise)
        expect_identical(result$touched, 0L, label = button)
        expect_length(result$notices, 1L)
    }
    norm <- list(workflow_data = bus(), experiment_paths = list(), omic_type = "lipidomics", experiment_label = "x",
        config = omicGuiConfig("lipidomics")$norm)
    for (button in c("run_normalization", "run_without_standards")) {
        result <- doublePress(mod_omic_norm_server, button, "lipid_log2", norm)
        expect_identical(result$touched, 0L, label = button)
        expect_length(result$notices, 1L)
    }
    tab <- list(workflow_data = bus(), omic_type = "proteomics", experiment_label = "x")
    for (button in c("apply_rollup", "rollup_without_qvalue")) {
        second(doublePress(mod_prot_qc_peptide_rollup_server, button, "precursor_rollup", tab))
    }
    for (button in c("apply_protein_peptide_filter", "protein_peptide_without_qvalue")) {
        second(doublePress(mod_prot_qc_peptide_protein_server, button, "peptide_protein_evidence_filter", tab))
    }
})

test_that("the page holds every step button from its click", {
    script <- pressGuardScript()
    pattern <- sub("';?$", "", regmatches(script, regexpr("var step = /[^\n]*/;", script)))
    pattern <- sub("^var step = /(.*)/;$", "\\1", pattern)
    held <- c("lipid-qc-intensity-apply_filter", "x-revert_filter", "x-resolve_duplicates", "x-remove_samples", "x-finalize_qc",
        "x-run_normalization", "x-reset_normalization", "x-skip_correlation_filter", "x-apply_correlation_filter",
        "x-apply_ruv_covariates", "x-export_session", "x-export_filtered_session", "x-export_session_state", "x-save_results",
        "x-confirm_design_resave", "x-process_import", "x-process_data", "x-run_da_analysis", "x-run_enrichment_analysis",
        "x-run_ruviii_export", "x-import_again", "x-finalize_without_filter", "x-run_without_standards", "x-rollup_without_qvalue", "x-protein_peptide_without_qvalue", "x-sample_roles_use", "x-sample_roles_keep", "x-tmt_keep_channels", "x-tmt_repeats_same", "x-copy_to_publication", "x-generate_report", "x-save_workflow_args", "x-apply_log2_matrix",
        "x-revert_log2_matrix", "x-apply_iq_rollup", "x-revert_iq_rollup_confirm", "x-refmap_run", "x-open_peptide_checkpoint")
    expect_identical(held[!grepl(pattern, held)], character())
    free <- c("x-add_contrast", "x-add_factor", "x-rename_sample", "toggle_log", "x-browse_dir", "x-show_import_modal")
    expect_identical(free[grepl(pattern, free)], character())
})

test_that("the notice of a waiting step that did not run stays until a later step has run", {
    held <- new.env(parent = emptyenv())
    held$shown <- list()
    held$removed <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ..., id = NULL) held$shown <- c(held$shown, list(list(ui, id))),
        removeNotification = function(id, ...) held$removed <- c(held$removed, id), .package = "shiny")
    real <- installWorkflowManagedStep
    testthat::local_mocked_bindings(workflowSessionApplication = function(session) TRUE,
        installWorkflowManagedStep = function(session, input, workflow_data, operation, publication, ui, ...) {
            held$failed <- ui$failed
            held$delivered <- ui$delivered
            # The real step, so that the observer that takes refusals away is the page's own; only its run is faked.
            step <- real(session, input, workflow_data, operation, publication = publication, ui = ui, ...)
            fake <- list2env(as.list(step), parent = emptyenv())
            fake$active <- function() held$active
            fake$pending <- function() NULL
            fake$apply <- function(parameters, operation_name, ...) held$active <- list(operation = operation_name)
            fake
        })
    server <- function(input, output, session) {
        held$runner <- installWorkflowOmicsActions(session, list(state_manager = NULL), "lipidomics", "x", list())
    }
    shiny::testServer(server, {
        held$runner$run(action("lipid_intensity_filter"))
        held$runner$run(action("lipid_log2"))
        workflowShowRefusal("a refused press")
        held$active <- NULL
        held$failed(simpleError("the worker stopped"))
        session$userData$workflow_steps_changed(shiny::isolate(session$userData$workflow_steps_changed()) + 1L)
        session$flushReact()
        expect_true("workflow_press_refused" %in% held$removed)
        dropped <- Filter(function(note) identical(note[[1L]], workflowDroppedText()), held$shown)
        expect_length(dropped, 1L)
        expect_false(dropped[[1L]][[2L]] %in% held$removed)
        # A picture drawn afterwards is not the step pressed again: the notice stays.
        held$runner$run(workflowPictureActions(action("lipid_final_pca")))
        held$active <- NULL
        held$delivered()
        expect_false(dropped[[1L]][[2L]] %in% held$removed)
        # Pressed again, and the step has run: the notice goes.
        held$runner$run(action("lipid_log2"))
        held$active <- NULL
        held$delivered()
        expect_true(dropped[[1L]][[2L]] %in% held$removed)
    })
})

test_that("the browser holds a double click until the page is idle and gives the button back as it was", {
    skip_if_no_e2e_browser()
    skip_on_cran()
    app_dir <- withr::local_tempdir()
    writeLines(c(
        sprintf("script <- %s", paste(deparse(pressGuardScript()), collapse = "\n")),
        "ui <- shiny::fluidPage(",
        "  shiny::tags$head(shiny::tags$script(shiny::HTML(script))),",
        "  shiny::tags$script(shiny::HTML(\"Shiny.addCustomMessageHandler('off', function(id) { document.getElementById(id).disabled = true; });\")),",
        "  shiny::actionButton('apply_filter', 'Apply'), shiny::actionButton('finalize_qc', 'Finalize'),",
        "  shiny::textOutput('runs'), shiny::textOutput('finals'))",
        "server <- function(input, output, session) {",
        "  shiny::observeEvent(input$apply_filter, Sys.sleep(3))",
        "  shiny::observeEvent(input$finalize_qc, { Sys.sleep(3); session$sendCustomMessage('off', 'finalize_qc') })",
        "  output$runs <- shiny::renderText(as.integer(input$apply_filter))",
        "  output$finals <- shiny::renderText(as.integer(input$finalize_qc))",
        "}",
        "shiny::shinyApp(ui, server)"), file.path(app_dir, "app.R"))
    app <- shinytest2::AppDriver$new(app_dir, name = "press-hold", load_timeout = 60000)
    withr::defer(app$stop())
    state <- function(id) app$get_js(sprintf(
        "(function(b){return [b.classList.contains('msr-pressed'), b.disabled].join()})(document.getElementById('%s'))", id))
    twice <- function(id) app$run_js(sprintf("var b = document.getElementById('%s'); b.click(); b.click(); true", id))
    idle <- function(id) app$wait_for_js(sprintf(
        "!document.getElementById('%s').classList.contains('msr-pressed')", id), timeout = 30000)
    app$wait_for_js("document.getElementById('runs').textContent === '0'", timeout = 20000)
    twice("apply_filter")
    expect_identical(state("apply_filter"), "true,false")
    idle("apply_filter")
    app$wait_for_js("document.getElementById('runs').textContent === '1'", timeout = 20000)
    expect_identical(state("apply_filter"), "false,false")
    app$run_js("document.getElementById('apply_filter').click(); true")
    idle("apply_filter")
    app$wait_for_js("document.getElementById('runs').textContent === '2'", timeout = 20000)
    # A button the server switched off while it was held stays off after the release.
    twice("finalize_qc")
    idle("finalize_qc")
    app$wait_for_js("document.getElementById('finals').textContent === '1'", timeout = 20000)
    expect_identical(state("finalize_qc"), "false,true")
})

test_that("proteomics Run differential abundance during a step says so before it looks at the data", {
    notices <- character()
    looked <- 0L
    testthat::local_mocked_bindings(showNotification = function(ui, ...) notices <<- c(notices, ui),
        removeNotification = function(...) NULL, .package = "shiny")
    testthat::local_mocked_bindings(installWorkflowManagedStep = function(...) list(active = function() NULL),
        workflowSessionApplication = function(session) TRUE, getDIAActiveManager = function() NULL,
        withDIAStateScope = function(manager, operation) operation(),
        protDaNoSamplesText = function(...) {
            looked <<- looked + 1L
            "No samples are left."
        })
    workflow_data <- shiny::reactiveValues(state_manager = list())
    server <- function(input, output, session) {
        runningStep(session)
        session$userData$workflow_omics_actions <- list(proteomics = list())
        da_server_run_analysis_handler(input, output, session, session$ns, shiny::reactiveValues(), workflow_data, list())
    }
    utils::capture.output(shiny::testServer(server, {
        session$setInputs(run_da_analysis = 1)
    }))
    expect_identical(notices, workflowBusyTexts()$step)
    expect_identical(looked, 0L)
})

test_that("a button is free again when its step ends, also when another button is pressed at once", {
    skip_if_no_e2e_browser()
    skip_on_cran()
    app_dir <- withr::local_tempdir()
    writeLines(c(
        sprintf("script <- %s", paste(deparse(pressGuardScript()), collapse = "\n")),
        "ui <- shiny::fluidPage(shiny::tags$head(shiny::tags$script(shiny::HTML(script))),",
        "  shiny::actionButton('copy_to_publication', 'Copy'), shiny::actionButton('generate_report', 'Report'),",
        "  shiny::textOutput('copies'), shiny::textOutput('reports'))",
        "server <- function(input, output, session) {",
        "  shiny::observeEvent(input$copy_to_publication, Sys.sleep(1))",
        "  shiny::observeEvent(input$generate_report, Sys.sleep(1))",
        "  output$copies <- shiny::renderText(as.integer(input$copy_to_publication))",
        "  output$reports <- shiny::renderText(as.integer(input$generate_report))",
        "}",
        "shiny::shinyApp(ui, server)"), file.path(app_dir, "app.R"))
    app <- shinytest2::AppDriver$new(app_dir, name = "press-next", load_timeout = 60000)
    withr::defer(app$stop())
    app$wait_for_js("document.getElementById('copies').textContent === '0'", timeout = 20000)
    # Each next press is made the moment the step before it has written its result.
    app$run_js(paste0("var when = function(id, text, button) { var o = document.getElementById(id);",
        "new MutationObserver(function(_, seen) { if (o.textContent === text) { seen.disconnect();",
        "setTimeout(function() { document.getElementById(button).click(); }, 20); } }).observe(o, {childList: true, subtree: true}); };",
        "when('copies', '1', 'generate_report'); when('reports', '1', 'copy_to_publication');",
        "document.getElementById('copy_to_publication').click(); true"))
    app$wait_for_js("document.getElementById('copies').textContent === '2'", timeout = 15000)
    expect_identical(app$get_js("document.getElementById('copies').textContent"), "2")
})

test_that("two clicks or two Enter presses give one action, and the next button starts at once", {
    skip_if_no_e2e_browser()
    skip_on_cran()
    app_dir <- withr::local_tempdir()
    writeLines(c(
        sprintf("script <- %s", paste(deparse(pressGuardScript()), collapse = "\n")),
        sprintf("append <- %s", paste(deparse(appendOmicsDesignContrast), collapse = "\n")),
        "button <- function(id) shiny::actionButton(id, id)",
        "ids <- c('revert_filter', 'save_results', 'apply_filter', 'apply_log2', 'add_contrast', 'copy_to_publication',",
        "  'generate_report')",
        "ui <- shiny::fluidPage(shiny::tags$head(shiny::tags$script(shiny::HTML(script))), lapply(ids, button),",
        "  lapply(paste0(ids, '_n'), shiny::textOutput), shiny::textOutput('rows'))",
        "server <- function(input, output, session) {",
        "  contrasts <- shiny::reactiveVal(data.frame(contrast_name = character(), numerator = character(),",
        "    denominator = character()))",
        "  shiny::observeEvent(input$revert_filter, NULL)",
        "  shiny::observeEvent(input$save_results, Sys.sleep(0.2))",
        "  shiny::observeEvent(input$apply_filter, Sys.sleep(1))",
        "  shiny::observeEvent(input$apply_log2, later::later(function() NULL, 1)) # handed on: idle at once",
        "  shiny::observeEvent(input$add_contrast, contrasts(append(contrasts(), 'KO', 'WT')))",
        "  shiny::observeEvent(input$copy_to_publication, Sys.sleep(0.2))",
        "  shiny::observeEvent(input$generate_report, Sys.sleep(1))",
        "  lapply(ids, function(id) output[[paste0(id, '_n')]] <- shiny::renderText(as.integer(input[[id]])))",
        "  output$rows <- shiny::renderText(nrow(contrasts()))",
        "}",
        "shiny::shinyApp(ui, server)"), file.path(app_dir, "app.R"))
    app <- shinytest2::AppDriver$new(app_dir, name = "press-twice", load_timeout = 60000)
    withr::defer(app$stop())
    app$wait_for_js("document.getElementById('rows').textContent === '0'", timeout = 20000)
    count <- function(id) as.integer(app$get_js(sprintf("document.getElementById('%s_n').textContent", id)))
    settle <- function() {
        Sys.sleep(2)
        app$wait_for_js(paste("!document.querySelector('.msr-pressed') &&",
            "!document.documentElement.classList.contains('shiny-busy')"), timeout = 30000)
        Sys.sleep(0.5)
    }
    steps <- c("revert_filter", "save_results", "apply_filter", "apply_log2")
    for (gap in c(50L, 150L, 300L)) for (id in steps) {
        before <- count(id)
        app$run_js(sprintf(paste0("var b = document.getElementById('%s'); b.click();",
            "setTimeout(function() { b.click(); }, %d); true"), id, gap))
        settle()
        expect_identical(count(id) - before, 1L, label = sprintf("actions of %s, clicks %d ms apart", id, gap))
    }
    # Add Contrast is not held: both clicks arrive, and one comparison is listed.
    app$run_js(paste0("var b = document.getElementById('add_contrast'); b.click();",
        "setTimeout(function() { b.click(); }, 150); true"))
    settle()
    expect_identical(app$get_js("document.getElementById('rows').textContent"), "1")
    keys <- app$get_chromote_session()$Input
    enter <- function() {
        keys$dispatchKeyEvent(type = "keyDown", key = "Enter", code = "Enter", windowsVirtualKeyCode = 13L, text = "\r")
        keys$dispatchKeyEvent(type = "keyUp", key = "Enter", code = "Enter", windowsVirtualKeyCode = 13L)
    }
    for (id in steps) {
        before <- count(id)
        app$run_js(sprintf("document.getElementById('%s').focus(); true", id))
        enter()
        Sys.sleep(0.15)
        enter()
        settle()
        expect_identical(count(id) - before, 1L, label = paste("actions of", id, "after Enter twice"))
    }
    # The other button is pressed 20 ms after the first step has written its result, in both orders.
    for (pair in list(c("copy_to_publication", "generate_report"), c("generate_report", "copy_to_publication"))) {
        before <- c(count(pair[1L]), count(pair[2L]))
        app$run_js(sprintf(paste0("var o = document.getElementById('%1$s_n'), was = o.textContent;",
            "new MutationObserver(function(_, seen) { if (o.textContent !== was) { seen.disconnect();",
            "setTimeout(function() { document.getElementById('%2$s').click(); }, 20); } })",
            ".observe(o, {childList: true, subtree: true}); document.getElementById('%1$s').click(); true"),
            pair[1L], pair[2L]))
        settle()
        expect_identical(c(count(pair[1L]), count(pair[2L])) - before, c(1L, 1L), label = paste(pair, collapse = " then "))
    }
})

test_that("a button stays held as long as the application reports its step as running, and is never left held", {
    skip_if_no_e2e_browser()
    skip_on_cran()
    app_dir <- withr::local_tempdir()
    writeLines(c(
        sprintf("script <- %s", paste(deparse(pressGuardScript()), collapse = "\n")),
        sprintf("desktop <- %s", paste(deparse(desktopShellScript()), collapse = "\n")),
        # The page's timers run five times faster, so that any time limit counted by them passes within the test.
        "fast <- 'var si = window.setInterval; window.setInterval = function(f, ms) { return si(f, ms / 5); };'",
        "button <- function(id) shiny::actionButton(id, id)",
        "ids <- c('skip_correlation_filter', 'export_session', 'run_normalization', 'copy_to_publication')",
        "ui <- shiny::fluidPage(shiny::tags$head(shiny::tags$script(shiny::HTML(desktop)),",
        "  shiny::tags$script(shiny::HTML(fast)), shiny::tags$script(shiny::HTML(script))),",
        "  lapply(ids, button), lapply(paste0(ids, '_n'), shiny::textOutput))",
        "server <- function(input, output, session) {",
        "  lapply(ids, function(id) output[[paste0(id, '_n')]] <- shiny::renderText(as.integer(input[[id]])))",
        "  say <- function(id, running) session$sendCustomMessage('msr-step', list(id = id, running = running))",
        "  # A background task: started, then silent until it ends.",
        "  shiny::observeEvent(input$skip_correlation_filter, {",
        "    say('task', TRUE); later::later(function() say('task', FALSE), 28)",
        "  })",
        "  # A worker step as the runner follows it: the application is idle between its polls.",
        "  step <- shiny::reactiveVal(NULL)",
        "  shiny::observeEvent(input$copy_to_publication, { say('polled', TRUE); step(Sys.time() + 4) })",
        "  shiny::observe({",
        "    end <- step()",
        "    if (is.null(end)) return()",
        "    if (Sys.time() < end) return(shiny::invalidateLater(200, session))",
        "    say('polled', FALSE); step(NULL)",
        "  })",
        "  shiny::observeEvent(input$export_session, shiny::showNotification('refused'))",
        "  shiny::observeEvent(input$run_normalization, say('lost', TRUE)) # never reported as ended",
        "}",
        "shiny::shinyApp(ui, server)"), file.path(app_dir, "app.R"))
    app <- shinytest2::AppDriver$new(app_dir, name = "press-worker", load_timeout = 60000)
    withr::defer(app$stop())
    app$wait_for_js("document.getElementById('copy_to_publication_n').textContent === '0'", timeout = 20000)
    count <- function(id) as.integer(app$get_js(sprintf("document.getElementById('%s_n').textContent", id)))
    held <- function(id) app$get_js(sprintf("document.getElementById('%s').classList.contains('msr-pressed')", id))
    press <- function(id) app$run_js(sprintf("document.getElementById('%s').click(); true", id))
    free <- function(id, timeout) app$wait_for_js(
        sprintf("!document.getElementById('%s').classList.contains('msr-pressed')", id), timeout = timeout)

    press("skip_correlation_filter")
    Sys.sleep(1.5)
    expect_true(held("skip_correlation_filter"), label = "held 1.5 s into a silent step")
    press("skip_correlation_filter")
    # Another button's refused press during the step is given back without waiting for the step.
    press("export_session")
    Sys.sleep(1.2)
    expect_false(held("export_session"), label = "a refused press while another step runs")
    Sys.sleep(23.5) # 26 s: past two minutes of the page's fast timers
    expect_true(held("skip_correlation_filter"), label = "still held near the end of the long step")
    press("skip_correlation_filter")
    free("skip_correlation_filter", 15000)
    expect_identical(count("skip_correlation_filter"), 1L)

    press("copy_to_publication")
    Sys.sleep(1.5)
    expect_true(held("copy_to_publication"), label = "held 1.5 s into a polled step")
    press("copy_to_publication")
    free("copy_to_publication", 15000)
    expect_identical(count("copy_to_publication"), 1L)

    # A step whose end never arrives holds its button until the connection is lost.
    press("run_normalization")
    Sys.sleep(2)
    expect_true(held("run_normalization"))
    app$run_js("Shiny.shinyapp.$socket.close(); true")
    free("run_normalization", 10000)
    succeed()
})

test_that("a background task that dies is reported as ended", {
    sent <- list()
    session <- list(sendCustomMessage = function(type, message) sent[[length(sent) + 1L]] <<- message$running)
    task <- list(dir = "task", is_alive = function() FALSE, collect = function() stop("the worker died"))
    shiny::withReactiveDomain(session, backgroundTaskPromise(task))
    expect_identical(sent, list(TRUE, FALSE))
})

# The server's idle that ends a hold may be an unrelated one, just after the click: the step it starts then keeps the
# button held. The unrelated idle is made on the page, so that it falls in the same place every time.
test_that("an unrelated idle just after the click does not give the button back while its step starts or runs", {
    skip_if_no_e2e_browser()
    skip_on_cran()
    app_dir <- withr::local_tempdir()
    writeLines(c(
        sprintf("script <- %s", paste(deparse(pressGuardScript()), collapse = "\n")),
        sprintf("desktop <- %s", paste(deparse(desktopShellScript()), collapse = "\n")),
        "button <- function(id) shiny::actionButton(id, id)",
        "ids <- c('copy_to_publication', 'generate_report', 'save_results')",
        "ui <- shiny::fluidPage(shiny::tags$head(shiny::tags$script(shiny::HTML(desktop)),",
        "  shiny::tags$script(shiny::HTML(script))), lapply(c(ids, 'other'), button),",
        "  lapply(paste0(ids, '_n'), shiny::textOutput))",
        "server <- function(input, output, session) {",
        "  lapply(ids, function(id) output[[paste0(id, '_n')]] <- shiny::renderText(as.integer(input[[id]])))",
        "  say <- function(running) session$sendCustomMessage('msr-step', list(id = 'polled', running = running))",
        "  # A worker step: the application is idle between its polls.",
        "  step <- shiny::reactiveVal(NULL)",
        "  shiny::observeEvent(input$copy_to_publication, { Sys.sleep(0.2); say(TRUE); step(Sys.time() + 4) })",
        "  shiny::observe({",
        "    end <- step()",
        "    if (is.null(end)) return()",
        "    if (Sys.time() < end) return(shiny::invalidateLater(200, session))",
        "    say(FALSE); step(NULL)",
        "  })",
        "  # A step in the application's own process, started only after other work is done.",
        "  shiny::observeEvent(input$other, Sys.sleep(1))",
        "  shiny::observeEvent(input$generate_report, Sys.sleep(3))",
        "  shiny::observeEvent(input$save_results, NULL) # starts nothing",
        "}",
        "shiny::shinyApp(ui, server)"), file.path(app_dir, "app.R"))
    app <- shinytest2::AppDriver$new(app_dir, name = "press-unrelated-idle", load_timeout = 60000)
    withr::defer(app$stop())
    app$wait_for_js("document.getElementById('save_results_n').textContent === '0'", timeout = 20000)
    app$wait_for_js("!document.documentElement.classList.contains('shiny-busy')", timeout = 20000)
    count <- function(id) as.integer(app$get_js(sprintf("document.getElementById('%s_n').textContent", id)))
    held <- function(id) app$get_js(sprintf("document.getElementById('%s').classList.contains('msr-pressed')", id))
    press <- function(id) app$run_js(sprintf("document.getElementById('%s').click(); true", id))
    pressBeforeIdle <- function(id, first = "") app$run_js(sprintf(paste0("%s document.getElementById('%s').click();",
        "jQuery(document).trigger('shiny:busy'); jQuery(document).trigger('shiny:idle'); true"), first, id))
    free <- function(id, timeout) app$wait_for_js(
        sprintf("!document.getElementById('%s').classList.contains('msr-pressed')", id), timeout = timeout)

    for (case in list(list(id = "copy_to_publication", first = ""),
            list(id = "generate_report", first = "document.getElementById('other').click();"))) {
        pressBeforeIdle(case$id, case$first)
        Sys.sleep(1.8)
        expect_true(held(case$id), label = paste("held while the step of", case$id, "runs"))
        press(case$id)
        free(case$id, 20000)
        Sys.sleep(1)
        expect_identical(count(case$id), 1L, label = paste("actions of", case$id))
    }
    pressBeforeIdle("save_results")
    free("save_results", 5000)
    expect_identical(count("save_results"), 1L)
})
