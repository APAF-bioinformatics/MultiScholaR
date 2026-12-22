# KIT-279 (VAL-346, VAL-359; AUDIT-KIT-279-plan-20261126 and its Re-check 1): on label-free, TMT and DIA the analysis
# record, the study parameters and the history list only the steps that produced the current table, and a Quality
# Control step that is already applied to the table is refused. The classic fixture and its clicks are
# test-kit248-correlation-skip-record.R's (a native owner of the route's workflow type, the "small" recipe committed as
# `protein_replicate_filtered`) and test-kit206-prot-norm-export-guard.R's (the Quality Control change and the DA's
# re-commit on the native DIA owner of helper-prot-norm-core.R); the managed clicks are test-prot-norm-core.R's W2
# functions; the managed Quality Control sub-tab harness is test-prot-norm-input-current.R's. All copied under the prefix
# k279 and never sourced. The texts are drafts for the owner's wording pass (VAL-41); the tests assert them as drafts.
# Each row that fails on the old code fails BY VALUE (a history, a record, a class or a text).

k279Quiet <- function(code) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(code)))
    value
}
k279Noop <- function(...) invisible(NULL)
k279Aesthetics <- function() list(color_var = "group", shape_var = NULL)
k279Settings <- function(mode, norm_method = "quantile") list(norm_method = norm_method, ruv_mode = mode, auto_percentage_min = NULL,
    auto_percentage_max = NULL, separation_metric = NULL, k_penalty_weight = NULL, adaptive_k_penalty = NULL,
    ruv_percentage = 50, ruv_k = 1, color_variable = "group", shape_variable = NULL)
k279Error <- function(code) tryCatch({
    force(code)
    NULL
}, error = function(e) e)

# ---- the texts (drafts, VAL-41) ----

# A12: a plain notice that names the step, the current step and the number of undo presses.
k279AppliedText <- function(history, state = "protein_intensity_filtered") {
    titles <- c(protein_intensity_filtered = "Protein Intensity Filter", duplicates_removed = "Duplicate Removal")
    presses <- length(history) - match(state, history) + 1L
    paste0(titles[[state]], " is already done; its result is on its tab. The table is now at: ",
        titles[[history[[length(history)]]]], ". To redo it, press \"Undo last step\" ", presses,
        if (presses == 1L) " time" else " times", ", then apply it and the later steps again.")
}
k279TextQc <- paste0("quality-control steps cannot be applied to a table that has already been normalised. To change ",
    "quality control, press \"Undo last step\" in this tab until the step before the one you want to change is current, then apply ",
    "that step and the later steps again, and press \"Run Normalization & RUV\" again.")
k279TextRun <- paste0("this normalisation would start from a table that has already been normalised (quality-control ",
    "steps were applied after normalisation, or the project recorded a normalised table as its starting table), so it ",
    "cannot be normalised again. In the Quality Control tab press \"Undo last step\" until the step before the one you want to ",
    "change is current, apply that step and the later steps again, then press \"Run Normalization & RUV\" again.")

# ---- the classic owner of the route (test-kit248's) ----

k279Cache <- new.env(parent = emptyenv())
k279Protein <- function() {
    if (is.null(k279Cache$protein)) k279Cache$protein <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small"))
    k279Cache$protein
}
k279Kit <- function() {
    if (is.null(k279Cache$kit)) {
        kit <- new.env(parent = globalenv())
        sys.source(file.path(testthat::test_path("..", ".."), "tools", "profiling", "workflow_kit.R"), kit)
        k279Cache$kit <- kit
    }
    k279Cache$kit
}
k279Paths <- function(root) {
    paths <- list(source_dir = file.path(root, "scripts", "proteomics"),
        protein_qc_dir = file.path(root, "results", "proteomics", "protein_qc"),
        peptide_qc_dir = file.path(root, "results", "proteomics", "peptide_qc"),
        da_output_dir = file.path(root, "results", "proteomics", "da"))
    paths$publication_graphs_dir <- file.path(root, "results", "proteomics", "publication_graphs")
    paths$time_dir <- file.path(paths$publication_graphs_dir, "filtering_qc")
    for (path in unlist(paths)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
    paths
}
k279Owner <- function(route, envir = parent.frame()) {
    withr::local_options(multischolar.dia_native_sessions = TRUE, multischolar.capture_test_checkpoints = FALSE,
        .local_envir = envir)
    root <- withr::local_tempdir(.local_envir = envir)
    paths <- k279Paths(root)
    manager <- newDIAStateAdapter(newWorkflowEntityStore(paths$source_dir, paste0("k279-", tolower(route)), route),
        WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager), envir = envir)
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType(route)
    manager$.context$experiment_paths <- paths
    workflow <- list2env(list(state_manager = manager, qc_params = list(protein_qc = list()), config_list = list()))
    fixture <- list(root = root, paths = paths, workflow = workflow, manager = manager, route = route)
    setDIAStepProvenance(manager, "design_builder")
    original <- k279Protein()
    workflow$design_matrix <- original@design_matrix
    workflow$config_list <- original@args
    k279Quiet(manager$saveState("protein_replicate_filtered", original, list(), "fixture"))
    fixture
}

k279Click <- function(fixture, norm, mode, norm_method = "quantile") k279Quiet(runDIAReferenceNormalization(k279Settings(mode, norm_method), fixture$workflow, norm,
    fixture$paths, "proteomics", "core", k279Noop, k279Noop, function() "group"))
k279Correlation <- function(fixture, norm, threshold = 0.5) k279Quiet(runDIAReferenceCorrelation(fixture$workflow, norm,
    fixture$paths, threshold, FALSE, "proteomics", "core", function() "group", k279Aesthetics))

k279Scope <- function(fixture, code) withDIAStateScope(fixture$manager, code)
k279History <- function(fixture) diaStateHistory(fixture$manager)
k279Tail <- function(fixture, n = 1L) utils::tail(k279History(fixture), n)
k279Revert <- function(fixture, state) k279Scope(fixture, function() selectDIAStateReference(fixture$manager, state))
k279Head <- function(fixture) k279Scope(fixture, function() getDIAStateReference(fixture$manager))

#' The history planted as an earlier build wrote it (the states stay in the store); the head optionally moved.
k279Plant <- function(fixture, history, current = NULL, provenance = NULL) {
    context <- fixture$manager$.context
    snapshot <- context$snapshot
    snapshot$state_history <- as.list(history)
    # the step-provenance entry a commit cut with the history, restored (else the record lists the state as `legacy`)
    for (state in names(provenance)) snapshot$step_provenance[[state]] <- provenance[[state]]
    if (!is.null(current)) snapshot$current_state <- current
    withDIAStateScope(fixture$manager, function() publishDIAStateHead(context, snapshot))
    invisible(NULL)
}

k279Record <- function(fixture) {
    json <- file.path(fixture$root, paste0("analysis_record_", length(list.files(fixture$root, "^analysis_record_")), ".json"))
    k279Quiet(writeWorkflowAnalysisRecord(fixture$manager, json))
    jsonlite::read_json(json, simplifyVector = FALSE)
}
k279RecordStates <- function(record) vapply(record$steps, function(step) step$state, "")

#' The header lines of the study parameters' steps (`[n. state: operation]`).
k279StudyHeaders <- function(fixture) {
    study <- withr::local_tempdir()
    k279Quiet(createWorkflowArgsFromConfig("k279", source_dir_path = study,
        final_s4_object = getDIAStateReference(fixture$manager),
        workflow_data = list(state_manager = fixture$manager, config_list = list())))
    grep("^\\[[0-9]+\\. ", readLines(file.path(study, "study_parameters.txt")), value = TRUE)
}
k279Listed <- function(headers, states) sum(vapply(states, function(state) sum(grepl(paste0("^\\[[0-9]+\\. ", state, ":"), headers)), 1L))

#' One expectation of the record and the study parameters: the listed normalisation states and the correlation.
k279ExpectListed <- function(fixture, normalisation, correlation, info) {
    states <- k279RecordStates(k279Record(fixture))
    headers <- k279StudyHeaders(fixture)
    expect_identical(sort(intersect(states, c("normalized", "ruv_corrected"))), sort(normalisation), info = paste(info, "record"))
    expect_identical("correlation_filtered" %in% states, correlation, info = paste(info, "record correlation"))
    expect_identical(sort(unique(c(if (k279Listed(headers, "normalized")) "normalized",
        if (k279Listed(headers, "ruv_corrected")) "ruv_corrected"))), sort(normalisation), info = paste(info, "study"))
    expect_identical(k279Listed(headers, c("normalized", "ruv_corrected")), length(normalisation), info = paste(info, "study count"))
    expect_identical(k279Listed(headers, "correlation_filtered") > 0L, correlation, info = paste(info, "study correlation"))
}

k279Routes <- c("DIA", "LFQ", "TMT")

# ---- N1 to N5: the classic normalisation tab ----

test_that("KIT-279 N1: RUV, Skip run, RUV again leaves the RUV run as the only normalisation step (DIA, LFQ, TMT)", {
    for (route in k279Routes) {
        fixture <- k279Owner(route)
        norm <- new.env(parent = emptyenv())
        for (mode in c("manual", "skip", "manual")) k279Click(fixture, norm, mode)
        expect_identical(k279Tail(fixture), "ruv_corrected", info = route)
        expect_false("normalized" %in% k279History(fixture), info = route)
        k279ExpectListed(fixture, "ruv_corrected", FALSE, route)
    }
})

test_that("KIT-279 N2: Skip run, RUV, Skip run again leaves the skip run as the only normalisation step (DIA, LFQ, TMT)", {
    for (route in k279Routes) {
        fixture <- k279Owner(route)
        norm <- new.env(parent = emptyenv())
        for (mode in c("skip", "manual", "skip")) k279Click(fixture, norm, mode)
        expect_identical(k279Tail(fixture), "normalized", info = route)
        expect_false("ruv_corrected" %in% k279History(fixture), info = route)
        k279ExpectListed(fixture, "normalized", FALSE, route)
    }
})

test_that("KIT-279 N3: RUV, correlation filter, RUV again leaves no correlation step (DIA, LFQ, TMT)", {
    for (route in k279Routes) {
        fixture <- k279Owner(route)
        norm <- new.env(parent = emptyenv())
        k279Click(fixture, norm, "manual")
        k279Correlation(fixture, norm)
        expect_identical(k279Tail(fixture), "correlation_filtered", info = route)
        k279Click(fixture, norm, "manual")
        expect_identical(k279Tail(fixture), "ruv_corrected", info = route)
        expect_false("correlation_filtered" %in% k279History(fixture), info = route)
        k279ExpectListed(fixture, "ruv_corrected", FALSE, route)
    }
})

test_that("KIT-279 N4: Skip run, correlation filter, Skip run again leaves no correlation step (DIA, LFQ, TMT)", {
    for (route in k279Routes) {
        fixture <- k279Owner(route)
        norm <- new.env(parent = emptyenv())
        k279Click(fixture, norm, "skip")
        k279Correlation(fixture, norm)
        k279Click(fixture, norm, "skip")
        expect_identical(k279Tail(fixture), "normalized", info = route)
        expect_false("correlation_filtered" %in% k279History(fixture), info = route)
        k279ExpectListed(fixture, "normalized", FALSE, route)
    }
})

test_that("KIT-279 N5: Skip run, then RUV leaves the RUV run alone; the correlation filter then follows it", {
    for (route in k279Routes) {
        fixture <- k279Owner(route)
        norm <- new.env(parent = emptyenv())
        k279Click(fixture, norm, "skip")
        k279Click(fixture, norm, "manual")
        expect_identical(k279Tail(fixture), "ruv_corrected", info = route)
        expect_false("normalized" %in% k279History(fixture), info = route)
        k279ExpectListed(fixture, "ruv_corrected", FALSE, route)
        k279Correlation(fixture, norm)
        expect_identical(k279Tail(fixture, 2L), c("ruv_corrected", "correlation_filtered"), info = route)
        k279ExpectListed(fixture, "ruv_corrected", TRUE, route)
    }
})

# ---- N3 managed: the worker's acceptance commits through the same function ----

k279W2Mocks <- function(env = parent.frame()) {
    testthat::local_mocked_bindings(workflowExecutionBuildIdentity = function() strrep("f", 64),
        finishWorkflowExecutionJob = function(owner, status) { owner$job <- NULL; list(status = status) },
        .package = "MultiScholaR", .env = env)
}

#' The managed clicks of test-prot-norm-core.R's W2 (normalisation, then the correlation on the normalisation's final).
k279ManagedClicks <- function(fixture) {
    norm <- new.env(parent = emptyenv())
    manager <- fixture$manager
    controller <- omicsWorkerController(list(owner = manager))
    dispatch <- function(operation, parameters, input, state_name = NULL) {
        context <- if (!is.null(state_name)) list(state_name = state_name, config = list(), description = "dispatch")
        protNormW2Dispatch(fixture, controller, operation, parameters, input, context)
    }
    list(norm = norm,
        normalization = function(mode) {
            settings <- k279Settings(mode)
            request <- withDIAStateScope(manager, function() {
                assertDIAExportReady(manager, allow_action = "normalization")
                diaNormalizationRequest(manager, settings, norm, "group")
            })
            result <- dispatch("normalization-ruv", request$parameters, request$source,
                if (identical(mode, "skip")) "normalized" else "ruv_corrected")
            k279Quiet(withDIAStateScope(manager, function() publishDIAReferenceNormalization(manager, settings,
                result[c("value", "reference")], fixture$workflow, norm, fixture$paths, "proteomics", "core", k279Noop, k279Noop)))
        },
        correlation = function(threshold) {
            source <- withDIAStateScope(manager, function() {
                assertDIAExportReady(manager, allow_action = "correlation")
                diaCorrelationSource(manager, norm)
            })
            pairs <- dispatch("pearson-pairs", diaPearsonPairsParameters("group"), source)
            selection <- dispatch("pearson-selection", list(pairs = pairs$reference$entity_id, threshold = threshold),
                source, "correlation_filtered")
            k279Quiet(withDIAStateScope(manager, function() publishDIAReferenceCorrelation(manager, list(pairs = pairs$reference,
                final = selection$value), fixture$workflow, norm, fixture$paths, threshold, FALSE, "proteomics", "core",
                k279Aesthetics)))
        })
}

test_that("KIT-279 N3 (managed): RUV, correlation filter, RUV again through the worker leaves no correlation step", {
    skip_if_not(workflowOwnerCapable())
    k279W2Mocks()
    fixture <- protNormCoreOwner()
    clicks <- k279ManagedClicks(fixture)
    clicks$normalization("manual")
    clicks$correlation(0.5)
    expect_identical(fixture$manager$current_state, "correlation_filtered")
    clicks$normalization("manual")
    expect_identical(k279Tail(fixture), "ruv_corrected")
    expect_false("correlation_filtered" %in% k279History(fixture))
    clicks$normalization("skip")
    expect_identical(k279Tail(fixture), "normalized")
    expect_false("ruv_corrected" %in% k279History(fixture))
})

# ---- N12: Revert after two runs ----

test_that("KIT-279 N12: Revert after a skip run and a RUV run lands on the QC table; the skip run is run again from its saved result", {
    fixture <- k279Owner("DIA")
    norm <- new.env(parent = emptyenv())
    k279Click(fixture, norm, "skip")
    k279Click(fixture, norm, "manual")
    history <- k279History(fixture)
    previous <- history[[length(history) - 1L]]
    expect_identical(previous, "protein_replicate_filtered")
    expect_error(k279Revert(fixture, "normalized"), class = "saved_entity_scope")
    expect_false(is.null(k279Scope(fixture, function() getDIAStateReference(fixture$manager, "normalized"))))
    k279Revert(fixture, previous)
    expect_identical(fixture$manager$current_state, "protein_replicate_filtered")
    k279Click(fixture, norm, "skip")
    expect_identical(k279Tail(fixture), "normalized")
})

# ---- N9 and N10: the replay and the older histories ----

k279Replay <- function(fixture, record, envir = parent.frame()) {
    copy <- withr::local_tempdir(.local_envir = envir)
    stopifnot(system2("cp", c("-a", file.path(fixture$paths$source_dir, "."), copy)) == 0L)
    states <- vapply(record$steps, function(step) step$state, "")
    operations <- vapply(record$steps, function(step) step$operation, "")
    preconditions <- states[seq_len(sum(cumprod(operations %in% c("import", "design_builder"))))]
    api <- function(name) get(name, asNamespace("MultiScholaR"))
    prepared <- k279Kit()$kitPrepareReplayProject(copy, preconditions, api)
    paths <- k279Paths(withr::local_tempdir(.local_envir = envir))
    scratch <- withr::local_tempdir(.local_envir = envir)
    error <- tryCatch({
        k279Quiet(replayWorkflowAnalysisRecord(record, prepared, character(), paths, scratch))
        NULL
    }, error = function(e) e)
    if (!is.null(error)) return(list(error = error))
    identity <- readSavedStoreIdentity(file.path(prepared, ".workflow-entities", "store.json"))
    reopened <- newDIAStateAdapter(newWorkflowEntityStore(prepared, identity$project_id, identity$workflow_id), reopen = TRUE)
    withr::defer(closeDIAStateAdapter(reopened), envir = envir)
    list(error = NULL, manager = reopened)
}
k279Table <- function(manager, state) withWorkflowStateScope(manager, function() {
    object <- resolveDIAStateValue(manager$.context, manager$.context$snapshot$states[[state]])$data
    if (!isS4(object)) object <- rebuildDIACheckpointObject(manager$.context, object, TRUE, list())
    object@protein_quant_table
})

test_that("KIT-279 N9: a record of one run, and an older in-order two-run record, replay to the live table", {
    fixture <- k279Owner("DIA")
    norm <- new.env(parent = emptyenv())
    k279Click(fixture, norm, "skip", "quantile")
    # the entry of the skip run, kept before the RUV run's commit cuts it (VAL-54 correction of the test's construction)
    skip_provenance <- list(normalized = fixture$manager$.context$snapshot$step_provenance$normalized)
    expect_false(is.null(skip_provenance$normalized))
    # a second method, so that a replay of the RUV run on the skip run's output differs from the live table
    k279Click(fixture, norm, "manual", "cyclicloess")
    one <- k279Replay(fixture, k279Record(fixture))
    expect_null(one$error)
    if (is.null(one$error)) expect_equal(k279Table(one$manager, "ruv_corrected"), k279Table(fixture$manager, "ruv_corrected"),
        tolerance = 1e-8)
    # An older in-order record: `normalized`, `ruv_corrected`, `correlation_filtered` (KIT-206's own sequence).
    k279Correlation(fixture, norm)
    history <- k279History(fixture)
    expect_false("normalized" %in% history)
    k279Plant(fixture, append(history, "normalized", after = match("ruv_corrected", history) - 1L),
        provenance = skip_provenance)
    older <- k279Record(fixture)
    expect_identical(intersect(k279RecordStates(older), c("normalized", "ruv_corrected")), c("normalized", "ruv_corrected"))
    two <- k279Replay(fixture, older)
    expect_null(two$error)
    if (is.null(two$error)) expect_equal(k279Table(two$manager, "correlation_filtered"),
        k279Table(fixture$manager, "correlation_filtered"), tolerance = 1e-8)
})

k279Da <- function(fixture) k279Quiet(k279Scope(fixture, function() commitDIADaArguments(fixture$manager,
    list(da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, formula_string = "~ 0 + group"), fixture$workflow,
    data.frame(contrasts = "groupB-groupA", full_format = "B_vs_A=groupB-groupA", stringsAsFactors = FALSE), "Protein.Ids")))

test_that("KIT-279 N10: an older history opens and records as before; the next DA that commits on a normalisation head heals it", {
    fixture <- k279Owner("DIA")
    norm <- new.env(parent = emptyenv())
    k279Click(fixture, norm, "manual")
    k279Correlation(fixture, norm)
    history <- k279History(fixture)
    # RUV, correlation filter, RUV again, as an earlier build left it: `ruv_corrected`, `correlation_filtered`, head the RUV run.
    k279Plant(fixture, history, current = "ruv_corrected")
    expect_identical(k279History(fixture), history)
    expect_true("correlation_filtered" %in% k279RecordStates(k279Record(fixture)))
    k279Da(fixture)
    expect_identical(k279Tail(fixture), "ruv_corrected")
    expect_false("correlation_filtered" %in% k279History(fixture))
    # Head `correlation_filtered` after an earlier `normalized`: the DA's re-commit removes nothing (the stated limit).
    fixture <- k279Owner("DIA")
    norm <- new.env(parent = emptyenv())
    k279Click(fixture, norm, "skip")
    k279Click(fixture, norm, "manual")
    k279Correlation(fixture, norm)
    history <- k279History(fixture)
    older <- append(history, "normalized", after = match("ruv_corrected", history) - 1L)
    k279Plant(fixture, older)
    k279Da(fixture)
    expect_identical(k279History(fixture), older)
})

# ---- the Quality Control guard (the protein steps on the native DIA owner of helper-prot-norm-core.R) ----

k279QcParameters <- list(strict_mode = FALSE, min_reps_per_group = 2, min_groups = 2, proteins_intensity_cutoff_percentile = 10)

#' The Protein Intensity Filter on the head through its kernel, committed as the step commits it and its display
#' published (outputs complete), as test-kit206's QC change.
k279QcFirst <- function(fixture) {
    manager <- fixture$manager
    rlang::local_bindings(filtering_progress = methods::new("FilteringProgress"), .env = .GlobalEnv)
    grDevices::pdf(NULL)
    device <- grDevices::dev.cur()
    on.exit(if (device %in% grDevices::dev.list()) grDevices::dev.off(device), add = TRUE)
    before <- k279Scope(fixture, function() readDIAStateMetadata(manager, getDIAStateReference(manager))$data$dimensions$rows)
    k279Quiet(k279Scope(fixture, function() {
        value <- withr::with_options(list(MultiScholaR.missing_filter_threshold_rule = "missing"),
            computeDIAReferenceProteinIntensityFilter(manager, getDIAStateReference(manager), k279QcParameters))
        if (identical(as.integer(value$protein_count), as.integer(before))) {
            object <- manager$getState()
            object@protein_quant_table <- object@protein_quant_table[-1L, , drop = FALSE]
            manager$saveState("protein_intensity_filtered", object, list(), "qc change")
            return(invisible(NULL))
        }
        result <- finishDIAReferenceProteinStep(fixture$workflow, value, publish = FALSE)
        publishDIAProteinProgress(result, "11_protein_intensity_filtered", "proteomics", "core", updateProteinFiltering)
        invisible(NULL)
    }))
    expect_identical(manager$current_state, "protein_intensity_filtered")
    getDIAStateReference(manager)
}

k279QcSteps <- function(fixture) list(
    intensity = function() runProteinIntensityFilterApplyStep(fixture$workflow, FALSE, 2, 2, 10),
    duplicates = function() runProteinDuplicateRemovalStep(fixture$workflow, "mean"),
    cleanup = function() runProteinAccessionCleanupStep(fixture$workflow, ";", "mean"))

k279ExpectRefused <- function(fixture, step, title, info) {
    head <- k279Head(fixture)
    history <- k279History(fixture)
    error <- k279Error(k279Quiet(k279Scope(fixture, step)))
    expect_s3_class(error, "prot_qc_step_applied")
    if (inherits(error, "prot_qc_step_applied")) expect_identical(conditionMessage(error), k279AppliedText(history), info = info)
    expect_identical(k279Head(fixture), head, info = info)
    expect_identical(k279History(fixture), history, info = info)
}

test_that("KIT-279 N6: the protein intensity filter's Apply pressed again at its own head, outputs complete, is refused", {
    fixture <- protNormCoreOwner()
    k279QcFirst(fixture)
    k279ExpectRefused(fixture, k279QcSteps(fixture)$intensity, "Protein Intensity Filter", "intensity at its own head")
})

test_that("KIT-279 N7: Revert to the last QC result and Apply an earlier step again is refused; after a Revert past it the step runs", {
    fixture <- protNormCoreOwner()
    k279QcFirst(fixture)
    expect_null(k279Error(k279Quiet(k279Scope(fixture, k279QcSteps(fixture)$duplicates))))
    expect_identical(fixture$manager$current_state, "duplicates_removed")
    k279ExpectRefused(fixture, k279QcSteps(fixture)$intensity, "Protein Intensity Filter", "intensity after duplicates")
    # A first application after a Revert is allowed: Revert cuts the history.
    k279Revert(fixture, "protein_replicate_filtered")
    expect_false("protein_intensity_filtered" %in% k279History(fixture))
    expect_null(k279Error(k279Quiet(k279Scope(fixture, k279QcSteps(fixture)$intensity))))
    expect_identical(fixture$manager$current_state, "protein_intensity_filtered")
})

#' A managed Quality Control sub-tab under testServer: `apply` counted, error notices recorded; `pending` is what the
#' step's `pending()` returns (a waiting publication).
k279ManagedServer <- function(fixture, server, button, pending = NULL) {
    seen <- new.env(parent = emptyenv())
    seen$applied <- 0L
    seen$errors <- character()
    seen$warnings <- character()
    testthat::local_mocked_bindings(
        workflowSessionApplication = function(session) "managed",
        installWorkflowManagedStep = function(...) {
            step <- new.env(parent = emptyenv())
            step$apply <- function(...) seen$applied <- seen$applied + 1L
            step$cancel <- function(...) invisible(NULL)
            step$active <- function() NULL
            step$pending <- function() pending
            step
        }, .package = "MultiScholaR")
    testthat::local_mocked_bindings(showNotification = function(ui, ..., type = "default") {
        if (identical(type, "error")) seen$errors <- c(seen$errors, paste(as.character(ui), collapse = " "))
        if (identical(type, "warning")) seen$warnings <- c(seen$warnings, paste(as.character(ui), collapse = " "))
        invisible(NULL)
    }, removeNotification = function(...) invisible(NULL), .package = "shiny")
    protNormCoreQuiet(shiny::testServer(server, args = list(workflow_data = fixture$workflow,
        experiment_paths = fixture$paths, omic_type = "proteomics", experiment_label = "core"), {
        do.call(session$setInputs, stats::setNames(list(1), button))
        session$flushReact()
    }))
    as.list(seen)
}

test_that("KIT-279 N7 (managed): a step already applied is refused before apply; a waiting publication is the retry and is not", {
    fixture <- protNormCoreOwner()
    k279QcFirst(fixture)
    refused <- k279ManagedServer(fixture, mod_prot_qc_protein_intensity_server, "apply_protein_intensity_filter")
    expect_identical(refused$applied, 0L)
    expect_length(refused$errors, 0L)
    expect_identical(refused$warnings, k279AppliedText(k279History(fixture)))
    retry <- k279ManagedServer(fixture, mod_prot_qc_protein_intensity_server, "apply_protein_intensity_filter",
        pending = list(owner = list(manager = fixture$manager)))
    expect_identical(retry$applied, 1L)
    expect_length(retry$errors, 0L)
    # A publication left by another project (a replaced owner) is not this project's retry: `apply` would drop it and
    # apply the step again (audit K279-I02).
    other <- k279ManagedServer(fixture, mod_prot_qc_protein_intensity_server, "apply_protein_intensity_filter",
        pending = list(owner = list(manager = new.env())))
    expect_identical(other$applied, 0L)
    expect_length(other$errors, 0L)
    expect_identical(other$warnings, k279AppliedText(k279History(fixture)))
    k279Revert(fixture, "protein_replicate_filtered")
    allowed <- k279ManagedServer(fixture, mod_prot_qc_protein_intensity_server, "apply_protein_intensity_filter")
    expect_identical(allowed$applied, 1L)
})

test_that("KIT-279 N8: the peptide runners refuse a step already in the history, whatever the head", {
    fixture <- k279Owner("DIA")
    history <- k279History(fixture)
    steps <- list(
        qvalue_filtered = function() runDIAReferenceQvalue(fixture$workflow, 0.01, 0.01, TRUE, 0.01, "mode", Sys.time),
        precursor_rollup = function() runDIAReferencePrecursorRollup(fixture$workflow),
        sample_filtered = function() runDIAReferenceSampleFilter(fixture$workflow, list(peptides_per_sample_cutoff = 1)),
        intensity_filtered = function() runDIAReferencePeptideGroups(fixture$workflow, "peptideIntensityFiltering", list(),
            "intensity_filtered", "Applied peptide intensity filter"),
        log2_matrix = function() runDIAReferencePeptideLog2Matrix(fixture$workflow),
        peptide_accession_cleaned = function() runDIAReferencePeptideAccessionCleanup(fixture$workflow, list()))
    k279Plant(fixture, c(history, names(steps)))
    planted <- k279History(fixture)
    for (state in names(steps)) {
        error <- k279Error(k279Quiet(k279Scope(fixture, steps[[state]])))
        expect_s3_class(error, "prot_qc_step_applied")
        if (inherits(error, "prot_qc_step_applied")) expect_match(conditionMessage(error), " is already done; its result is on its tab.",
            fixed = TRUE, info = state)
        expect_identical(k279History(fixture), planted, info = state)
    }
})

test_that("KIT-279 N8b: on DIA with limpa a second press at a head with no resume is refused", {
    skip_if_not_installed("limpa")
    skip_if_not_installed("mixOmics")
    fixture <- protNormW1LimpaOwner()
    history <- diaStateHistory(fixture$manager)
    expect_true("protein_normalised" %in% history)
    head <- k279Head(fixture)
    error <- k279Error(protNormCoreQuiet(k279Scope(fixture, function() runProteinNormalisationStep(fixture$workflow, "none"))))
    expect_s3_class(error, "prot_qc_step_applied")
    expect_identical(diaStateHistory(fixture$manager), history)
    expect_identical(k279Head(fixture), head)
})

# ---- N13 and N14: the texts and the guards ----

test_that("KIT-279 N13: the refusals at a normalised table carry the reworded texts", {
    fixture <- protNormCoreOwner()
    norm <- new.env(parent = emptyenv())
    k279Click(fixture, norm, "skip")
    error <- k279Error(k279Quiet(k279Scope(fixture, k279QcSteps(fixture)$intensity)))
    expect_s3_class(error, "prot_qc_input_normalised")
    if (inherits(error, "prot_qc_input_normalised")) expect_identical(conditionMessage(error), k279TextQc)
    k279QcFirst(fixture)
    error <- k279Error(k279Click(fixture, norm, "skip"))
    expect_s3_class(error, "prot_norm_input_after_normalisation")
    if (inherits(error, "prot_norm_input_after_normalisation")) expect_identical(conditionMessage(error), k279TextRun)
})

test_that("KIT-279 N14: a non-reference owner meets no guard; the head refusal still comes first", {
    harness <- new.env(parent = emptyenv())
    harness$current_state <- "protein_intensity_filtered"
    harness$getHistory <- function() list("protein_replicate_filtered", "protein_intensity_filtered")
    workflow <- list2env(list(state_manager = harness, qc_params = list()))
    error <- k279Error(protNormCoreQuiet(runProteinIntensityFilterApplyStep(workflow, FALSE, 2, 2, 10)))
    expect_false(inherits(error, "prot_qc_step_applied"))
    fixture <- protNormCoreOwner()
    norm <- new.env(parent = emptyenv())
    k279Click(fixture, norm, "skip")
    k279QcFirst(fixture)
    error <- k279Error(k279Quiet(k279Scope(fixture, k279QcSteps(fixture)$intensity)))
    expect_s3_class(error, "prot_qc_input_normalised")
})

test_that("KIT-279 N14 (pending resume): a step whose outputs are pending, pressed again, resumes and is not refused", {
    fixture <- protNormCoreOwner()
    manager <- fixture$manager
    # The kernel's commit with its outputs not published (as a failed file write leaves them), as k279QcFirst less the publication.
    k279Quiet(k279Scope(fixture, function() {
        value <- withr::with_options(list(MultiScholaR.missing_filter_threshold_rule = "missing"),
            computeDIAReferenceProteinIntensityFilter(manager, getDIAStateReference(manager), k279QcParameters))
        finishDIAReferenceProteinStep(fixture$workflow, value, publish = FALSE)
    }))
    expect_identical(manager$current_state, "protein_intensity_filtered")
    expect_true(isTRUE(k279Scope(fixture, function() resumeDIAQvalueOutput(manager, readDIAStateMetadata(manager), hydrate = FALSE))),
        info = "the outputs are pending")
    head <- k279Head(fixture)
    history <- k279History(fixture)
    result <- NULL
    error <- k279Error(result <- k279Quiet(k279Scope(fixture, k279QcSteps(fixture)$intensity)))
    expect_null(error)
    expect_false(is.null(result))
    expect_identical(k279Head(fixture), head)
    expect_identical(k279History(fixture), history)
})
