# KIT-318 (VAL-597, VAL-599, VAL-600): the legacy transcriptomics RUV step (automatic and manual) estimates its factors on
# upper-quartile counts; the replay marker `trx_ruv_estimation_counts` records it; a record without the marker replays on
# raw counts. The DE model is unchanged (raw counts, W as covariates). T1 to T8 of tickets/kit/KIT-318.md section 5.
library(testthat)

kit318Quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

# The synthetic trx_screen corpus (12 runs, depth up to 4x), filtered and finalised, ready for the RUV step.
kit318Fixture <- function(env = parent.frame(), corpus = "trx_screen") {
    skipWithoutTrxDeclReference()
    skip_if_not_installed("sva")
    reference <- trxDeclReference(corpus, env = env)
    fixture <- trxDeclarationsOwner(withr::local_tempdir(.local_envir = env), reference$dir)
    withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
    kit318Quiet(runTrxReferenceExpressionFilter(fixture$owner, list()))
    commitWorkflowOmicsStoreStep(fixture$owner, "trx_qc_finalize", "trx_qc_complete", list(),
        "QC processing complete - ready for normalization")
    fixture
}

kit318Parameters <- function(mode) {
    if (identical(mode, "manual")) trxRuvGridParameters("manual", manual_k = 2L, manual_percentage = 10) else trxRuvGridParameters()
}

# The legacy step on the fixture; `options` selects the rule the way a replay does (the earlier rule: "raw").
kit318Legacy <- function(fixture, mode = "automatic", options = list(), extra = list()) {
    withr::with_options(options, kit318Quiet(runTrxReferenceRuvs(fixture$owner, c(kit318Parameters(mode), extra), list())))
}

kit318Inputs <- function(owner) trxAssayInputs(readTrxWorkflowState(owner, getWorkflowStateReference(owner)))

kit318W <- function(x, k) as.matrix(x$design[, paste0("W_", seq_len(k)), drop = FALSE])

# The RUVSeq vignette's route, written here and not through the package's own helper (F11): betweenLaneNormalization with
# the vignette's defaults (round = TRUE, offset = FALSE), then RUVs with the groups as replicate sets.
kit318Vignette <- function(counts, design, controls, k) {
    design <- design[, !startsWith(names(design), "W_"), drop = FALSE]
    set <- EDASeq::newSeqExpressionSet(counts = as.matrix(round(counts)), phenoData = data.frame(design, row.names = design$Run))
    set <- EDASeq::betweenLaneNormalization(set, which = "upper")
    set <- withr::with_package("BiocGenerics", RUVSeq::RUVs(set, cIdx = controls, k = k, scIdx = RUVSeq::makeGroups(design$group)))
    as.matrix(Biobase::pData(set)[, paste0("W_", seq_len(k)), drop = FALSE])
}

# The earlier rule's computation, as `trxRuvs` does it (the log CPM only feeds the display matrix, not W).
kit318Earlier <- function(counts, design, controls, k) {
    design <- design[, !startsWith(names(design), "W_"), drop = FALSE]
    unname(as.matrix(trxRuvs(counts, log2(counts + 1), design, controls, k)$W))
}

kit318ReplayProject <- function(source_dir, preconditions, env = parent.frame()) {
    harness <- new.env(parent = globalenv())
    sys.source(file.path(testthat::test_path("..", ".."), "tools", "profiling", "workflow_kit.R"), harness)
    api <- function(name) get(name, asNamespace("MultiScholaR"))
    copy <- withr::local_tempdir(.local_envir = env)
    stopifnot(system2("cp", c("-a", file.path(source_dir, "."), copy)) == 0L)
    store_root <- dirname(dirname(list.files(source_dir, "^store[.]json$", recursive = TRUE, all.files = TRUE, full.names = TRUE)[[1L]]))
    copy_root <- file.path(copy, substring(store_root, nchar(source_dir) + 2L))
    list(prepared = harness$kitPrepareReplayProject(copy_root, preconditions, api), origin = store_root, harness = harness, api = api)
}

kit318ReplayInputs <- function(record, source_dir) {
    files <- list.files(source_dir, recursive = TRUE, full.names = TRUE)
    inputs <- Filter(function(input) is.character(input$basename) && any(basename(files) == input$basename), record$inputs)
    stats::setNames(vapply(inputs, function(input) files[basename(files) == input$basename][[1L]], ""),
        vapply(inputs, function(input) input$role, ""))
}

# Save the owner's record as JSON, reopen it, replay it on a copy cut to the design state (head code, no option set).
kit318SaveReplay <- function(fixture, env = parent.frame()) {
    json <- file.path(withr::local_tempdir(.local_envir = env), "analysis_record.json")
    writeWorkflowAnalysisRecord(fixture$owner, json)
    record <- jsonlite::read_json(json, simplifyVector = FALSE)
    project <- kit318ReplayProject(fixture$source_dir, c("initial", "trx_raw_data_s4"), env)
    replay <- kit318Quiet(project$harness$kitReplayJourney(record, project$prepared, project$origin,
        kit318ReplayInputs(record, fixture$source_dir), fixture$paths, withr::local_tempdir(.local_envir = env), project$api))
    list(record = record, replay = replay)
}

kit318MarkerRows <- function(record, name = "trx_ruv_estimation_counts") {
    step <- Filter(function(step) identical(step$operation, "trx_ruvs"), record$steps)[[1L]]
    Filter(function(parameter) identical(parameter$name, name), step$parameters)
}

test_that("(T1, T2, T5, T7) the current rule estimates W on upper-quartile counts in both modes; factor 1 no longer tracks depth; k and controls are the earlier rule's", {
    for (mode in c("automatic", "manual")) {
        head <- kit318Fixture()
        earlier <- kit318Fixture()
        run <- kit318Legacy(head, mode)
        run_earlier <- kit318Legacy(earlier, mode, list(MultiScholaR.trx_ruv_estimation = "raw"))
        x <- kit318Inputs(head$owner)
        x_earlier <- kit318Inputs(earlier$owner)
        k <- run$grid$value$chosen$k
        # T1: W is the vignette's route; the state's counts are the raw filtered counts; control_source as the earlier rule's
        expect_equal(unname(kit318W(x, k)), unname(kit318Vignette(x$counts, x$design, run$grid$value$chosen$control_genes, k)),
            tolerance = 1e-10, info = mode)
        expect_identical(x$counts, x_earlier$counts, info = mode)
        expect_identical(run$value$control_source, run_earlier$value$control_source, info = mode)
        # the earlier rule is the raw-count estimate
        expect_identical(unname(kit318W(x_earlier, k)), kit318Earlier(x_earlier$counts, x_earlier$design,
            run_earlier$grid$value$chosen$control_genes, k), info = mode)
        expect_false(isTRUE(all.equal(unname(kit318W(x, k)), unname(kit318W(x_earlier, k)), tolerance = 1e-6)), info = mode)
        # T5: k, controls and percentage do not depend on the estimation input
        expect_identical(run$grid$value$chosen, run_earlier$grid$value$chosen, info = mode)
        expect_identical(run$value$k, run_earlier$value$k, info = mode)
        # T2: factor 1 against log library size
        depth <- function(x) abs(stats::cor(kit318W(x, k)[, 1L], log(colSums(x$counts))))
        if (identical(mode, "automatic")) {
            expect_lt(depth(x), 0.5)
            expect_gt(depth(x_earlier), 0.5)
        }
    }
})

test_that("(T3) the refusals the legacy step can add are classed and raised before any state is committed", {
    set.seed(318L)
    counts <- matrix(stats::rnbinom(300L * 4L, mu = 200, size = 5), 300L, 4L,
        dimnames = list(sprintf("g%03d", 1:300), sprintf("r%d", 1:4)))
    design <- data.frame(Run = colnames(counts), group = rep(c("A", "B"), each = 2L), stringsAsFactors = FALSE)
    log_cpm <- log2(counts + 1)
    controls <- rownames(counts)[1:100]
    skip_if_not_installed("RUVSeq")
    # residual degrees of freedom: 4 runs in 2 groups leave one factor; the earlier kernel completed with k = 2
    expect_no_error(kit318Quiet(trxRuvs(counts, log_cpm, design, controls, 2L)))
    refused <- expect_error(trxRuvFactors(counts, log_cpm, design, controls, 2L, "RUVs"), class = "trx_ruv_k_unavailable")
    expect_s3_class(refused, "ruv_k_refused")
    # an upper quartile of 0: one run with three quarters of its genes at 0
    sparse <- counts
    sparse[1:240, 1L] <- 0L
    expect_no_error(kit318Quiet(trxRuvs(sparse, log2(sparse + 1), design, controls, 1L)))
    expect_error(trxRuvFactors(sparse, log2(sparse + 1), design, controls, 1L, "RUVs"), class = "trx_ruv_upper_quartile_invalid")
    # through the step: a refusal leaves the state history as it was
    fixture <- kit318Fixture()
    before <- unlist(fixture$owner$getHistory())
    local_mocked_bindings(trxUpperQuartileCounts = function(filtered_counts) {
        trxAbort("a run's upper-quartile count is 0, so its counts cannot be upper-quartile normalised",
            c("trx_ruv_upper_quartile_invalid", "trx_error"))
    }, .package = "MultiScholaR")
    expect_error(kit318Legacy(fixture), "upper-quartile")
    expect_identical(unlist(fixture$owner$getHistory()), before)
})

test_that("(T4, T7) a record without the marker replays on raw counts to the same states; the earlier rule's W is trxRuvs' (emulated: a record made under the earlier option)", {
    for (mode in c("automatic", "manual")) {
        fixture <- kit318Fixture()
        run <- kit318Legacy(fixture, mode, list(MultiScholaR.trx_ruv_estimation = "raw"))
        x <- kit318Inputs(fixture$owner)
        k <- run$grid$value$chosen$k
        expect_identical(unname(kit318W(x, k)), kit318Earlier(x$counts, x$design, run$grid$value$chosen$control_genes, k), info = mode)
        out <- kit318SaveReplay(fixture)
        # the record lists no marker row (workflowFixedInForce), the replay is under head code with no option set
        expect_length(kit318MarkerRows(out$record), 0L)
        # VAL-643: the earlier rule's record gains no name (neither the marker row nor the counts outcome)
        step <- Filter(function(step) identical(step$operation, "trx_ruvs"), out$record$steps)[[1L]]
        expect_false("ruv_estimation_counts" %in% names(step$outcomes), info = mode)
        expect_identical(out$replay$states, unlist(fixture$owner$.context$snapshot$state_history), info = mode)
        expect_identical(as.character(out$replay$mismatches), character(), info = mode)
    }
})

test_that("(T6) a new record lists the marker with the current value, replays to the same states and identity; declared designs list it with the computation unchanged", {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    legacy <- kit318Fixture()
    kit318Legacy(legacy)
    declared <- kit318Fixture()
    design <- trxRuvDesignParameters("groups_all_features", 2L, "user")
    declared_run <- kit318Quiet(runTrxReferenceRuvs(declared$owner, NULL, list(), design_parameters = design))
    for (fixture in list(legacy, declared)) {
        record <- buildWorkflowAnalysisRecord(fixture$owner)
        rows <- kit318MarkerRows(record)
        expect_length(rows, 1L)
        expect_identical(rows[[1L]]$source, "fixed")
        expect_identical(decodeWorkflowRecordValue(rows[[1L]]$value), "upper_quartile")
        out <- kit318SaveReplay(fixture)
        expect_length(kit318MarkerRows(out$record), 1L)
        expect_identical(out$replay$states, unlist(fixture$owner$.context$snapshot$state_history))
        expect_identical(as.character(out$replay$mismatches), character())
    }
    # the declared design's W is the vignette's route (unchanged at base)
    x <- kit318Inputs(declared$owner)
    controls <- declared_run$grid$value$control_genes
    expect_equal(unname(kit318W(x, 2L)), unname(kit318Vignette(x$counts, x$design, controls, 2L)), tolerance = 1e-10)
})

test_that("(T6, managed) the managed legacy step gives the in-process step's W and lists the marker", {
    skipWithoutTrxDeclReference()
    trxDeclMocks <- function(env = parent.frame()) testthat::local_mocked_bindings(workflowExecutionBuildIdentity = function() strrep("f", 64),
        finishWorkflowExecutionJob = function(owner, status) { owner$job <- NULL; list(status = status) }, .package = "MultiScholaR", .env = env)
    trxDeclMocks()
    in_process <- kit318Fixture()
    kit318Legacy(in_process)
    reference <- trxDeclReference("trx_screen")
    fixture <- trxDeclarationsOwner(withr::local_tempdir(), reference$dir)
    withr::defer(closeDIAStateAdapter(fixture$owner))
    controller <- omicsWorkerController(fixture)
    act <- function(operation, parameters = list(), context = NULL) {
        done <- suppressWarnings(suppressMessages(omicsWorkerAction(fixture, controller, operation, parameters, context)))
        expect_identical(done$acceptance, "complete", info = operation)
        done
    }
    act("trx_expression_filter", list(), list(state_name = "trx_expression_filtered", config = list(), description = "filter"))
    commitWorkflowOmicsStoreStep(fixture$owner, "trx_qc_finalize", "trx_qc_complete", list(), "QC processing complete - ready for normalization")
    logcpm <- act("trx_tmm_logcpm")
    grid <- act("trx_ruv_grid", c(list(logcpm = logcpm$reference$entity_id), trxRuvGridParameters()))
    act("trx_ruvs", list(logcpm = logcpm$reference$entity_id, grid = grid$reference$entity_id),
        list(state_name = "trx_ruvs", config = list(), description = "trx_ruvs"))
    x <- kit318Inputs(fixture$owner)
    k <- sum(startsWith(names(x$design), "W_"))
    expect_gt(k, 0L)
    expect_identical(unname(kit318W(x, k)), unname(kit318W(kit318Inputs(in_process$owner), k)))
    expect_length(kit318MarkerRows(buildWorkflowAnalysisRecord(fixture$owner)), 1L)
})

test_that("(T8) the tab's grid parameters are unchanged unless the raw counts are chosen; the replay marker and its earlier token", {
    expect_identical(trxNormGridParameters(list(ruv_mode = "automatic")), trxRuvGridParameters())
    expect_identical(trxNormGridParameters(list(ruv_mode = "manual", ruv_k = 2, ruv_percentage = 10)),
        trxRuvGridParameters("manual", manual_k = 2L, manual_percentage = 10))
    expect_true(trxRuvEstimationCurrent())
    withr::with_options(list(MultiScholaR.trx_ruv_estimation = "raw"), expect_false(trxRuvEstimationCurrent()))
    marker <- workflowReplayRuleMarkers$trx_ruv_estimation_counts
    expect_identical(marker[c("current", "earlier")], list(current = "upper_quartile", earlier = "raw"))
    expect_identical(workflowOperationEntry("trx_ruvs")$declaration$fixed$trx_ruv_estimation_counts, "upper_quartile")
    expect_identical(workflowReplayRule(list(parameters = list()), "trx_ruv_estimation_counts"), "raw")
})

test_that("(T9, VAL-643) raw counts are selectable: W is the earlier rule's, the record names the choice, k and controls are unchanged, a bad value is refused", {
    default <- kit318Fixture()
    raw <- kit318Fixture()
    run_default <- kit318Legacy(default)
    run_raw <- kit318Legacy(raw, extra = list(ruv_estimation_counts = "raw"))
    x_default <- kit318Inputs(default$owner)
    x_raw <- kit318Inputs(raw$owner)
    k <- run_raw$grid$value$chosen$k
    expect_identical(run_raw$grid$value$chosen, run_default$grid$value$chosen)
    expect_identical(unname(kit318W(x_raw, k)), kit318Earlier(x_raw$counts, x_raw$design, run_raw$grid$value$chosen$control_genes, k))
    expect_false(isTRUE(all.equal(unname(kit318W(x_raw, k)), unname(kit318W(x_default, k)), tolerance = 1e-6)))
    # no outcome field (VAL-600 (3), VAL-643 (5)): the marker row of the RUVs step records the counts the step used
    used <- function(fixture) {
        record <- buildWorkflowAnalysisRecord(fixture$owner)
        step <- Filter(function(step) identical(step$operation, "trx_ruvs"), record$steps)[[1L]]
        list(outcome = "ruv_estimation_counts" %in% names(step$outcomes),
            marker = decodeWorkflowRecordValue(kit318MarkerRows(record)[[1L]]$value))
    }
    expect_identical(used(default), list(outcome = FALSE, marker = "upper_quartile"))
    expect_identical(used(raw), list(outcome = FALSE, marker = "raw"))
    # the choice is a parameter of the grid step in the record, and the record replays to the same states
    grid_step <- Filter(function(p) identical(p$operation, "trx_ruv_grid"), Filter(function(step) identical(step$operation, "trx_ruvs"),
        buildWorkflowAnalysisRecord(raw$owner)$steps)[[1L]]$preceded_by)[[1L]]
    names_recorded <- vapply(grid_step$parameters, `[[`, "", "name")
    expect_true("ruv_estimation_counts" %in% names_recorded)
    out <- kit318SaveReplay(raw)
    expect_identical(out$replay$states, unlist(raw$owner$.context$snapshot$state_history))
    expect_identical(as.character(out$replay$mismatches), character())
    # the default request does not name the parameter
    default_grid <- Filter(function(p) identical(p$operation, "trx_ruv_grid"), Filter(function(step) identical(step$operation, "trx_ruvs"),
        buildWorkflowAnalysisRecord(default$owner)$steps)[[1L]]$preceded_by)[[1L]]
    expect_false("ruv_estimation_counts" %in% vapply(default_grid$parameters, `[[`, "", "name"))
    expect_error(kit318Legacy(kit318Fixture(), extra = list(ruv_estimation_counts = "median")), "ruv_estimation_counts must be one of")
})

test_that("(T9, managed) the managed legacy step with raw counts gives the in-process raw W", {
    skipWithoutTrxDeclReference()
    local_mocked_bindings(workflowExecutionBuildIdentity = function() strrep("f", 64),
        finishWorkflowExecutionJob = function(owner, status) { owner$job <- NULL; list(status = status) }, .package = "MultiScholaR")
    in_process <- kit318Fixture()
    run <- kit318Legacy(in_process, extra = list(ruv_estimation_counts = "raw"))
    reference <- trxDeclReference("trx_screen")
    fixture <- trxDeclarationsOwner(withr::local_tempdir(), reference$dir)
    withr::defer(closeDIAStateAdapter(fixture$owner))
    controller <- omicsWorkerController(fixture)
    act <- function(operation, parameters = list(), context = NULL) {
        done <- suppressWarnings(suppressMessages(omicsWorkerAction(fixture, controller, operation, parameters, context)))
        expect_identical(done$acceptance, "complete", info = operation)
        done
    }
    act("trx_expression_filter", list(), list(state_name = "trx_expression_filtered", config = list(), description = "filter"))
    commitWorkflowOmicsStoreStep(fixture$owner, "trx_qc_finalize", "trx_qc_complete", list(), "QC processing complete - ready for normalization")
    logcpm <- act("trx_tmm_logcpm")
    grid <- act("trx_ruv_grid", c(list(logcpm = logcpm$reference$entity_id), trxRuvGridParameters(), list(ruv_estimation_counts = "raw")))
    act("trx_ruvs", list(logcpm = logcpm$reference$entity_id, grid = grid$reference$entity_id),
        list(state_name = "trx_ruvs", config = list(), description = "trx_ruvs"))
    x <- kit318Inputs(fixture$owner)
    k <- sum(startsWith(names(x$design), "W_"))
    expect_gt(k, 0L)
    expect_identical(unname(kit318W(x, k)), unname(kit318W(kit318Inputs(in_process$owner), k)))
    # and it is the earlier rule's W (on base the parameter is not read and the worker gives the upper-quartile W)
    expect_identical(unname(kit318W(x, k)), kit318Earlier(x$counts, x$design, run$grid$value$chosen$control_genes, k))
})

test_that("(T8, VAL-643) the tab offers the choice and only raw travels with the grid's parameters", {
    expect_identical(trxNormGridParameters(list(ruv_mode = "automatic", ruv_estimation_counts = "upper_quartile")), trxRuvGridParameters())
    expect_identical(trxNormGridParameters(list(ruv_mode = "automatic", ruv_estimation_counts = "raw")),
        c(trxRuvGridParameters(), list(ruv_estimation_counts = "raw")))
    grid <- c(trxRuvGridParameters(), list(modes = c(Automatic = "automatic", Manual = "manual"), default = "automatic", percentage = 10, k = 2))
    html <- as.character(shiny::tagList(omicNormRuvGridSection(shiny::NS("norm"), grid, "ruv-mode")))
    expect_match(html, "norm-ruv_estimation_counts", fixed = TRUE)
    expect_match(html, "Upper-quartile normalised counts", fixed = TRUE)
})
