# ONDISK F-02 correction pass (AUDIT-ONDISK-F02-impl-20261205, F02I-01, F02I-02, F02I-05). The first pass wrote the saved-list
# request at submission but admission rewrote request.rds from the controller's inline request, so no worker read a saved list.
# How each test fails on 666c569b3: P1 finds the identifiers inline in the file the worker is launched with (admission
# rewrote it); P4 finds a malformed entry let through and a list-valued entry exempt from the bound. P2 (trx) and P3 (the
# peptide worker entry's resolve) pass on both: they cover the cases the first pass left untested and fail if the transport
# or the resolve call is removed.

f02pQuiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

f02pMocks <- function(env = parent.frame()) {
    testthat::local_mocked_bindings(workflowExecutionBuildIdentity = function() strrep("f", 64),
        finishWorkflowExecutionJob = function(owner, status) { owner$job <- NULL; list(status = status) },
        .package = "MultiScholaR", .env = env)
}

f02pList <- function(real, n = 2000L) c(real, sprintf("pad_%05d", seq_len(n - length(real))))

f02pProvenance <- function(manager, state) {
    entry <- manager$.context$snapshot$step_provenance[[state]]
    expect_false(is.null(entry$values$protected_features))
    entry[c("operation", "variant", "parameter_names", "fixed", "values")]
}

test_that("(F-02 P1) a managed lipid filter submitted with 2,000 protected ids: the worker's request file holds the saved list, and the result and provenance are the in-process ones", {
    skip_if_not(workflowOwnerCapable())
    f02pMocks()
    root <- withr::local_tempdir()
    binding <- lipidomicsDeclarationBinding
    twin <- lipidDeclarationsOwner(file.path(root, "twin"))
    fixture <- lipidDeclarationsOwner(file.path(root, "managed"))
    withr::defer({ closeDIAStateAdapter(twin$owner); closeDIAStateAdapter(fixture$owner) })
    config <- fixture$workflow$config_list
    # the first protected control has a non-ASCII name: the saved list and the hash keep it
    listed <- f02pList(c("pos_L01", "néon_L02", "pos_L02"))
    step <- omicsIntensityFilterStep(binding, 1, 0.5, protected_features = listed)
    context <- list(state_name = step$state_name, config = config, description = step$description)

    application <- WorkflowExecutionApplication$new()
    directory <- tempfile("application-", tmpdir = root)
    dir.create(directory)
    application$config <- workflowProcessApplicationConfig(directory, diagnostic = TRUE, port = 0L)
    application$pid <- Sys.getpid()
    expect_true(checkWorkflowApplication(application))
    owner <- newWorkflowExecutionController(fixture$owner, application)
    withr::defer(closeWorkflowExecutionController(owner))
    reservation <- beginWorkflowGUIAction(application, fixture$owner, step$operation, list(experiment_label = "test",
        experiment_paths = fixture$paths, omic_type = "lipidomics"))
    launched <- NULL
    testthat::local_mocked_bindings(workflowLaunchService = function(config, unit, role, request_path, ...) {
        if (identical(role, "worker")) launched <<- list(path = request_path, request = readRDS(request_path))
        invisible(NULL)
    }, .package = "MultiScholaR")
    id <- runWorkflowAction(step$operation, list(state = getWorkflowStateReference(fixture$owner)), step$parameters, owner,
        reservation = reservation, completion_context = context)
    expect_identical(pollWorkflowAction(owner)$status, "running")

    # the file the worker is launched with: the saved list, its hash and count, and no identifier
    held <- launched$request$parameters$protected_features
    expect_identical(names(held), c("supplied_list", "sha256", "count"))
    expect_identical(held$count, 2000L)
    expect_true(isWorkflowTableReference(held$supplied_list))
    expect_false(any(unlist(launched$request$parameters, use.names = FALSE) %in% listed))
    expect_false(is.null(launched$request$worker_cap))
    # the controller keeps the identifiers: the token, completion and the record read them
    expect_identical(owner$job$request$parameters$protected_features, listed)

    # the worker reads that file, as the service runs it
    withr::with_envvar(c(MULTISCHOLAR_WORKFLOW_WORKER = "1"), f02pQuiet(try(
        workflowWorkerMain(c(launched$path, digest::digest(file = launched$path, algo = "sha256"))), silent = TRUE)))
    message <- readRDS(file.path(launched$request$directory, "worker-result.rds"))
    expect_identical(message$status, "complete", info = message$error)
    acceptWorkflowActionResult(owner, message[c("schema", "status", "token", "result")])
    accepted <- resumeWorkflowAction(owner, id)
    managed <- readManagedOmicsResult(fixture$owner, accepted, NULL)

    expected <- f02pQuiet(runWorkflowOmicsReferenceStep(twin$owner, step, config))
    expect_identical(fixture$owner$getHistory(), twin$owner$getHistory())
    for (state in twin$owner$getHistory()) {
        expect_identical(omicsDeclarationsScrub(fixture$owner$getState(state)), omicsDeclarationsScrub(twin$owner$getState(state)),
            info = state)
    }
    expect_identical(omicsDeclarationsScrub(managed$value), omicsDeclarationsScrub(expected$value))
    expect_identical(f02pProvenance(fixture$owner, step$state_name), f02pProvenance(twin$owner, step$state_name))
})

test_that("(F-02 P2) a managed transcriptomics expression filter with 2,000 protected ids gives the in-process state and provenance", {
    skipWithoutTrxDeclReference()
    f02pMocks()
    reference <- trxDeclReference("trx_edge_12")
    root <- withr::local_tempdir()
    fixtures <- lapply(c("plain", "in_process", "managed"), function(name) trxDeclarationsOwner(file.path(root, name), reference$dir))
    names(fixtures) <- c("plain", "in_process", "managed")
    withr::defer(for (fixture in fixtures) closeDIAStateAdapter(fixture$owner))
    f02pQuiet(runTrxReferenceExpressionFilter(fixtures$plain$owner, list()))
    filtered <- rownames(trxAssayInputs(readTrxWorkflowState(fixtures$plain$owner, getWorkflowStateReference(fixtures$plain$owner)))$counts)
    raw <- vroom::vroom(file.path(reference$dir, "counts.tsv"), show_col_types = FALSE)
    raw_ids <- as.character(raw[[1L]])
    values <- as.matrix(raw[, vapply(raw, is.numeric, NA), drop = FALSE])
    lost <- setdiff(raw_ids, filtered)
    lost <- lost[!is.na(lost)]
    lost <- lost[apply(values[match(lost, raw_ids), , drop = FALSE], 1L, stats::var) > 0]
    skip_if(length(lost) < 1L, "the corpus's filter removes no gene with variation")
    listed <- f02pList(c(utils::head(lost, 3L), utils::head(filtered, 50L), "gène_é"))
    step <- trxExpressionFilterStep(protected_features = listed)
    context <- list(state_name = step$state_name, config = list(), description = step$description)

    f02pQuiet(runTrxReferenceExpressionFilter(fixtures$in_process$owner, list(), protected_features = listed))
    controller <- omicsWorkerController(fixtures$managed)
    f02pQuiet(omicsWorkerAction(fixtures$managed, controller, step$operation, step$parameters, context))

    history <- fixtures$in_process$owner$getHistory()
    expect_identical(fixtures$managed$owner$getHistory(), history)
    for (state in history) {
        expect_identical(omicsDeclarationsScrub(fixtures$managed$owner$getState(state)),
            omicsDeclarationsScrub(fixtures$in_process$owner$getState(state)), info = state)
    }
    last <- history[[length(history)]]
    expect_identical(f02pProvenance(fixtures$managed$owner, last), f02pProvenance(fixtures$in_process$owner, last))
})

test_that("(F-02 P3) the peptide worker entry reads a saved list before its handler and validators see the request", {
    skip_if_not(workflowOwnerCapable())
    project <- file.path(withr::local_tempdir(), "project")
    dir.create(project)
    store <- newWorkflowEntityStore(project, "f02p3", "DIA")
    manager <- newDIAStateAdapter(store, WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager))
    manager$.context$reference_states <- TRUE
    object <- makeWorkflowCheckpointPeptide(readWorkflowCheckpointRecipe("small", testthat::test_path("..", "..")))
    manager$saveState("protein_peptide_filtered", object, list(), "execution fixture")
    listed <- f02pList(c("P1", "café_P2"))
    parameters <- list(strict_mode = FALSE, min_reps_per_group = 1L, min_groups = 1L, peptides_intensity_cutoff_percentile = 5,
        protected_features = listed)
    seen <- NULL
    testthat::local_mocked_bindings(computeDIAReferencePeptideGroups = function(manager, reference, name, parameters, ...) {
        seen <<- parameters
        list()
    }, .package = "MultiScholaR")
    request <- list(schema = 1L, operation = "peptide_intensity_filter", input_references = list(state = getDIAStateReference(manager)),
        parameters = stashWorkflowSuppliedLists(manager, parameters), owner = store$identity, project_root = dirname(store$directory),
        directory = withr::local_tempdir(), config = list(mode = "adapters"), token = list(request_id = "f02p3"), worker_cap = 12 * 1024^3)
    expect_false(is.character(request$parameters$protected_features))
    f02pQuiet(computeWorkflowPeptideAction(request))
    expect_identical(seen$protected_features, listed)
})

test_that("(F-02 P4) a supplied-list parameter that is neither identifiers nor a saved list is refused, and is not exempt from the bound", {
    skip_if_not(workflowOwnerCapable())
    fixture <- lipidDeclarationsOwner(withr::local_tempdir())
    withr::defer(closeDIAStateAdapter(fixture$owner))
    expect_error(resolveWorkflowSuppliedLists(fixture$owner, list(protected_features = list(a = 1, b = 2))),
        class = "workflow_execution_invalid")
    expect_error(resolveWorkflowSuppliedLists(fixture$owner, list(ruv_control_ids = list("x"))), class = "workflow_execution_invalid")
    step <- omicsIntensityFilterStep(lipidomicsDeclarationBinding, 1, 0.5)
    step$parameters$protected_features <- as.list(sprintf("id_%06d", 1:5000))
    expect_error(validateWorkflowActionParameters(step$operation, step$parameters, workflowExecutionPolicy(FALSE)),
        class = "workflow_execution_invalid")
})
