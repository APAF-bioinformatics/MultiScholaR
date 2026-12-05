# ONDISK F-02 (AUDIT-ONDISK-20261205): a supplied identifier list (protected features of a quality filter, the controls of a RUV
# step) is not refused for its length on a managed session. How each test fails on the base: the worker validates the request's
# parameters against the entry's 65536-byte bound, so a 2,000-identifier list is refused there (T1, T2: "worker failed:
# unsupported execution parameters"); the transport functions are absent (T3).

f02Quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

f02ManagedMocks <- function(env = parent.frame()) {
    testthat::local_mocked_bindings(workflowExecutionBuildIdentity = function() strrep("f", 64),
        finishWorkflowExecutionJob = function(owner, status) { owner$job <- NULL; list(status = status) },
        .package = "MultiScholaR", .env = env)
}

# The real identifiers first, then padding up to `n` (the padding names no feature of the data).
f02List <- function(real, n = 2000L) c(real, sprintf("pad_%05d", seq_len(n - length(real))))

f02Ids <- function(object) lapply(object@lipid_data, function(table) as.character(table$LipidName))

test_that("(F-02 T1) a managed lipid intensity filter with 2,000 protected ids gives the in-process result", {
    skip_if_not(workflowOwnerCapable())
    f02ManagedMocks()
    binding <- lipidomicsDeclarationBinding
    root <- withr::local_tempdir()
    fixtures <- lapply(c("plain", "in_process", "managed"), function(name) lipidDeclarationsOwner(file.path(root, name)))
    names(fixtures) <- c("plain", "in_process", "managed")
    withr::defer(for (fixture in fixtures) closeDIAStateAdapter(fixture$owner))
    config <- fixtures$plain$workflow$config_list
    # the features the filter removes, to protect some of them
    f02Quiet(runWorkflowOmicsReferenceStep(fixtures$plain$owner, omicsIntensityFilterStep(binding, 50, 0.5), config))
    kept_plain <- f02Ids(readLipidWorkflowState(fixtures$plain$owner))
    all_ids <- f02Ids(lipidDeclarationsObject())
    removed <- setdiff(unlist(all_ids), unlist(kept_plain))
    removed <- removed[grepl("^pos_L", removed)]
    expect_gte(length(removed), 3L)
    listed <- f02List(removed[1:2])
    expect_length(listed, 2000L)
    step <- omicsIntensityFilterStep(binding, 50, 0.5, protected_features = listed)
    context <- list(state_name = step$state_name, config = config, description = step$description)

    in_process <- f02Quiet(runWorkflowOmicsReferenceStep(fixtures$in_process$owner, step, config))
    controller <- omicsWorkerController(fixtures$managed)
    managed <- f02Quiet(omicsWorkerAction(fixtures$managed, controller, step$operation, step$parameters, context))

    kept_in_process <- f02Ids(readLipidWorkflowState(fixtures$in_process$owner))
    kept_managed <- f02Ids(readLipidWorkflowState(fixtures$managed$owner))
    # the list took effect: the two protected controls are kept, the third removed feature is not
    expect_true(all(removed[1:2] %in% kept_in_process$LCMS_Pos))
    expect_false(removed[[3L]] %in% kept_in_process$LCMS_Pos)
    expect_identical(kept_managed, kept_in_process)
    expect_identical(fixtures$managed$owner$getHistory(), fixtures$in_process$owner$getHistory())
    for (state in fixtures$in_process$owner$getHistory()) {
        expect_identical(omicsDeclarationsScrub(fixtures$managed$owner$getState(state)),
            omicsDeclarationsScrub(fixtures$in_process$owner$getState(state)), info = state)
    }
    expect_identical(omicsDeclarationsScrub(managed$value), omicsDeclarationsScrub(in_process$value))
})

f02RuvJourney <- function(fixture, listed, managed) {
    owner <- fixture$owner
    config <- fixture$workflow$config_list
    binding <- lipidomicsDeclarationBinding
    ruv <- list(ruv_design = "supplied_controls", ruv_grouping_variable = "group", ruv_k = 1L, ruv_k_rule = "user",
        ruv_k_seed = NULL, ruv_control_ids = listed)
    if (!managed) {
        return(f02Quiet({
            runLipidReferenceIntensityFilter(owner, 1, 0.5, config, hydrate = FALSE, protected_features = listed)
            runLipidReferenceDuplicateResolution(owner, config, hydrate = FALSE)
            commitLipidReferenceStoreStep(owner, "lipid_qc_finalize", "lipid_qc_complete", config, "QC processing complete - ready for normalization")
            runLipidReferenceItsdNormalisation(owner, "median", NULL, config, hydrate = FALSE)
            runLipidReferenceLog2(owner, 1, config, hydrate = FALSE)
            runLipidReferenceBetweenSampleNormalisation(owner, "cyclicloess", config, hydrate = FALSE)
            runLipidReferenceRuv(owner, ruv, config, hydrate = FALSE)
        }))
    }
    controller <- omicsWorkerController(fixture)
    commit <- function(step) f02Quiet(omicsWorkerAction(fixture, controller, step$operation, step$parameters,
        list(state_name = step$state_name, config = config, description = step$description)))
    commit(omicsIntensityFilterStep(binding, 1, 0.5, protected_features = listed))
    commit(omicsDuplicateResolutionStep(binding))
    f02Quiet(commitWorkflowOmicsStoreStep(owner, "lipid_qc_finalize", "lipid_qc_complete", config, "QC processing complete - ready for normalization"))
    commit(omicsItsdNormalisationStep(binding, "median", NULL))
    commit(omicsLog2Step(binding, 1))
    commit(omicsBetweenSampleNormalisationStep(binding, "cyclicloess"))
    commit(omicsRuvStep(binding, ruv))
}

test_that("(F-02 T2) a managed lipid RUV step with 2,000 supplied controls (and the filters protecting them) gives the in-process factors and tables", {
    skip_if_not(workflowOwnerCapable())
    f02ManagedMocks()
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    root <- withr::local_tempdir()
    fixtures <- list(in_process = lipidDeclarationsOwner(file.path(root, "in_process")),
        managed = lipidDeclarationsOwner(file.path(root, "managed")))
    withr::defer(for (fixture in fixtures) closeDIAStateAdapter(fixture$owner))
    listed <- f02List(c(sprintf("pos_L%02d", 5:16), sprintf("neg_L%02d", 5:16)))
    expect_length(listed, 2000L)
    expected <- f02RuvJourney(fixtures$in_process, listed, managed = FALSE)
    actual <- f02RuvJourney(fixtures$managed, listed, managed = TRUE)

    expect_identical(unlist(expected$value$control_count, use.names = FALSE), c(12L, 12L))
    expect_identical(omicsDeclarationsScrub(actual$value), omicsDeclarationsScrub(expected$value))
    expect_identical(fixtures$managed$owner$getHistory(), fixtures$in_process$owner$getHistory())
    for (state in fixtures$in_process$owner$getHistory()) {
        expect_identical(omicsDeclarationsScrub(fixtures$managed$owner$getState(state)),
            omicsDeclarationsScrub(fixtures$in_process$owner$getState(state)), info = state)
    }
    final <- readLipidWorkflowState(fixtures$managed$owner)
    expect_false(any(listed %in% unlist(f02Ids(final))))
})

test_that("(F-02 T3) a request's supplied lists travel as saved tables with their hash, and the worker reads exactly the list sent", {
    skip_if_not(workflowOwnerCapable())
    fixture <- lipidDeclarationsOwner(withr::local_tempdir())
    withr::defer(closeDIAStateAdapter(fixture$owner))
    owner <- fixture$owner
    ids <- sprintf("id_%06d", 1:50000)
    parameters <- list(percentile = 1, protected_features = ids, ruv_control_ids = rev(ids)[1:3000], empty = NULL)
    wire <- stashWorkflowSuppliedLists(owner, parameters)
    expect_lt(as.numeric(object.size(wire)), 65536)
    expect_identical(wire$percentile, 1)
    expect_true(isWorkflowTableReference(wire$protected_features$supplied_list))
    expect_identical(wire$protected_features$count, 50000L)
    expect_identical(names(wire), names(parameters))
    expect_identical(resolveWorkflowSuppliedLists(owner, wire), parameters)
    # inline lists, absent lists and empty lists are not changed by either side
    inline <- list(protected_features = c("a", "b"))
    expect_identical(resolveWorkflowSuppliedLists(owner, inline), inline)
    expect_identical(stashWorkflowSuppliedLists(owner, list(protected_features = character())), list(protected_features = character()))
    expect_identical(stashWorkflowSuppliedLists(owner, list()), list())
    # a list that is not the one sent is refused
    wrong_hash <- wire
    wrong_hash$protected_features$sha256 <- strrep("0", 64L)
    expect_error(resolveWorkflowSuppliedLists(owner, wrong_hash), class = "workflow_execution_invalid")
    wrong_count <- wire
    wrong_count$protected_features$count <- 49999L
    expect_error(resolveWorkflowSuppliedLists(owner, wrong_count), class = "workflow_execution_invalid")
    swapped <- wire
    swapped$protected_features$supplied_list <- wire$ruv_control_ids$supplied_list
    expect_error(resolveWorkflowSuppliedLists(owner, swapped), class = "workflow_execution_invalid")
    # the bound still applies to everything else a request carries, and a long list alone is not refused
    policy <- workflowExecutionPolicy(FALSE)
    step <- omicsIntensityFilterStep(lipidomicsDeclarationBinding, 1, 0.5, protected_features = ids)
    expect_no_error(validateWorkflowActionParameters(step$operation, step$parameters, policy))
    step$parameters$variant <- strrep("x", 70000L)
    expect_error(validateWorkflowActionParameters(step$operation, step$parameters, policy), class = "workflow_execution_invalid")
})
