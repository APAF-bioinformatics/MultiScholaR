# KIT-283 (VAL-422): where the native precursor rollup is unavailable the step runs the R reference route and records
# that it did (P-1, P-2, Q-1); the sample filter runs its arrow-writer mode where the fast writer is unsupported (Q-2);
# the reference route's limits reach the user in plain words (P-4). The native route is forced "unavailable" the way
# the existing tests do it: the gate function is replaced by one that raises its own classed condition.

nativeUnavailable <- function() cli::cli_abort("native DIA rollup requires Linux x86_64 with 80-bit long double",
    class = "dia_rollup_unavailable")
writerUnavailable <- function() cli::cli_abort("direct writer requires the qualified incremental fastduckdb build",
    class = "saved_entity_unsupported")

test_that("T1: the rollup chooser takes the native route where it is available and the reference route where it is not", {
    testthat::local_mocked_bindings(diaRollupNativeInfo = function() list(path = "native"))
    expect_identical(chooseDIAPrecursorRollupRoute("p14"), list(backend = "P14", variant = "p14"))
    expect_identical(chooseDIAPrecursorRollupRoute("reference"), list(backend = "legacy", variant = "reference"))
    testthat::local_mocked_bindings(diaRollupNativeInfo = nativeUnavailable)
    expect_identical(chooseDIAPrecursorRollupRoute("p14"), list(backend = "legacy", variant = "reference"))
    expect_identical(chooseDIAPrecursorRollupRoute("reference"), list(backend = "legacy", variant = "reference"))
    expect_error(chooseDIAPrecursorRollupRoute("native"), class = "workflow_execution_unsupported")
    expect_error(chooseDIAPrecursorRollupRoute(c("p14", "reference")), class = "workflow_execution_unsupported")
})

test_that("T1b: an unclassed failure of the native gate is not turned into a fallback", {
    testthat::local_mocked_bindings(diaRollupNativeInfo = function() stop("disk read failed"))
    expect_error(chooseDIAPrecursorRollupRoute("p14"), "disk read failed")
})

test_that("T2: the validator no longer requires the native artifact, and still refuses settings", {
    testthat::local_mocked_bindings(diaRollupNativeInfo = nativeUnavailable)
    expect_null(validateWorkflowPrecursorRollupParameters(list(), list()))
    expect_error(validateWorkflowPrecursorRollupParameters(list(threads = 2L), list()), "no caller-selectable")
})

test_that("T3: the registry lists the reference variant of the rollup and the legacy mode of the sample filter; the defaults stay", {
    rollup <- workflowActionSpec("precursor_rollup")
    expect_identical(rollup$variants, c("p14", "reference"))
    expect_identical(rollup$default_variant, "p14")
    filter <- workflowActionSpec("minimum_peptides_per_sample")
    expect_true("legacy" %in% filter$variants)
    expect_identical(filter$default_variant, "physical")
})

test_that("T4: the sample filter's physical mode becomes the arrow-writer mode only where the fast writer is unsupported", {
    testthat::local_mocked_bindings(workflowFastWriterInfo = function() list(supported = TRUE))
    expect_identical(chooseDIASampleFilterMode("physical"), "physical")
    testthat::local_mocked_bindings(workflowFastWriterInfo = writerUnavailable)
    expect_identical(chooseDIASampleFilterMode("physical"), "legacy")
    for (variant in c("legacy", "native", "selection")) expect_identical(chooseDIASampleFilterMode(variant), variant)
})

test_that("T5: the worker's rollup handler runs the chosen backend and reports the variant that ran only when it differs", {
    seen <- list()
    testthat::local_mocked_bindings(computeDIAReferencePrecursorRollup = function(manager, reference, backend = "P14",
        worker_cap = NULL) {
        seen[[length(seen) + 1L]] <<- backend
        list(description = "Applied precursor to peptide rollup", state_name = "precursor_rollup")
    })
    request <- list(input_references = list(state = "state"), worker_cap = 1)
    testthat::local_mocked_bindings(diaRollupNativeInfo = function() list(path = "native"))
    native <- computeWorkflowPrecursorRollupAction(NULL, request, "p14")
    expect_identical(seen[[1L]], "P14")
    expect_null(native$variant_ran)
    expect_identical(native$description, "Applied precursor to peptide rollup")
    testthat::local_mocked_bindings(diaRollupNativeInfo = nativeUnavailable)
    fallback <- computeWorkflowPrecursorRollupAction(NULL, request, "p14")
    expect_identical(seen[[2L]], "legacy")
    expect_identical(fallback$variant_ran, "reference")
    expect_identical(fallback$description, diaReferenceRollupDescription)
    named <- computeWorkflowPrecursorRollupAction(NULL, request, "reference")
    expect_identical(seen[[3L]], "legacy")
    expect_null(named$variant_ran)
    expect_identical(named$description, diaReferenceRollupDescription)
})

test_that("T6: the worker's sample filter handler passes the chosen mode and reports it only when it differs", {
    modes <- character()
    testthat::local_mocked_bindings(computeDIAReferenceSampleFilter = function(manager, reference, parameters,
        worker_cap = 12 * 1024^3, output_mode = "legacy") {
        modes <<- c(modes, output_mode)
        list(state_name = "sample_filtered")
    })
    request <- list(input_references = list(state = "state"), parameters = list(), worker_cap = 1)
    testthat::local_mocked_bindings(workflowFastWriterInfo = function() list(supported = TRUE))
    admitted <- computeWorkflowSampleFilterAction(NULL, request, "physical")
    expect_null(admitted$variant_ran)
    testthat::local_mocked_bindings(workflowFastWriterInfo = writerUnavailable)
    fallback <- computeWorkflowSampleFilterAction(NULL, request, "physical")
    expect_identical(fallback$variant_ran, "legacy")
    expect_identical(modes, c("physical", "legacy"))
})

test_that("T7: the completion records the variant that ran and, for the reference route, its own backend; Linux's record is unchanged", {
    recorded <- list()
    testthat::local_mocked_bindings(
        assertWorkflowController = function() invisible(NULL),
        setWorkflowStepProvenance = function(manager, operation, variant = NA_character_, parameter_names = character(),
            fixed = NULL, values = NULL) {
            recorded[[length(recorded) + 1L]] <<- list(operation = operation, variant = variant, fixed = fixed)
            invisible(NULL)
        },
        newWorkflowCompletionWorkflow = function(manager, context) list(),
        finishDIAReferencePeptideStep = function(...) list(done = TRUE))
    owner <- list(accepting = "request", manager = list())
    value <- list(section = "rollUpPrecursorToPeptide", checkpoint = list(), state_name = "precursor_rollup",
        description = "d", config = list(), counts = NULL)
    completeWorkflowAction(owner, "precursor_rollup", value, variant = "p14")
    expect_identical(recorded[[1L]]$variant, "p14")
    expect_identical(recorded[[1L]]$fixed, list(backend = "P14"))
    completeWorkflowAction(owner, "precursor_rollup", c(value, list(variant_ran = "reference")), variant = "p14")
    expect_identical(recorded[[2L]]$variant, "reference")
    expect_identical(recorded[[2L]]$fixed, list(backend = "legacy"))
    completeWorkflowAction(owner, "precursor_rollup", value, variant = "reference")
    expect_identical(recorded[[3L]]$fixed, list(backend = "legacy"))
    completeWorkflowAction(owner, "minimum_peptides_per_sample", c(value, list(variant_ran = "legacy")), variant = "physical")
    expect_identical(recorded[[4L]]$variant, "legacy")
})

test_that("T8: the in-process rollup chooses the backend, names the reference route in the description and records it", {
    calls <- list()
    provenance <- list()
    manager <- list(current_state = "protein_peptide_filtered", .context = new.env())
    workflow <- list(state_manager = manager)
    testthat::local_mocked_bindings(
        readDIAStateMetadata = function(...) list(),
        assertDIAExportReady = function(...) invisible(NULL),
        getDIAStateReference = function(...) "reference",
        computeDIAReferencePrecursorRollup = function(manager, reference, backend = "P14", worker_cap = NULL) list(
            checkpoint = list(), state_name = "precursor_rollup", description = "Applied precursor to peptide rollup",
            config = list(), section = "rollUpPrecursorToPeptide", counts = NULL, backend_seen = backend),
        setDIAStepProvenance = function(manager, operation, variant = NA_character_, parameter_names = character(),
            fixed = NULL, values = NULL) {
            provenance[[length(provenance) + 1L]] <<- list(variant = variant, fixed = fixed)
            invisible(NULL)
        },
        finishDIAReferencePeptideStep = function(workflow, checkpoint, state_name, description, ...) {
            calls[[length(calls) + 1L]] <<- description
            list(done = TRUE)
        })
    testthat::local_mocked_bindings(diaRollupNativeInfo = function() list(path = "native"))
    runDIAReferencePrecursorRollup(workflow)
    expect_identical(calls[[1L]], "Applied precursor to peptide rollup")
    expect_length(provenance, 0L)
    testthat::local_mocked_bindings(diaRollupNativeInfo = nativeUnavailable)
    runDIAReferencePrecursorRollup(workflow)
    expect_identical(calls[[2L]], diaReferenceRollupDescription)
    expect_identical(provenance[[1L]]$variant, "reference")
    expect_identical(provenance[[1L]]$fixed, list(backend = "legacy"))
})

test_that("T9: the rollup's result text names the reference implementation only for the reference description", {
    checkpoint <- list(slots = list(args = list(rollUpPrecursorToPeptide = list(rollup_summary = NULL))))
    plain <- buildDIAReferencePeptideHandoff(checkpoint, "rollUpPrecursorToPeptide", list(), 2L, character(), character(),
        "Applied precursor to peptide rollup")
    reference <- buildDIAReferencePeptideHandoff(checkpoint, "rollUpPrecursorToPeptide", list(), 2L, character(),
        character(), diaReferenceRollupDescription)
    expect_false(grepl("reference implementation", plain$text, fixed = TRUE))
    expect_true(endsWith(plain$text, "State saved as: 'precursor_rollup'\n"))
    expect_true(grepl(diaReferenceRollupNotice, reference$text, fixed = TRUE))
    expect_identical(sub(paste0("\n", diaReferenceRollupNotice, "\n"), "", reference$text, fixed = TRUE), plain$text)
})

test_that("T10: the reference route's limits are stated in plain words; other messages are left alone", {
    group <- diaReferenceLimitMessage("scientific group exceeds 64 MiB")
    expect_match(group, "64 MiB of data for a single sample", fixed = TRUE)
    expect_match(group, "Nothing was changed.", fixed = TRUE)
    expect_identical(diaReferenceLimitMessage("complete scientific group exceeds 64 MiB"), group)
    index <- diaReferenceLimitMessage("group index workspace exceeds 512 MiB")
    expect_match(index, "25,165,824", fixed = TRUE)
    expect_null(diaReferenceLimitMessage("summary dictionary exceeds limits"))
    expect_null(diaReferenceLimitMessage(NULL))
    expect_false(any(grepl("saved_entity|P14|cursor|cohort", c(group, index))))
})
