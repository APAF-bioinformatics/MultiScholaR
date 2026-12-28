library(testthat)

# An Apply of the correlation filter that failed after its computation left its operations pending; the next Apply's
# entry in the record then listed them again in front of its own.

test_that("an Apply after a failed Apply records its own sample pairs and selection once", {
    manager <- structure(list(.context = new.env()), class = "DIAStateAdapter")
    testthat::local_mocked_bindings(
        runSavedOperation = function(manager, declaration, ...) {
            setWorkflowStepProvenance(manager, declaration$name)
            list(value = NULL, reference = list(entity_id = "p"))
        },
        diaCorrelationAssertSamples = function(...) invisible(TRUE))
    computeDIAReferenceCorrelation(manager, "source", NULL, 0.5) # its commit then fails: nothing takes the pending entry
    computeDIAReferenceCorrelation(manager, "source", NULL, 0.5)
    pending <- manager$.context$pending_provenance
    expect_identical(pending$operation, "pearson-selection")
    expect_identical(vapply(pending$preceded_by, `[[`, "", "operation"), "pearson-pairs")
})

test_that("lipidomics and metabolomics: the same", {
    for (omic in c("lipidomics", "metabolomics")) {
        binding <- omicGuiConfig(omic)$binding$binding
        manager <- structure(list(.context = new.env()), class = "DIAStateAdapter")
        manager$.context$snapshot <- list(products = list(p = TRUE))
        setWorkflowStepProvenance(manager, "left-by-a-failed-apply")
        testthat::local_mocked_bindings(
            withWorkflowStateScope = function(manager, code) code(),
            getWorkflowStateReference = function(...) "source",
            runSavedOperation = function(manager, declaration, ...) {
                setWorkflowStepProvenance(manager, "pairs")
                list(value = NULL, reference = list(entity_id = "p"))
            },
            runWorkflowOmicsReferenceStep = function(...) list())
        runWorkflowOmicsReferenceCorrelation(binding, manager, NULL, 0.5, list())
        expect_identical(manager$.context$pending_provenance$operation, "pairs", info = omic)
        expect_null(manager$.context$pending_provenance$preceded_by, info = omic)
    }
})
