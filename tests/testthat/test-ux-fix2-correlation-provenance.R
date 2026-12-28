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
