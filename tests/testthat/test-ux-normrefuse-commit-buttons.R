# A button that saves a change at the press is greyed out while a step is running that the change would make outdated.
test_that("commit buttons are greyed out while a step that would be refused is running", {
    active <- shiny::reactiveVal(NULL)
    states <- list()
    testthat::local_mocked_bindings(workflowOmicsManagedActions = function(omic_type) list(step = list(active = active)))
    testthat::local_mocked_bindings(toggleState = function(id, condition, ...) states[[length(states) + 1L]] <<- list(id, condition),
        .package = "shinyjs")
    shiny::testServer(function(input, output, session) registerOmicCommitButtonState("transcriptomics", "finalize_qc"), {
        session$flushReact()
        expect_length(states, 0L)
        active(list(operation = "trx_qc_figures"))
        session$flushReact()
        expect_equal(states[[1L]], list("finalize_qc", FALSE))
        active(list(operation = "lipid_final_pca"))
        session$flushReact()
        expect_equal(states[[2L]], list("finalize_qc", TRUE))
        active(list(operation = "lipid_log2"))
        session$flushReact()
        expect_equal(states[[3L]], list("finalize_qc", FALSE))
        active(NULL)
        session$flushReact()
        expect_equal(states[[4L]], list("finalize_qc", TRUE))
    })
})

test_that("the correlation buttons and Finalize QC are registered", {
    expect_true(any(grepl("registerOmicCommitButtonState", deparse(body(registerOmicQcFinalize)))))
    expect_true(any(grepl("skip_correlation_filter", deparse(body(runOmicNormServer)))))
})

test_that("without a managed session nothing is registered", {
    testthat::local_mocked_bindings(workflowOmicsManagedActions = function(omic_type) NULL)
    expect_null(registerOmicCommitButtonState("metabolomics", "finalize_qc"))
})
