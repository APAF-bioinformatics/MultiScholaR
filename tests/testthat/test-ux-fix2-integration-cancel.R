# UX review G4-18: a model that trains on the worker can be cancelled, and Train is off meanwhile.
library(testthat)

test_that("cancelling drops the queued actions and stops the running one as cancelled", {
    seen <- new.env()
    local_mocked_bindings(
        workflowSessionApplication = function(session) list(),
        installWorkflowManagedStep = function(...) {
            step <- new.env()
            seen$active <- NULL
            step$active <- function() seen$active
            step$pending <- function() NULL
            step$apply <- function(parameters, operation_name, context = NULL, input = NULL) {
                seen$applied <- c(seen$applied, operation_name)
                seen$active <- list(operation = operation_name)
            }
            step$cancel <- function(reason) {
                seen$reason <- reason
                seen$active <- NULL
            }
            step
        },
        .package = "MultiScholaR")
    session <- new.env()
    session$userData <- new.env()
    runner <- installWorkflowOmicsActions(session, NULL, "integration", "label", list())
    runner$run(list(list(operation = "first")))
    runner$run(list(list(operation = "queued")))
    runner$cancel()
    expect_identical(seen$reason, "cancelled")
    runner$run(list(list(operation = "next")))
    expect_identical(seen$applied, c("first", "next"))
})

test_that("Cancel training stops the runner, says so, and leaves the tab ready for another press", {
    local_mocked_bindings(
        integrationModelParameters = function(...) list(),
        integrationModelSettings = function(...) list(),
        integrationConfirmationRecord = function(...) list(),
        integrationModelPrecheck = function(...) list(request = list(), source = NULL, parameters = list()),
        .package = "MultiScholaR")
    fake <- new.env()
    fake$run <- function(actions, done = NULL, failed = NULL, dropped = NULL) fake$ran <- length(actions)
    fake$cancel <- function() fake$cancelled <- TRUE
    bus <- shiny::reactiveValues(state_manager = NULL, integration_alignment = NULL, tab_status = list())
    shiny::testServer(mod_integration_model_server, args = list(workflow_data = bus, paths = list(),
        probe = function() list(available = TRUE)), {
        session$userData$workflow_omics_actions <- list(integration = fake)
        bus$state_manager <- list()
        session$flushReact()
        bus$integration_alignment <- list(parameters = list(), samples = data.frame(sample = "S1"))
        session$flushReact()
        session$setInputs(run = 1)
        expect_identical(fake$ran, 1L)
        expect_match(output$cancel_area$html, "Cancel training", fixed = TRUE)
        session$setInputs(cancel = 1)
        expect_true(isTRUE(fake$cancelled))
        expect_match(output$run_status$html, "Training was cancelled", fixed = TRUE)
        expect_null(output$cancel_area)
        expect_null(bus$integration_model)
        session$setInputs(run = 2)
        expect_false(grepl("Training was cancelled", output$run_status$html, fixed = TRUE))
    })
})
