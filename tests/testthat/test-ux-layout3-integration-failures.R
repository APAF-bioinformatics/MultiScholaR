# P-6: what the Record page says after a press whose save of the results fails.
library(testthat)

intFailedPress <- function(code, env = parent.frame()) {
    dir <- withr::local_tempdir(.local_envir = env)
    report <- file.path(dir, "integration_report.docx")
    writeLines("the saved report", report)
    local_mocked_bindings(
        integrationWriteRecordBundle = function(...) list(directory = dir, files = report, methods = "Methods."),
        .package = "MultiScholaR", .env = env)
    manager <- list(.context = list(snapshot = list(exports = stats::setNames(list(list(results = TRUE)),
        INTEGRATION_MODEL_OPERATION))))
    bus <- shiny::reactiveValues(state_manager = NULL, integration_model = NULL, integration_results = NULL,
        integration_enrichment = NULL, tab_status = list())
    shiny::isolate({
        bus$integration_save_results <- function() NULL
    })
    list(dir = dir, manager = manager, bus = bus)
}

test_that("after a failed second press the top line names the button again, not that the integration is finished", {
    set <- intFailedPress()
    bus <- set$bus
    shell <- integrationGuiConfig()$shell
    keys <- vapply(shell$tabs, `[[`, character(1), "status_key")
    line <- function() {
        facts <- list(tab_status = stats::setNames(as.list(rep("complete", length(keys))), keys),
            page_states = shiny::isolate(bus$page_states), integration_results = list(), integration_record = list(),
            integration_enrichment = list(), state_manager = set$manager)
        frame <- shiny::isolate(integrationFrameValues("test", list(results_dir = "results"), facts,
            shell$tabs[[match("integration_record", keys)]]$value, shell))
        paste(frame$next_step$text, collapse = " ")
    }
    shiny::testServer(mod_integration_record_server, args = list(workflow_data = bus, paths = list(results_dir = set$dir),
        withProgressFn = function(message, value, expr) force(expr)), {
        session$flushReact()
        bus$state_manager <- set$manager
        bus$integration_model <- list(reference = 1)
        session$setInputs(save = 1)
        session$flushReact()
        expect_match(line(), "The integration is finished", fixed = TRUE)
        bus$integration_save_results <- function() list(sentence = "The disk is full.", detail = NULL)
        session$setInputs(save = 2)
        session$flushReact()
        expect_false(grepl("The integration is finished", line(), fixed = TRUE))
        expect_match(line(), "press Save the results and write the report", fixed = TRUE)
    })
})

test_that("a failed save after a new training still says the report in the folder was made before it", {
    set <- intFailedPress()
    bus <- set$bus
    words <- integrationRecordTexts()
    shiny::testServer(mod_integration_record_server, args = list(workflow_data = bus, paths = list(results_dir = set$dir),
        withProgressFn = function(message, value, expr) force(expr)), {
        session$flushReact()
        bus$state_manager <- set$manager
        bus$integration_model <- list(reference = 1)
        session$setInputs(save = 1)
        session$flushReact()
        when <- integrationTimeText(saved$saved_at)
        bus$integration_model <- list(reference = 2)
        session$flushReact()
        bus$integration_save_results <- function() list(sentence = "The disk is full.", detail = NULL)
        session$setInputs(save = 2)
        session$flushReact()
        said <- gsub("&#39;", "'", output$record_status$html)
        expect_match(said, sprintf(words[["record_results_failed"]], "The disk is full."), fixed = TRUE)
        expect_match(said, sprintf(words[["record_earlier"]], when), fixed = TRUE)
    })
})
