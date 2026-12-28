# Results that are removed take the "not saved" marker with them; and a session of another analysis ends the open
# analysis' failed RUV-III request before the steps and the load message are decided.
library(testthat)

local({
    for (e in parse(testthat::test_path("test-kit276-ruv-superseded.R"))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, parent.frame(2L))
    }
})

test_that("an unsaved run is forgotten when a new normalisation removes its results, or changes the data", {
    testthat::local_mocked_bindings(usesWorkflowReferenceStates = function(...) TRUE,
        usesDIAReferenceStates = function(...) TRUE, isDIAResultManifest = function(...) TRUE,
        workflowDaResultStatus = function(...) "stale",
        getWorkflowStateReference = function(...) list(entity_id = "a"))
    manager <- list(current_state = "normalized", .context = list(snapshot = list(da_results = NULL)))
    unsaved <- function(results = list(1)) {
        tab <- withDaRunState(shiny::reactiveValues(da_results_list = results, analysis_complete = !is.null(results)))
        shiny::isolate(setDaRunState(tab, "unsaved", "NOT saved"))
        tab
    }
    shiny::isolate({
        # an omic that holds rows
        tab <- unsaved()
        bus <- shiny::reactiveValues(state_manager = manager, tab_status = list(differential_analysis = "pending"))
        omicDaFollowHead(bus, tab, omicGuiConfig("lipidomics")$da)
        expect_null(tab$da_results_list)
        expect_null(daRunState(tab)$unsaved)
        # proteomics
        tab <- unsaved()
        invalidateDIAVisibleResults(tab, bus)
        expect_null(tab$da_results_list)
        expect_null(daRunState(tab)$unsaved)
    })
    # nothing on the page to remove: the data the run was made on have changed
    data <- "first"
    testthat::local_mocked_bindings(daRunSignature = function(...) list(data))
    bus <- shiny::reactiveValues(state_update_trigger = 0)
    tab <- unsaved(NULL)
    shiny::testServer(function(input, output, session) {
        shiny::isolate(noteDaRunUnsaved(tab, bus, "NOT saved"))
        registerDaRunRefusalReset(tab, bus)
    }, {
        bus$state_update_trigger <- 1
        session$flushReact()
        expect_identical(shiny::isolate(daRunState(tab)$unsaved), "NOT saved")
        data <<- "second"
        bus$state_update_trigger <- 2
        session$flushReact()
        expect_null(shiny::isolate(daRunState(tab)$unsaved))
    })
})
