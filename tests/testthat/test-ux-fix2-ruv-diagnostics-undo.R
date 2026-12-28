# After "Undo last step" the Normalization page keeps no RUV diagnostics of the run that was undone.

test_that("an Undo reads the diagnostics of the table now held again", {
    before <- list(cheap = list(stage = "before"))
    testthat::local_mocked_bindings(readRuvDiagnosticsOfHead = function(manager) list(before = before),
        workflowOmicsManagedActions = function(...) NULL)
    manager <- structure(list(), class = "DIAStateAdapter")
    bus <- shiny::reactiveValues(state_manager = manager, analysis_undone = NULL, ruv_control_list = NULL)
    norm <- shiny::reactiveValues(ruv_diagnostics = list(before = before, after = list(cheap = list(stage = "after"))),
        ruv_diagnostics_pending = "after", ruv_run_finished = NULL, ruv_diagnostics_head = "head")
    config <- omicGuiConfig("transcriptomics")
    shiny::testServer(function(input, output, session) {
        registerOmicNormRuvDiagnosticsRequests(input, NULL, bus, NULL, norm, function(...) NULL, config)
    }, {
        session$flushReact()
        bus$analysis_undone <- list(count = 1L, steps = "normalization")
        session$flushReact()
        expect_identical(shiny::isolate(norm$ruv_diagnostics), list(before = before))
        expect_identical(shiny::isolate(norm$ruv_diagnostics_pending), "before")
    })
})
