# Audit probes (run only on the audit branch).
library(testthat)
for (x in parse(testthat::test_path("test-integration-gui.R"))) if (is.call(x) && identical(x[[1L]], as.name("<-"))) eval(x)
test_that("AUDIT B1: an omic saved again after the import can be imported again", {
    testthat::skip_if_not(workflowOwnerCapable(), "store")
    project <- intGuiSmallProject(); bus <- intGuiBus()
    withr::defer(if (!is.null(shiny::isolate(bus$state_manager))) closeWorkflowStateOwner(shiny::isolate(bus$state_manager)))
    shiny::testServer(mod_integration_import_server, args = list(workflow_data = bus, paths = project$paths), {
        session$flushReact()
        session$setInputs(views = bus$integration_scan$views$view); session$setInputs(import = 1)
        expect_false(is.null(bus$integration_import))
        biological <- c("A_1", "A_2", "A_3", "B_1", "B_2")
        values <- rbind(P1 = c(10, 11, 12, 13, 14), P2 = c(5, 7, 6, 9, 8), P3 = c(1, 1.5, 2, 2.5, 3.5)) + 1
        colnames(values) <- paste0("p", 1:5)
        intGuiInput(project$root, "proteomics", list(proteomics = values), intGuiSamples(colnames(values), biological))
        session$setInputs(rescan = 1)
        expect_identical(bus$integration_scan$omics$status, c("ready", "changed"))
        expect_true(is.null(output$import_why) || !nzchar(output$import_why))
        expect_false(identical(bus$page_states$integration_import$state, "done"))
    })
})
test_that("AUDIT B2: the short methods text claims no test where none was made", {
    bus <- intRecJourney(intRecProject())$bus
    built <- jsonlite::fromJSON(jsonlite::toJSON(buildWorkflowAnalysisRecord(shiny::isolate(bus$state_manager), Sys.time()),
        auto_unbox = TRUE, digits = I(17), null = "null", na = "null"), simplifyVector = FALSE)
    cat("\nAUDIT SHORT:", integrationMethodsShort(built), "\n")
    built$analyses$integration_mofa_model$integration$claim_limit$applies <- TRUE
    built$analyses$integration_mofa_model$integration$claim_limit$group_corrected <- list("proteomics")
    text <- integrationMethodsShort(built); cat("\nAUDIT CLAIM:", text, "\n")
    expect_false(grepl("p-values adjusted across the factors", text, fixed = TRUE))
})
