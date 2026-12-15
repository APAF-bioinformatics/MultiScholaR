# KIT-323 (F1): the Integration server must not take `session$userData$workflow_data`, the slot the proteomics shell
# owns (bus_registration "userData"). On the base commit (a88e15702) mod_integration_server wrote that slot, so after
# proteomics and then Integration started in one session the slot held the Integration bus, which has no `config_list`:
# `workflowConfigEnvironment()` then resolved NULL and the in-process proteomics QC steps stopped on "config_list is
# not a list". Both servers register their bus before the early return for missing project paths, so none is needed.
test_that("KIT-323: starting Integration after proteomics leaves proteomics' bus in the session slot", {
    withr::local_options(MultiScholaR.integration_gui = TRUE)
    both <- function(id) {
        shiny::moduleServer(id, function(input, output, session) {
            mod_omic_workflow_server("prot", list(), "proteomics", "kit323", config = omicGuiConfig("proteomics"))
            proteomics_bus <- session$userData$workflow_data
            proteomics_bus$config_list <- list(marker = "proteomics")
            mod_integration_server("int", list(), "integration", "kit323")
            list(proteomics_bus = proteomics_bus, slot = session$userData$workflow_data,
                config = shiny::isolate(get("config_list", envir = workflowConfigEnvironment())))
        })
    }
    shiny::testServer(both, {
        result <- session$returned
        expect_false(is.null(result$proteomics_bus))
        expect_identical(result$slot, result$proteomics_bus)
        expect_identical(result$config, list(marker = "proteomics"))
    })
})
