# A change of the comparisons alone leaves the finished differential analysis Done, with one plain line that says so.
library(testthat)

test_that("only the comparisons changed: the step stays Done and the line says what the results are for", {
    testthat::local_mocked_bindings(workflowDaResultStatus = function(manager) "current")
    bus <- shiny::reactiveValues(config_list = list(), contrasts_tbl = data.frame(contrasts = "KO-WT"),
        tab_status = list(setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_analysis = "complete", session_summary = "pending"))
    save <- function(contrasts, ...) applyOmicsDesignUnchanged(bus, list(contrasts_tbl = data.frame(contrasts = contrasts),
        config_list = list()), "differential_analysis", notify = function(...) NULL, ...)
    shiny::isolate({
        save(c("KO-WT", "OE-WT"))
        # the stored status is as before; what is shown is Done
        expect_identical(bus$tab_status$differential_analysis, "pending")
        facts <- omicSavedFacts(bus)
        expect_identical(facts$tab_status$differential_analysis, "complete")
        expect_true(facts$comparisons_changed)
        states <- omicFactStates("lipidomics", facts)
        expect_identical(states$state[states$key == "differential_analysis"], "done")
        said <- function(open) omicWorkflowNextLine("lipidomics", NULL, open, facts, states, NULL)$text %||% ""
        expect_match(said("design_matrix"), "The comparisons on Design have changed since the analysis was run", fixed = TRUE)
        expect_no_match(said("quality_control"), "The comparisons on Design", fixed = TRUE)
        # the differential page says it once, in its result card
        expect_no_match(said("differential_analysis"), "The comparisons on Design", fixed = TRUE)
        # back to the tested comparisons: Done without the line
        save("KO-WT")
        facts <- omicSavedFacts(bus)
        expect_identical(facts$tab_status$differential_analysis, "complete")
        expect_false(facts$comparisons_changed)
    })
})

test_that("results that no longer hold, or a formula carried by the save, leave the analysis to be run", {
    status <- "current"
    testthat::local_mocked_bindings(workflowDaResultStatus = function(manager) status)
    bus <- shiny::reactiveValues(config_list = list(), contrasts_tbl = data.frame(contrasts = "KO-WT"),
        tab_status = list(design_matrix = "complete", differential_expression = "complete"))
    save <- function(contrasts, ...) applyOmicsDesignUnchanged(bus, list(contrasts_tbl = data.frame(contrasts = contrasts),
        config_list = list()), "differential_expression", notify = function(...) NULL, ...)
    shiny::isolate({
        save("OE-WT")
        status <- "stale"
        expect_identical(omicSavedFacts(bus)$tab_status$differential_expression, "pending")
        status <- "current"
        bus$tab_status$differential_expression <- "complete"
        save("KO-WT", quiet = TRUE)
        expect_identical(omicSavedFacts(bus)$tab_status$differential_expression, "pending")
    })
})

test_that("a new run whose results are not saved on disk is not shown as done", {
    testthat::local_mocked_bindings(workflowDaResultStatus = function(manager) "current")
    bus <- shiny::reactiveValues(config_list = list(), contrasts_tbl = data.frame(contrasts = "KO-WT"),
        tab_status = list(design_matrix = "complete", differential_expression = "complete"))
    shiny::isolate({
        applyOmicsDesignUnchanged(bus, list(contrasts_tbl = data.frame(contrasts = "OE-WT"), config_list = list()),
            "differential_expression", notify = function(...) NULL)
        expect_identical(omicSavedFacts(bus)$tab_status$differential_expression, "complete")
        protDaMarkNotDone(bus)
        facts <- omicSavedFacts(bus)
        expect_identical(facts$tab_status$differential_expression, "pending")
        expect_false(facts$comparisons_changed)
    })
})
