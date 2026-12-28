# Copy and Generate Report ask first when no differential analysis has been run (G3-43).

uxqCalls <- function(status = "none", refused = character(), env = parent.frame()) {
    refusal <- function(name) function(...) if (name %in% refused) rlang::abort("refused") else invisible(TRUE)
    testthat::local_mocked_bindings(usesWorkflowReferenceStates = function(...) TRUE,
        workflowDaResultStatus = function(...) status, assertWorkflowSummaryHeadFinal = refusal("head"),
        assertWorkflowSummaryDaCurrent = refusal("da"), assertWorkflowDaPublicationComplete = refusal("publication"),
        assertWorkflowSummarySaveCurrent = refusal("save"), assertWorkflowSummaryEnrichmentCurrent = refusal("enrichment"),
        .package = "MultiScholaR", .env = env)
}

test_that("the question is asked only without a differential analysis and without a refusal", {
    ask <- function(action) omicSummaryAsksWithoutDa(action, list(state_manager = NULL), "lipidomics", list())
    local({
        uxqCalls()
        expect_true(ask("copy"))
        expect_true(ask("report"))
    })
    local({
        uxqCalls("current")
        expect_false(ask("copy"))
    })
    local({
        uxqCalls(refused = "da")
        expect_false(ask("copy"))
        expect_false(ask("report"))
    })
    local({
        # a copy that would be refused for its missing design matrix is not asked about
        uxqCalls()
        root <- withr::local_tempdir()
        lacking <- function() omicSummaryAsksWithoutDa("copy", list(state_manager = NULL), "lipidomics",
            list(source_dir = root), "Design Matrix")
        expect_false(lacking())
        writeLines("x", file.path(root, "design_matrix.tab"))
        expect_true(lacking())
    })
    local({
        uxqCalls(refused = "enrichment")
        expect_true(ask("copy"))
        expect_false(ask("report"))
    })
})

for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) local({
    omic <- omic
    test_that(paste(omic, "Summary: go on acts once, cancel changes nothing"), {
        uxqCalls()
        pressed <- new.env()
        pressed$copy <- 0L
        testthat::local_mocked_bindings(omicSummaryCopyPress = function(...) pressed$copy <- pressed$copy + 1L,
            workflowPressRefused = function(...) FALSE, .package = "MultiScholaR")
        config <- omicGuiConfig(omic)$summary
        root <- withr::local_tempdir()
        writeLines("Run\tgroup\nS1\tA", file.path(root, "design_matrix.tab"))
        shiny::testServer(mod_omic_summary_server, args = list(id = "s", project_dirs = stats::setNames(list(list(base_dir = root,
            source_dir = root)), omic), omic_type = omic, experiment_label = "uxq",
            workflow_data = shiny::reactiveValues(), config = config), {
            session$setInputs(experiment_label = "uxq", description = "d")
            session$setInputs(copy_to_publication = 1)
            expect_identical(pressed$copy, 0L)
            session$setInputs(without_da_cancel = 1)
            session$setInputs(without_da_go = 1)
            expect_identical(pressed$copy, 0L)
            session$setInputs(copy_to_publication = 2)
            session$setInputs(without_da_go = 2)
            session$setInputs(without_da_go = 3)
            expect_identical(pressed$copy, 1L)
        })
    })
})

# G2-G6 A4: an empty experiment label is said under the field, and nothing is saved or copied.
for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) local({
    omic <- omic
    test_that(paste(omic, "Summary: Save and Copy with an empty label say so and do nothing"), {
        pressed <- new.env()
        pressed$n <- 0L
        press <- function(...) pressed$n <- pressed$n + 1L
        testthat::local_mocked_bindings(omicSummaryCopyPress = press, omicSummarySave = press,
            omicSummaryAsksWithoutDa = function(...) FALSE, workflowPressRefused = function(...) FALSE,
            .package = "MultiScholaR")
        config <- omicGuiConfig(omic)$summary
        root <- withr::local_tempdir()
        shiny::testServer(mod_omic_summary_server, args = list(id = "s", project_dirs = stats::setNames(list(list(
            base_dir = root, source_dir = root)), omic), omic_type = omic, experiment_label = NULL,
            workflow_data = shiny::reactiveValues(), config = config), {
            shown <- function() paste(as.character(output$experiment_label_missing$html), collapse = "")
            session$setInputs(experiment_label = "", description = "d")
            session$setInputs(save_workflow_args = 1)
            expect_match(shown(), "Enter an experiment label first. Nothing was saved.", fixed = TRUE)
            session$setInputs(copy_to_publication = 1)
            expect_match(shown(), "Enter an experiment label first. Nothing was copied.", fixed = TRUE)
            expect_identical(pressed$n, 0L)
            session$setInputs(experiment_label = "uxl")
            expect_no_match(shown(), "Enter an experiment label")
            session$setInputs(copy_to_publication = 2)
            expect_identical(pressed$n, 1L)
        })
    })
})
