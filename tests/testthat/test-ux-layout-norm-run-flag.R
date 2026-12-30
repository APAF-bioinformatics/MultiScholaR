# The Normalisation page says the run is running from its press to its end, not by the name of the step that happens to be
# active: figure steps of the run count, the same figures drawn on entering the tab do not.
library(testthat)

# A runner as the page reads it: the active action and the run's flag.
runFlagSession <- function(omic, data, bus, rec) {
    function(input, output, session) {
        act <- shiny::reactiveVal(NULL)
        flag <- shiny::reactiveVal(FALSE)
        session$userData$act <- act
        session$userData$flag <- flag
        session$userData$workflow_omics_actions <- stats::setNames(list(list(step = list(active = act), sequence = flag)), omic)
        normLayoutServer(omic, data, bus, rec)(input, output, session)
    }
}

runFlagHtml <- function(session, id) as.character(session$getOutput(id)$html)

test_that("a figure step of the run keeps bar, card and state on running until the run ends", {
    steps <- list(lipidomics = "lipid_qc_figures", metabolomics = "metab_composite_figure", transcriptomics = "trx_qc_figures")
    for (omic in names(steps)) for (normalised in c(FALSE, TRUE)) {
        data <- shiny::reactiveValues(normalization_complete = normalised, correlation_filtering_complete = FALSE)
        bus <- shiny::reactiveValues(tab_status = list(quality_control = "complete"))
        shiny::testServer(runFlagSession(omic, data, bus, normLayoutRecord()), {
            session$userData$flag(TRUE)
            session$userData$act(list(operation = steps[[omic]]))
            session$flushReact()
            info <- paste(omic, normalised)
            expect_identical(shiny::isolate(bus$page_states$normalization$state), "running", info = info)
            expect_match(runFlagHtml(session, "bar_status"), "Other buttons are paused", fixed = TRUE, info = info)
            expect_match(runFlagHtml(session, "norm_card"), "Normalisation is running", fixed = TRUE, info = info)
            session$userData$flag(FALSE)
            session$userData$act(NULL)
            session$flushReact()
            expect_no_match(runFlagHtml(session, "norm_card"), "is running", fixed = TRUE, info = info)
            if (normalised) expect_match(runFlagHtml(session, "norm_card"), "Normalisation done", fixed = TRUE)
        })
    }
})

test_that("the same figures drawn on entering the tab do not say running; another step is not called the normalisation", {
    data <- shiny::reactiveValues(normalization_complete = TRUE, correlation_filtering_complete = FALSE)
    bus <- shiny::reactiveValues(tab_status = list(quality_control = "complete"))
    shiny::testServer(runFlagSession("lipidomics", data, bus, normLayoutRecord()), {
        session$userData$act(list(operation = "lipid_qc_figures"))
        session$flushReact()
        expect_match(runFlagHtml(session, "norm_card"), "Normalisation done", fixed = TRUE)
        # Run is off and says why while any step of the omic runs, a preview of the filter too.
        session$userData$act(list(operation = "lipid_filter_preview"))
        session$flushReact()
        expect_match(session$getOutput("run_normalization_why"), "A step is still running.", fixed = TRUE)
        expect_match(runFlagHtml(session, "norm_card"), "Normalisation done", fixed = TRUE)
        session$userData$act(list(operation = "lipid_pearson"))
        session$flushReact()
        expect_match(runFlagHtml(session, "norm_card"), "A step is running", fixed = TRUE)
        expect_no_match(runFlagHtml(session, "norm_card"), "Normalisation is running", fixed = TRUE)
    })
})

# The real runner, over a managed step that only records what is active.
runFlagInstalled <- function(made) {
    function(input, output, session) {
        testthat::local_mocked_bindings(
            workflowSessionApplication = function(session) list(active = NULL),
            installWorkflowManagedStep = function(session, input, workflow_data, operation, publication, ui, deliver, read_result) {
                active <- shiny::reactiveVal(NULL)
                made$ui <- ui
                made$deliver <- function() {
                    active(NULL)
                    ui$delivered()
                }
                made$fail <- function() {
                    active(NULL)
                    ui$failed(simpleError("engine stopped"))
                }
                list(active = active, pending = function() NULL, cancel = function(...) active(NULL),
                    apply = function(parameters, operation, ...) active(list(operation = operation)))
            })
        session$userData$runner <- installWorkflowOmicsActions(session, shiny::reactiveValues(), "lipidomics", "x", list())
    }
}

test_that("the run's flag is cleared at the end, after a failure and after a cancel", {
    action <- list(operation = "lipid_qc_figures", parameters = list(), context = NULL, deliver = function(result) NULL)
    made <- new.env()
    shiny::testServer(runFlagInstalled(made), {
        runner <- session$userData$runner
        flag <- function() shiny::isolate(runner$sequence())
        start <- function(done = NULL) {
            runner$sequence(TRUE)
            runner$run(list(action, action), done = done)
            session$flushReact()
        }
        start()
        expect_true(flag())
        made$deliver()
        session$flushReact()
        expect_true(flag())
        made$deliver()
        session$flushReact()
        expect_false(flag())
        start()
        made$fail()
        session$flushReact()
        expect_false(flag())
        start()
        runner$cancel()
        session$flushReact()
        expect_false(flag())
        # Set, but nothing could start: it does not stay.
        runner$sequence(TRUE)
        session$flushReact()
        expect_false(flag())
    })
})

test_that("the filter preview is not asked for while the run goes", {
    asked <- new.env()
    asked$n <- 0L
    flag <- shiny::reactiveVal(TRUE)
    testthat::local_mocked_bindings(
        isSavedWorkflowReference = function(x, ...) !is.null(x),
        workflowSessionApplication = function(session) list(active = NULL),
        workflowOmicsManagedActions = function(omic) list(step = list(active = function() NULL), sequence = flag),
        workflowOmicsDisplay = function(...) {
            asked$n <- asked$n + 1L
            NULL
        })
    data <- shiny::reactiveValues(normalization_complete = TRUE, correlation_filtering_complete = FALSE,
        post_norm_obj = list(entity_id = "table"))
    bus <- shiny::reactiveValues(state_manager = structure(list(), class = "DIAStateAdapter"), state_update_trigger = 1)
    shiny::testServer(function(input, output, session) {
        session$userData$preview <- registerOmicNormFilterPreview(input, session, bus, data, "lipidomics")
    }, {
        session$userData$preview()
        expect_identical(asked$n, 0L)
        flag(FALSE)
        session$flushReact()
        session$userData$preview()
        expect_identical(asked$n, 1L)
    })
})

test_that("the next-step line is empty while the run goes and comes back after it", {
    for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
        data <- shiny::reactiveValues(normalization_complete = TRUE, correlation_filtering_complete = FALSE)
        config <- omicGuiConfig(omic)
        shiny::testServer(function(input, output, session) {
            flag <- shiny::reactiveVal(TRUE)
            session$userData$flag <- flag
            session$userData$workflow_omics_actions <- stats::setNames(list(list(sequence = flag)), omic)
            registerOmicNormNextStep(input, output, shiny::reactiveValues(), data, config)
        }, {
            expect_no_match(paste(session$getOutput("norm_next_step")$html, collapse = ""), "help-block", fixed = TRUE, info = omic)
            session$userData$flag(FALSE)
            session$flushReact()
            expect_match(runFlagHtml(session, "norm_next_step"),
                if (omic == "transcriptomics") "Normalisation complete." else "Step 1 of 2 done", fixed = TRUE, info = omic)
        })
    }
})

test_that("the next step of DIA with limpa is empty while the run goes", {
    data <- shiny::reactiveValues(normalization_complete = TRUE, correlation_filtering_complete = FALSE)
    bus <- shiny::reactiveValues(state_manager = list(workflow_type = "DIA_LIMPA"))
    shiny::testServer(function(input, output, session) {
        flag <- shiny::reactiveVal(TRUE)
        session$userData$flag <- flag
        session$userData$workflow_omics_actions <- list(proteomics = list(sequence = flag))
        registerProtNormNextStep(output, session, bus, data)
    }, {
        expect_no_match(paste(session$getOutput("next_step")$html, collapse = ""), "Next", fixed = TRUE)
        session$userData$flag(FALSE)
        session$flushReact()
        expect_match(runFlagHtml(session, "next_step"), "Next: apply or skip the correlation filter.", fixed = TRUE)
    })
})

test_that("the export says a step is running during a run", {
    for (omic in c("lipidomics", "metabolomics", "proteomics")) {
        button <- omicGuiConfig(omic)$norm$panels$export$button
        data <- shiny::reactiveValues(normalization_complete = TRUE, correlation_filtering_complete = TRUE)
        bus <- shiny::reactiveValues(tab_status = list(quality_control = "complete"))
        shiny::testServer(runFlagSession(omic, data, bus, normLayoutRecord()), {
            session$userData$flag(TRUE)
            session$flushReact()
            expect_match(session$getOutput(paste0(button, "_why")), "A step is still running.", fixed = TRUE, info = omic)
            session$userData$flag(FALSE)
            session$flushReact()
            expect_no_match(paste(session$getOutput(paste0(button, "_why")), collapse = ""), "still running", fixed = TRUE, info = omic)
        })
    }
})

test_that("the step list does not call Normalisation done while the run goes", {
    for (omic in c("lipidomics", "metabolomics", "transcriptomics", "proteomics")) {
        config <- omicGuiConfig(omic)
        status <- omicWorkflowInitialBus(config$shell)$tab_status
        status[c("setup_import", "quality_control", "normalization")] <- "complete"
        testthat::local_mocked_bindings(omicSavedFacts = function(...) list(tab_status = status, normalised = TRUE))
        shiny::testServer(function(input, output, session) {
            flag <- shiny::reactiveVal(TRUE)
            session$userData$flag <- flag
            session$userData$workflow_omics_actions <- stats::setNames(list(list(sequence = flag)), omic)
        }, {
            said <- function() {
                states <- shiny::isolate(omicWorkflowFrameValues(omic, "Case", list(), list(tab_status = status), NULL,
                    config$shell))$states
                states$state[states$key == "normalization"]
            }
            expect_identical(said(), "now", info = omic)
            session$userData$flag(FALSE)
            expect_identical(said(), "done", info = omic)
        })
    }
})
