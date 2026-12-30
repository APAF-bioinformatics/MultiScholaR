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
