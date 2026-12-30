# DIA with limpa saves no "normalized" state: a run that finished must still count as finished on the page, through the
# real pass-through, in process and as the managed tab drives it. Fixtures and actions are those of
# test-kit244-limpa-pass-through.R. Synthetic data only.
library(testthat)

for (part in parse(testthat::test_path("test-kit244-limpa-pass-through.R")))
    if (is.call(part) && identical(part[[1L]], as.name("<-"))) eval(part)

limpaDonePress <- function(fixture, norm, managed) {
    said <- new.env()
    press <- function() shiny::isolate(runProtNormNormalizationWorkflow(kit244Input(), fixture$workflow, norm, fixture$paths,
        "proteomics", "core", generatePostNormalizationQcFn = kit244Noop, generateRuvCorrectedQcFn = kit244Noop,
        getRuvGroupingVariableFn = function() "group", showNotificationFn = kit244Noop,
        handleErrorFn = function(error) said$error <- conditionMessage(error), messageFn = kit244Noop))
    # The managed tab's runner: the actions of the press, each delivered; the figures themselves are not drawn here.
    runner <- list(run = function(actions, failed = NULL) for (action in actions())
        if (is.function(action$deliver)) action$deliver(NULL))
    kit244Quiet(if (!managed) press() else testthat::with_mocked_bindings(press(),
        workflowOmicsManagedActions = function(omic_type) runner,
        protNormFiguresAction = function(source, aesthetics, figures = "stage", deliver = function(result) NULL, ...)
            list(deliver = deliver),
        protNormLimpaCompositeAction = function(...) list(), .package = "MultiScholaR"))
    said$error
}

for (managed in c(FALSE, TRUE)) {
    test_that(paste("DIA with limpa: a finished run counts as finished,", if (managed) "managed" else "in process"), {
        kit244NeedLimpa()
        fixture <- kit244Start("in process")
        norm <- shiny::reactiveValues()
        expect_null(limpaDonePress(fixture, norm, managed))
        bus <- shiny::reactiveValues(tab_status = list(quality_control = "complete"), state_manager = fixture$manager,
            state_update_trigger = 0)
        rec <- normLayoutRecord()
        shiny::testServer(normLayoutServer("proteomics", norm, bus, rec), {
            look <- function(step) {
                bus$state_update_trigger <- shiny::isolate(bus$state_update_trigger) + 1
                session$flushReact()
                text <- paste(as.character(session$getOutput("bar_status")$html),
                    as.character(session$getOutput("norm_card")$html))
                message("LIMPADONE ", step, " | on: ", paste(names(rec$on)[unlist(rec$on)], collapse = " "))
                expect_true(isTRUE(shiny::isolate(norm$normalization_complete)), info = step)
                expect_no_match(text, "did not finish|Not run yet|No result yet", info = step)
                text
            }
            on <- function(button) isTRUE(rec$on[[button]])
            expect_match(look("after the run"), "neither applied nor skipped", fixed = TRUE)
            expect_true(on("apply_correlation_filter"))
            expect_true(on("skip_correlation_filter"))
            expect_false(on("export_filtered_session"))
            expect_true(is.na(shiny::isolate(kit244Correlate(fixture, norm, "in process", 0.5, "C1"))$error))
            norm$correlation_filtering_complete <- TRUE # as the tab's own observer does after it
            look("after the filter")
            expect_true(on("apply_ruv_covariates"))
            expect_true(on("export_filtered_session"))
            expect_true(is.na(shiny::isolate(kit244RuvCovariates(fixture, norm, "in process", "covariates"))))
            look("after Compute")
            expect_true(on("export_filtered_session"))
        })
        # A result that is really gone (Quality Control taken back to DPC Quantification) is still told.
        kit244Quiet(withDIAStateScope(fixture$manager, function()
            selectDIAStateReference(fixture$manager, "protein_dpc_quant")))
        shiny::isolate(forgetProtNormReplacedResult(fixture$workflow, norm))
        expect_false(shiny::isolate(norm$normalization_complete))
        expect_true(shiny::isolate(norm$run_unfinished))
    })
}

test_that("DIA with limpa: a result of a table no longer in use is not claimed after a failed run", {
    kit244NeedLimpa()
    fixture <- kit244LimpaOwner(upto = "protein_dpc_quant")
    manager <- fixture$manager
    norm <- shiny::reactiveValues()
    expect_null(limpaDonePress(fixture, norm, FALSE))
    expect_true(shiny::isolate(norm$normalization_complete))
    # Between-Sample Normalisation on top of the table the run read.
    kit244Quiet(withDIAStateScope(manager, function() {
        applied <- computeDIAReferenceProteinNormalisation(manager, getDIAStateReference(manager), list(norm_method = "none"))
        setDIAStepProvenance(manager, "protein_between_sample_normalisation", "whole", "norm_method", NULL,
            values = list(norm_method = "none"))
        finishDIAReferenceProteinStep(fixture$workflow, applied, publish = FALSE)
    }))
    testthat::local_mocked_bindings(runDIAReferenceLimpaNormalisationPassThrough = function(...) stop("engine stopped"))
    expect_match(limpaDonePress(fixture, norm, FALSE), "engine stopped", fixed = TRUE)
    expect_false(shiny::isolate(norm$normalization_complete))
    expect_true(shiny::isolate(norm$run_unfinished))
})
