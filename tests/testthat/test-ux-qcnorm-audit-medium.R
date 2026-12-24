# Audit of the qcnorm lane, medium and minor findings.

auditFixture <- function(env = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = env)
    object <- makeWorkflowCheckpointPeptide(readWorkflowCheckpointRecipe("small"))
    utils::capture.output(config <- readConfigFile(system.file("config", "config.ini", package = "MultiScholaR"),
        create_workers = FALSE))
    config$globalParameters$workflow_type <- "DIA"
    config$fixture <- object@args$fixture
    object@args <- config
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "audit", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager), envir = env)
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType("DIA")
    suppressMessages(manager$saveState("raw_data_s4", object, list(), "audit fixture"))
    newWorkflowCompletionWorkflow(manager, NULL)
}

test_that("Protein Evidence after a rollup without the Q-value filter says it cannot run, and what to do", {
    workflow <- auditFixture()
    shown <- character()
    testthat::local_mocked_bindings(showModal = function(ui, ...) shown <<- c(shown, as.character(ui)), .package = "shiny")
    session <- list(ns = identity)
    expect_false(qcQvalueLimitApplied(session, workflow, "go", evidence = TRUE))
    expect_match(shown[[1L]], "Go on without it", fixed = TRUE)
    suppressMessages(withWorkflowStateScope(workflow$state_manager, function() runPeptideRollupApplyStep(workflow)))
    expect_false(qcQvalueLimitApplied(session, workflow, "go", evidence = TRUE))
    expect_match(shown[[2L]], "Protein Evidence cannot run yet", fixed = TRUE)
    expect_match(shown[[2L]], "then the Precursor Rollup again", fixed = TRUE)
    expect_false(grepl("Go on without it", shown[[2L]], fixed = TRUE))
    expect_error(suppressWarnings(suppressMessages(withWorkflowStateScope(workflow$state_manager, function()
        runProteinPeptideApplyStep(workflow, 1, 2)))))
    suppressMessages(withWorkflowStateScope(workflow$state_manager, function() {
        runPeptideQvalueApplyStep(workflow, 0.01, 0.01, TRUE)
        runPeptideRollupApplyStep(workflow)
        runProteinPeptideApplyStep(workflow, 1, 2)
    }))
    expect_true("protein_peptide_filtered" %in% as.character(unlist(workflow$state_manager$getHistory())))
})

test_that("a feature with a blank annotation stays in the data through internal-standard normalisation", {
    table <- tibble::tibble(id = c("IS_1", "a", "b"), annotation = c("IS_1", NA, "b"), S1 = c(10, 5, 50),
        S2 = c(20, 15, 60))
    fields <- list(design_matrix = data.frame(Run = c("S1", "S2")), sample_id = "Run", annotation_id_column = "annotation",
        internal_standard_regex = "^IS_")
    for (omic in c("lipid", "metab")) {
        object <- if (omic == "lipid") {
            do.call(methods::new, c(list("LipidomicsAssayData", lipid_data = list(A = table), lipid_id_column = "id"), fields))
        } else do.call(methods::new, c(list("MetaboliteAssayData", metabolite_data = list(A = table),
            metabolite_id_column = "id"), fields))
        result <- suppressWarnings(suppressMessages(normaliseUntransformedData(object, method = "ITSD")))
        out <- methods::slot(result, if (omic == "lipid") "lipid_data" else "metabolite_data")$A
        expect_identical(sort(out$id), c("a", "b"), info = omic)
    }
})

test_that("advice is not given on an approach that cannot be chosen, and names what it depends on", {
    advice <- function(id, ...) omicNormRuvAdvice(list(id = id, note = "", ...), "lipids")
    expect_identical(advice("groups_all_features", unavailable_now = "no"), "Not available")
    expect_identical(advice("technical_replicates", status = "unavailable"), "Not available")
    expect_identical(advice("batch_in_model"), "If you entered a batch")
    expect_identical(advice("groups_all_features_batch"), "If you entered a batch")
    expect_identical(advice("none"), "If you expect no unwanted variation")
    expect_identical(advice("first_pass_nulls"),
        "Only if few lipids change and your groups are spread evenly over the batches")
})

test_that("after Skip the final figure is not called filtered", {
    expect_identical(omicNormFinalQcHeading(list(correlation_filtering_complete = FALSE)),
        "Your samples now (not filtered yet)")
    expect_identical(omicNormFinalQcHeading(list(correlation_filtering_complete = TRUE, post_norm_obj = 1,
        correlation_filtered_obj = 1)), "Your samples (filter skipped: all kept)")
    expect_identical(omicNormFinalQcHeading(list(correlation_filtering_complete = TRUE, post_norm_obj = 1,
        correlation_filtered_obj = 2)), "Your samples after the filter")
})

test_that("a repeated Run with the RUV-III result in place does not say that it has not run", {
    mode <- protNormLimpaNoticeMode(list(), list(state_manager = list(current_state = "ruv_covariates")),
        list(ruv_mode = "covariates"))
    expect_false(grepl("has not run", buildProtNormCompletionNotification(mode), fixed = TRUE))
    mode <- protNormLimpaNoticeMode(list(), list(state_manager = list(current_state = "peptide_count_filtered")),
        list(ruv_mode = "covariates"))
    expect_match(buildProtNormCompletionNotification(mode), "has not run yet", fixed = TRUE)
})

test_that("long caption lines are wrapped", {
    lines <- strsplit(pcaFeatureCaption(515L, 5000L, 0.9, "Values: log2."), "\n", fixed = TRUE)[[1L]]
    expect_lte(max(nchar(lines)), 62L)
})

test_that("the help texts say where the pattern is matched", {
    expect_match(omicGuiConfig("lipidomics")$qc$texts[["itsd_pattern_help"]], "annotation column", fixed = TRUE)
    expect_match(omicNormItsdUnreadableText(), "or the ID column", fixed = TRUE)
    expect_match(as.character(mod_trx_qc_filter_ui("f")), "for a smallest group above 10", fixed = TRUE)
})

test_that("the processing history follows steps taken elsewhere", {
    history <- c("initial", "metab_raw_data_s4")
    workflow_data <- list(state_manager = list(getHistory = function() history))
    shiny::testServer(function(input, output, session) registerOmicQcStateHistory(output, workflow_data, session), {
        expect_match(as.character(output$state_history$html), "saved</span>\\s*<span[^>]*> \\(current\\)")
        history <<- c(history, "metab_qc_complete")
        session$elapse(3100)
        expect_match(as.character(output$state_history$html), "finished</span>\\s*<span[^>]*> \\(current\\)")
    })
})
