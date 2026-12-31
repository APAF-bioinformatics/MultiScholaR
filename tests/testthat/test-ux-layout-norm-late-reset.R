# What a Reset, a changed table or a route without Compute must no longer say. Synthetic.
library(testthat)

resetManager <- function(state, workflow = "DIA_LIMPA", id = "1") structure(list(current_state = state,
    workflow_type = workflow, .context = list(snapshot = list(state_history = list(state),
        states = stats::setNames(list(list(entity_id = id)), state), step_provenance = list()))), class = "DIAStateAdapter")

test_that("limpa: an earlier RUV sentence is said only while the table is the RUV step's own", {
    for (state in c("ruv_covariates", "ruv_corrected")) {
        expect_false(omicNormRuvOutOfDate(resetManager(state), "proteomics"), info = state)
    }
    # after a Reset, a filter applied again, a quality control change, a new import
    for (state in c("peptide_count_filtered", "correlation_filtered", "protein_replicate_filtered", "protein_s4_initial")) {
        expect_true(omicNormRuvOutOfDate(resetManager(state), "proteomics"), info = state)
    }
    expect_false(omicNormRuvOutOfDate(resetManager("correlation_filtered", "DIA"), "proteomics"))
    expect_false(omicNormRuvOutOfDate(resetManager("lipid_normalized", "lipidomics"), "lipidomics"))
})

test_that("Reset forgets the earlier run's RUV result", {
    normData <- list2env(list(ruv_design_result = list(design = "groups_all_features"), ruv_record_result = list()))
    bus <- list2env(list(tab_status = list()))
    resetProtNormReactiveState(normData, bus)
    expect_null(normData$ruv_design_result)
    expect_null(normData$ruv_record_result)
})

test_that("after a stopped run, only DIA with limpa is sent to the Compute button", {
    facts <- list(ruv_open = TRUE, filter_open = FALSE, state = "not_ready")
    for (page in c("differential", "enrichment_analysis")) {
        for (route in list(list("proteomics", "DIA"), list("proteomics", "TMT"), list("proteomics", "LFQ"),
            list("lipidomics", NULL), list("metabolomics", NULL), list("transcriptomics", NULL))) {
            key <- omicOwedKey(route[[1L]], route[[2L]], page, facts)
            expect_identical(key, paste0(page, ".not_ready.run"), info = paste(route, collapse = " "))
            expect_no_match(omicNextStepTexts()[[key]][[1L]], "Compute", fixed = TRUE)
        }
        key <- omicOwedKey("proteomics", "DIA_LIMPA", page, facts)
        expect_identical(key, paste0(page, ".not_ready.ruv"))
        expect_match(omicNextStepTexts()[[key]][[1L]], "Compute RUV-III Covariates", fixed = TRUE)
    }
})

test_that("the double protein IDs message goes when the quality control table changes", {
    for (changed in c(FALSE, TRUE)) {
        data <- shiny::reactiveValues(normalization_complete = FALSE, run_unfinished = TRUE, run_reason = NULL)
        bus <- shiny::reactiveValues(tab_status = list(quality_control = "complete"),
            state_manager = resetManager("protein_replicate_filtered", "DIA"), state_update_trigger = 1)
        shiny::testServer(normLayoutServer("proteomics", data, bus, normLayoutRecord()), {
            session$flushReact()
            data$run_reason <- protNormDuplicateIdText()
            session$flushReact()
            bus$state_update_trigger <- 2
            if (changed) bus$state_manager <- resetManager("protein_replicate_filtered", "DIA", id = "2")
            session$flushReact()
            expect_identical(is.null(data$run_reason), changed)
            expect_identical(isTRUE(data$run_unfinished), !changed)
        })
    }
})

test_that("limpa covariates text names no factor column when there is no factor", {
    for (k in c(0L, 2L)) {
        normData <- list2env(list(best_k = k, control_genes_index = c(TRUE, TRUE),
            ruv_optimization_result = list(best_percentage = NULL, replicate_structure = "group")))
        said <- NULL
        suppressMessages(finishProtNormRuvCovariates("accepted", "covariates", list2env(list()), NULL, normData,
            renderTextFn = function(text) said <<- text, showNotificationFn = function(...) NULL,
            messageFn = function(...) NULL))
        expect_identical(grepl("(W", said, fixed = TRUE), k > 0L, info = k)
    }
})
