# G1-32 (S-8): on DIA without the Q-value filter every step that carries the identifications on asks first, once per
# import; an Undo of the filter or a new import makes it ask again; no step is refused.

qvalueAskSteps <- list(
    list(server = "mod_prot_qc_peptide_sample_server", button = "apply_sample_filter", confirm = "sample_without_qvalue",
        runs = "runPeptideSampleApplyObserver"),
    list(server = "mod_prot_qc_peptide_replicate_server", button = "apply_replicate_filter",
        confirm = "replicate_without_qvalue", runs = "runPeptideReplicateApplyObserver"),
    list(server = "mod_prot_qc_peptide_impute_server", button = "apply_imputation", confirm = "imputation_without_qvalue",
        runs = "runPeptideImputationApplyObserver"),
    list(server = "mod_prot_qc_peptide_intensity_server", button = "apply_intensity_filter",
        confirm = "intensity_without_qvalue", runs = "runPeptideIntensityApplyObserver"),
    list(server = "mod_prot_qc_peptide_log2_server", button = "apply_log2_matrix", confirm = "log2_without_qvalue",
        runs = "runPeptideLog2ApplyObserver"),
    list(server = "mod_prot_qc_peptide_accession_server", button = "apply_peptide_accession",
        confirm = "accession_without_qvalue", runs = "runPeptideAccessionApplyObserver"),
    list(server = "mod_prot_qc_protein_rollup_server", button = "apply_iq_rollup", confirm = "iq_rollup_without_qvalue",
        runs = "runProteinIqRollupApplyObserver"))

# Presses the step's button, then the question's, and counts the runs after each press.
qvaluePress <- function(step, history, type = "DIA", again = NULL) {
    ran <- new.env(parent = emptyenv())
    ran$n <- 0L
    mocks <- list(function(...) ran$n <- ran$n + 1L)
    names(mocks) <- step$runs
    do.call(testthat::local_mocked_bindings, c(mocks, list(.env = environment())))
    testthat::local_mocked_bindings(refuseMissingReplicateNumber = function(...) FALSE)
    data <- shiny::reactiveValues(state_manager = list(workflow_type = type, getHistory = function() history))
    seen <- integer()
    shiny::testServer(get(step$server), args = list(workflow_data = data, omic_type = "proteomics",
        experiment_label = "x"), {
        press <- function(id, value) do.call(session$setInputs, stats::setNames(list(value), id))
        press(step$button, 1); seen <<- c(seen, ran$n)
        press(step$confirm, 1); seen <<- c(seen, ran$n)
        press(step$button, 2); seen <<- c(seen, ran$n)
        if (!is.null(again)) {
            again(data)
            press(step$button, 3); seen <<- c(seen, ran$n)
        }
    })
    seen
}

for (step in qvalueAskSteps) {
    test_that(paste(step$server, "asks once before going on without the Q-value filter"), {
        expect_identical(qvaluePress(step, "raw_data_s4"), c(0L, 1L, 2L))
    })
}

test_that("with the Q-value filter applied no step asks", {
    for (step in qvalueAskSteps) {
        expect_identical(qvaluePress(step, c("raw_data_s4", "qvalue_filtered"))[[1L]], 1L, info = step$server)
    }
})

test_that("a new import or a loaded session makes the question come again", {
    for (change in c("analysis_restart", "native_session_restored", "new_data_at")) {
        counts <- qvaluePress(qvalueAskSteps[[1L]], "raw_data_s4", again = function(data) data[[change]] <- 1L)
        expect_identical(counts, c(0L, 1L, 2L, 2L), info = change)
    }
})

test_that("a design save without new data does not ask again", {
    counts <- qvaluePress(qvalueAskSteps[[1L]], "raw_data_s4", again = function(data) data$design_matrix <- data.frame(a = 1))
    expect_identical(counts, c(0L, 1L, 2L, 3L))
})

test_that("an Undo of the Q-value filter makes the question come again", {
    caught <- new.env(parent = emptyenv())
    testthat::local_mocked_bindings(installQcUndoGuard = function(input, id, workflow_data, target, undo) caught$undo <- undo,
        runPeptideQvalueRevertObserver = function(...) NULL)
    data <- shiny::reactiveValues(state_manager = list(workflow_type = "DIA", getHistory = function() "raw_data_s4"))
    shiny::testServer(mod_prot_qc_peptide_qvalue_server, args = list(workflow_data = data, omic_type = "proteomics",
        experiment_label = "x"), {
        session$userData$qc_qvalue_declined <- qcQvalueAnswerKey(data)
        caught$undo()
        expect_null(session$userData$qc_qvalue_declined)
    })
})

test_that("the answer given at one step holds for the next one", {
    session <- shiny::MockShinySession$new()
    data <- list(state_manager = list(workflow_type = "DIA_LIMPA", getHistory = function() "raw_data_s4"))
    shiny::withReactiveDomain(session, {
        expect_false(qcQvalueLimitApplied(session, data, "a"))
        session$userData$qc_qvalue_declined <- qcQvalueAnswerKey(data)
        expect_true(qcQvalueLimitApplied(session, data, "b"))
    })
})
