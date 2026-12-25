# G1-32 and G4-11 follow-on: an imputation that was skipped is named with the steps not applied, and each tab whose step
# is done is marked.

test_that("a skipped imputation is named as not applied", {
    history <- c("raw_data_s4", "qvalue_filtered", "imputed")
    expect_false("Imputation" %in% qcStepsNotApplied(history, "proteomics", "DIA"))
    expect_true("Imputation" %in% qcStepsNotApplied(history, "proteomics", "DIA", skipped = "imputed"))
    path <- withr::local_tempfile(fileext = ".json")
    record <- function(skipped) jsonlite::write_json(list(omic_type = "proteomics", workflow = "DIA",
        steps = list(list(state = "qvalue_filtered"), list(state = "imputed", outcomes = list(skipped = skipped)))),
        path, auto_unbox = TRUE)
    record(TRUE)
    expect_match(qcStepsReportSentence(path), "Imputation", fixed = TRUE)
    record(FALSE)
    expect_false(grepl("Imputation", qcStepsReportSentence(path), fixed = TRUE))
    skipped <- function(status) qcSkippedSteps(list(getHistory = function() history))
    expect_identical(skipped(), character()) # a state that cannot be read counts as applied
})

test_that("an imputation the step skipped by itself is recorded as skipped", {
    record <- list(config = list(imputation_summary = list(status = "skipped",
        skip_reason = "technical_replicate_column_not_declared")))
    expect_true(workflowRecordStepOutcomes(NULL, "imputed", "peptide_imputation", record, list())$skipped)
    record$config$imputation_summary$status <- "applied"
    expect_null(workflowRecordStepOutcomes(NULL, "imputed", "peptide_imputation", record, list())$skipped)
})

test_that("the tabs of the done steps are marked, within their own module", {
    css <- as.character(omicQcDoneMarks(c("initial", "metab_intensity_filtered"), "metabolomics", "m-dynamic_qc_tabs"))
    expect_match(css, '#m-dynamic_qc_tabs a[data-value="Intensity Filter"]::after', fixed = TRUE)
    expect_false(grepl("Duplicate Resolution", css, fixed = TRUE))
    expect_null(omicQcDoneMarks("initial", "metabolomics", "m-dynamic_qc_tabs"))
})

test_that("the session's own state says that the imputation was skipped", {
    root <- withr::local_tempdir()
    object <- makeWorkflowCheckpointPeptide(readWorkflowCheckpointRecipe("small"))
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "g132b-skip", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager))
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType("DIA")
    suppressMessages(manager$saveState("raw_data_s4", object, list(), "g132b fixture"))
    expect_identical(qcSkippedSteps(manager), character())
    suppressMessages(manager$saveState("imputed", object, list(imputation_summary = list(status = "skipped")), "skipped"))
    expect_identical(qcSkippedSteps(manager), "imputed")
    expect_match(qcProteinCompleteSentence(manager, 3L, "protein_replicate_filtered"), "Imputation", fixed = TRUE)
})
