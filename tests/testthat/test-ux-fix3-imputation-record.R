# study_parameters.txt on DIA, iq MaxLFQ says what the run's imputation did, as the report does. Made-up data only.
library(testthat)

imputationRecord <- function(outcomes = NULL, description = "", complete = TRUE) {
  step <- function(state, order, outcomes = list(), description = "") list(state = state, operation = state,
    order = order, description = description, parameters = list(), outcomes = outcomes,
    dimensions = list(rows = 10L, columns = 6L))
  steps <- if (complete) list(step("raw_data_s4", 1L)) else list(step("normalized", 1L))
  if (!is.null(outcomes)) steps <- c(steps, list(step("imputed", 2L, outcomes, description)))
  list(steps = steps)
}

imputationStudyLine <- function(record) {
  folder <- withr::local_tempdir()
  testthat::local_mocked_bindings(buildWorkflowAnalysisRecord = function(...) record,
    usesDIAReferenceStates = function(...) TRUE, .package = "MultiScholaR")
  utils::capture.output(createWorkflowArgsFromConfig("made-up", source_dir_path = folder,
    workflow_data = list(state_manager = structure(list(), class = "DIAStateAdapter"),
      config_list = list(globalParameters = list(workflow_type = "DIA"))), omic_type = "proteomics"))
  lines <- readLines(file.path(folder, "study_parameters.txt"))
  lines[[grep("^Quantity Analysed:", lines) + 2L]]
}

imputationCases <- list(
  imputed = list(record = imputationRecord(list(imputed_rows = 3L, imputation_status = "applied")),
    study = "missing peptide values were imputed from technical replicates", report = "were imputed within"),
  skipped_by_user = list(record = imputationRecord(list(skipped = TRUE, imputation_status = "skipped"),
    "Missing value imputation skipped by user (missing values kept for IQ)"),
    study = "was skipped, so no missing value was imputed", report = "was not applied"),
  no_technical_replicates = list(record = imputationRecord(
    list(skipped = TRUE, imputation_status = "skipped", imputed_rows = 0L),
    "Skipped imputation from technical replicates: no_eligible_technical_replicate_groups"),
    study = "was skipped, so no missing value was imputed", report = "was not applied"),
  nothing_to_fill = list(record = imputationRecord(list(imputed_rows = 0L, imputation_status = "applied")),
    study = "filled no missing value", report = "none was imputed"),
  old_session = list(record = imputationRecord(complete = FALSE),
    study = "is not recorded for this analysis", report = "is not recorded"),
  no_record = list(record = NULL, study = "is not recorded for this analysis", report = "is not recorded"))

test_that("study_parameters.txt and the report say the same about the imputation", {
  for (name in names(imputationCases)) {
    case <- imputationCases[[name]]
    line <- imputationStudyLine(case$record)
    expect_match(line, case$study, fixed = TRUE, info = name)
    expect_no_match(line, "missing values are imputed", fixed = TRUE, info = name)
    folder <- withr::local_tempdir()
    if (!is.null(case$record)) jsonlite::write_json(case$record, file.path(folder, "analysis_record.json"),
      auto_unbox = TRUE, null = "null")
    expect_match(reportImputationText(reportStepFacts(folder)), case$report, fixed = TRUE, info = name)
  }
})
