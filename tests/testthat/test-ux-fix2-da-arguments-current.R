# study_parameters.txt names the comparisons and thresholds of the analysis run, not of the first one on the table.

uxaTable <- function(contrasts) data.frame(contrasts = contrasts, stringsAsFactors = FALSE)

# The analysis record's differential analysis block, as `buildWorkflowAnalysisRecord` writes it.
uxaRecord <- function(contrasts, qvalue = 0.05) list(analyses = list(differential_abundance = list(
  parameters = list(list(name = "qvalue", value = encodeWorkflowRecordValue(qvalue)),
    list(name = "lfc", value = encodeWorkflowRecordValue(0))),
  contrasts = lapply(contrasts, function(x) list(contrasts = sub("-", " - ", x), full_format = x)))))

# The file written after a first analysis of B - A, where the last one (the record's) was of `contrasts`.
uxaWritten <- function(contrasts, qvalue, envir = parent.frame()) {
  fixture <- protNormCoreOwner(envir)
  workflow <- new.env(parent = emptyenv())
  table <- data.frame(contrasts = "groupB - groupA", friendly_names = "B_vs_A", full_format = "groupB-groupA",
    stringsAsFactors = FALSE)
  reference <- withDIAStateScope(fixture$manager, function() {
    commitDIADaArguments(fixture$manager, list(da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, formula_string = "~ 0 + group"),
      workflow, table, "Protein.Group")
    getDIAStateReference(fixture$manager)
  })
  testthat::local_mocked_bindings(buildWorkflowAnalysisRecord = function(...) uxaRecord(contrasts, qvalue),
    .package = "MultiScholaR", .env = envir)
  folder <- withr::local_tempdir(.local_envir = envir)
  path <- protNormCoreQuiet(withDIAStateScope(fixture$manager, function() {
    utils::capture.output(written <- createWorkflowArgsFromConfig("aside", source_dir_path = folder,
      final_s4_object = reference, workflow_data = fixture$workflow, omic_type = "proteomics"))
    written
  }))
  readLines(path)
}

uxaHash <- function(contrasts) workflowRecordValueText(encodeWorkflowRecordValue(uxaTable(contrasts)))

test_that("study_parameters.txt names the comparisons of the last analysis", {
  skip_if_not(workflowOwnerCapable())
  text <- uxaWritten("groupA-groupB", 0.01)
  tables <- grep("contrasts.tbl.*table:", text, ignore.case = TRUE, value = TRUE)
  expect_gt(length(tables), 0L)
  expect_true(all(endsWith(tables, uxaHash("groupA-groupB"))), info = paste(tables, collapse = " | "))
  thresholds <- grep("da.q.val.thresh", text, ignore.case = TRUE, value = TRUE)
  expect_gt(length(thresholds), 0L)
  expect_true(all(grepl("0[.]01$", thresholds)), info = paste(thresholds, collapse = " | "))
})

test_that("every comparison of the last analysis is named, and the parameters of other steps are left alone", {
  sections <- list(differentialAbundanceAnalysis = list(contrasts_tbl = uxaTable("groupB-groupA"), da_q_val_thresh = 0.05),
    other = list(da_q_val_thresh = 0.2))
  out <- studyParameterAnalysedValues(sections, uxaRecord(c("groupA-groupB", "groupB-groupA"), 0.01))
  expect_identical(out$differentialAbundanceAnalysis$contrasts_tbl, uxaTable(c("groupA-groupB", "groupB-groupA")))
  expect_identical(out$differentialAbundanceAnalysis$da_q_val_thresh, 0.01)
  expect_identical(out$other, sections$other)
  # without a recorded analysis the sections are printed as they are
  expect_identical(studyParameterAnalysedValues(sections, NULL), sections)
})

# The thresholds of the analysis settings are those analysed; with no analysis they are not stated.
uxaDeLines <- function(record, envir = parent.frame()) {
  fixture <- protNormCoreOwner(envir)
  fixture$workflow$config_list <- list(deAnalysisParameters = list(formula_string = "~ 0 + group", treat_lfc_cutoff = 0,
    de_q_val_thresh = 0.05, da_significance_method = "bh"))
  testthat::local_mocked_bindings(buildWorkflowAnalysisRecord = function(...) record, .package = "MultiScholaR", .env = envir)
  folder <- withr::local_tempdir(.local_envir = envir)
  path <- protNormCoreQuiet(withDIAStateScope(fixture$manager, function() {
    utils::capture.output(written <- createWorkflowArgsFromConfig("aside", source_dir_path = folder,
      workflow_data = fixture$workflow, omic_type = "proteomics"))
    written
  }))
  # With an analysis record the configuration is listed by title ("De Q Val Thresh"), else by name.
  grep("de.q.val.thresh|treat.lfc.cutoff|da.significance.method", readLines(path), value = TRUE, ignore.case = TRUE)
}

test_that("study_parameters.txt states the thresholds analysed", {
  skip_if_not(workflowOwnerCapable())
  lines <- uxaDeLines(list(analyses = list(differential_abundance = list(parameters = list(
    list(name = "qvalue", value = encodeWorkflowRecordValue(0.01)),
    list(name = "lfc", value = encodeWorkflowRecordValue(0.5)),
    list(name = "significance_method", value = encodeWorkflowRecordValue("storey"))),
    contrasts = list(list(contrasts = "groupB - groupA", full_format = "groupB-groupA"))))))
  expect_length(lines, 3L)
  expect_match(lines[grep("de.q.val.thresh", lines, ignore.case = TRUE)], "0.01", fixed = TRUE)
  expect_match(lines[grep("treat.lfc.cutoff", lines, ignore.case = TRUE)], "0.5", fixed = TRUE)
  expect_match(lines[grep("da.significance.method", lines, ignore.case = TRUE)], "storey", fixed = TRUE)
})

test_that("study_parameters.txt states no threshold where nothing was analysed", {
  skip_if_not(workflowOwnerCapable())
  expect_length(uxaDeLines(list(analyses = list())), 0L)
})
