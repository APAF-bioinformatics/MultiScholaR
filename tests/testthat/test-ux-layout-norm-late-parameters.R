# study_parameters.txt names the steps of the analysed table only. Synthetic records.
library(testthat)

parameterRecord <- function(states, operations = states, outcomes = list()) list(steps = Map(function(state, operation) {
    list(state = state, operation = operation, outcomes = outcomes[[operation]] %||% list())
}, states, operations))

parameterSections <- list(srlQvalueProteotypicPeptideClean = list(qvalue_threshold = 0.01),
    removeRowsWithMissingValuesPercent = list(groupwise_percentage_cutoff = 50), ruvIII_C_Varying = list(ruv_number_k = 2),
    globalParameters = list(workflow_type = "LFQ"), rollupFn = list(a = 1))

test_that("a step not applied is one line without settings; settings that are not a step stay", {
    facts <- reportRecordFacts(parameterRecord(c("protein_s4_initial", "protein_intensity_filtered")))
    out <- studyParameterStepSections(parameterSections, parameterSections, facts, "LFQ")
    for (sections in out[c("s4_params", "config_list")]) {
        expect_identical(names(sections), c("removeRowsWithMissingValuesPercent", "globalParameters", "rollupFn"))
    }
    expect_identical(out$lines, c("Q-Value Filter: not applied in this analysis", "RUV-III: not applied in this analysis"))
    expect_length(out$unknown, 0L)
})

test_that("where the record does not say, the settings stay under a line that says so", {
    facts <- reportRecordFacts(parameterRecord("protein_intensity_filtered"))
    out <- studyParameterStepSections(parameterSections, list(), facts, "DIA")
    expect_identical(out$s4_params, parameterSections)
    expect_length(out$lines, 0L)
    expect_identical(out$unknown, c(srlQvalueProteotypicPeptideClean = "Q-Value Filter", ruvIII_C_Varying = "RUV-III"))
    lines <- studyParameterMarkUnknown(c("[srlQvalueProteotypicPeptideClean]", "  qvalue_threshold = 0.01", "",
        "ruvIII C Varying:", "  Ruv Number K: 2"), out$unknown)
    expect_identical(lines[c(2L, 6L)], paste0("  # ", c("Q-Value Filter", "RUV-III"),
        ": not recorded whether this step was applied. Settings of the project:"))
    # a scripted call without a record: as before
    expect_identical(studyParameterStepSections(parameterSections, list(), studyParameterFacts(NULL, NULL), "DIA")$s4_params,
        parameterSections)
})

test_that("every report template reads a marked file as it read the unmarked one", {
    plain <- c("Workflow Parameters:", "-------------------", "", "  Parameters from Final S4 Object:",
        "  --------------------------------", "[removeRowsWithMissingValuesPercent]", "  groupwise_percentage_cutoff = 50", "",
        "[normaliseBetweenSamples]", "  method = cyclicloess", "", "Additional Configuration Parameters:",
        "-----------------------------------", "removeRowsWithMissingValuesPercent:", "  Groupwise Percentage Cutoff: 50")
    marked <- studyParameterMarkUnknown(plain, c(removeRowsWithMissingValuesPercent = "Protein Intensity Filter",
        normaliseBetweenSamples = "Between-Sample Normalisation"))
    expect_length(marked, length(plain) + 3L)
    templates <- list.files(system.file("reports", package = "MultiScholaR"), "_report[.]rmd$", recursive = TRUE,
        full.names = TRUE)
    read <- 0L
    for (template in templates) {
        code <- readLines(template, warn = FALSE)
        start <- grep("^ReadStudyParamsNew <- function", code)
        if (!length(start)) next
        end <- start + which(code[-seq_len(start)] == "}")[[1L]]
        env <- new.env(parent = globalenv())
        env$d66_log <- function(...) NULL
        eval(parse(text = code[start:end]), env)
        files <- replicate(2L, withr::local_tempfile())
        writeLines(plain, files[[1L]])
        writeLines(marked, files[[2L]])
        expect_identical(env$ReadStudyParamsNew(files[[2L]]), env$ReadStudyParamsNew(files[[1L]]), info = basename(template))
        read <- read + 1L
    }
    expect_identical(read, 6L)
})

omicsFile <- c("ITSD Normalization:", "-------------------", "* Applied: No", "", "Log Transformation:",
    "------------------", "* Applied: No", "", "RUV-III Batch Correction:", "-------------------------",
    "* Status: Not Applied")

test_that("lipid and metabolite status lines say not recorded where the record does not say", {
    for (prefix in c("lipid", "metab")) {
        complete <- reportRecordFacts(parameterRecord(paste0(prefix, "_raw_data_s4"), paste0(prefix, "_design_builder")))
        expect_identical(studyParameterOmicsStatus(omicsFile, complete), omicsFile)
        older <- reportRecordFacts(parameterRecord(paste0(prefix, "_normalized"), paste0(prefix, "_between_sample_normalisation")))
        expect_identical(studyParameterOmicsStatus(omicsFile, older)[c(3L, 7L, 11L)], c("* Whether applied: not recorded", "* Whether applied: not recorded", "* Status: not recorded"))
    }
    expect_identical(studyParameterOmicsStatus(omicsFile, NULL), omicsFile)
})

test_that("RUV factors in the model are said so, per assay", {
    record <- function(k, ...) reportRecordFacts(parameterRecord(c("lipid_raw_data_s4", "lipid_ruv_corrected"),
        c("lipid_design_builder", "lipid_ruv"),
        list(lipid_ruv = list(ruv_design = "groups_all_features", k_per_assay = k, ...))))
    expect_identical(studyParameterOmicsStatus(omicsFile, record(list(LCMS_Pos = 1L)))[[11L]],
        "* Status: RUV factors in the model: 1; values tested not corrected")
    expect_identical(studyParameterOmicsStatus(omicsFile, record(list(LCMS_Pos = 1L, LCMS_Neg = 2L)))[[11L]],
        "* Status: RUV factors in the model: 1 (assay LCMS_Pos), 2 (assay LCMS_Neg); values tested not corrected")
    expect_identical(studyParameterOmicsStatus(omicsFile,
        record(list(LCMS_Pos = 1L), ruv_applied_per_assay = list(LCMS_Pos = FALSE))), omicsFile)
    expect_identical(studyParameterOmicsStatus(omicsFile, record(list(LCMS_Pos = 0L))), omicsFile)
})
