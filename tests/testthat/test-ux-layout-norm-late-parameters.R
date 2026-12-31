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

test_that("the record's RUV answer replaces whatever the table said", {
    record <- function(...) reportRecordFacts(parameterRecord(c("lipid_raw_data_s4", "lipid_ruv_corrected"),
        c("lipid_design_builder", "lipid_ruv"), list(lipid_ruv = list(...))))
    applied <- replace(omicsFile, 11L, "* Status: Applied")
    expect_identical(studyParameterOmicsStatus(omicsFile, record(ruv_applied = TRUE)), applied)
    expect_identical(studyParameterOmicsStatus(applied, record(ruv_applied = FALSE)), omicsFile)
    expect_identical(studyParameterOmicsStatus(applied, record(ruv_design = "groups_all_features", ruv_applied = TRUE,
        k_per_assay = list(LCMS_Pos = 1L)))[[11L]], "* Status: RUV factors in the model: 1; values tested not corrected")
    # a step that records no answer: the table's own, and never a "Not Applied" the record did not give
    expect_identical(studyParameterOmicsStatus(applied, record()), applied)
    expect_identical(studyParameterOmicsStatus(omicsFile, record())[[11L]], "* Status: not recorded")
})

writtenParameters <- function(class, args) {
    folder <- withr::local_tempdir()
    object <- methods::new(class)
    object@args <- args
    suppressMessages(utils::capture.output(createWorkflowArgsFromConfig(workflow_name = "synthetic",
        source_dir_path = folder, final_s4_object = object)))
    readLines(file.path(folder, "study_parameters.txt"))
}

ruvStatus <- function(lines) lines[[match("RUV-III Batch Correction:", lines) + 2L]]

test_that("negative controls given by name or by TRUE and FALSE are counted, and RUV is applied", {
    for (class in c("MetaboliteAssayData", "LipidomicsAssayData")) {
        for (ctrl in list(c("a", "b", NA), c(TRUE, FALSE, TRUE, NA))) {
            lines <- writtenParameters(class, list(ruv_number_k = list(LCMS_Pos = 1L), ruv_grouping_variable = "group",
                ctrl = list(LCMS_Pos = ctrl)))
            expect_identical(ruvStatus(lines), "* Status: Applied", info = class)
            expect_true("    - LCMS_Pos: k=1, controls=2" %in% lines, info = class)
            single <- writtenParameters(class, list(ruv_number_k = 1L, ruv_grouping_variable = "group", ctrl = ctrl))
            expect_true("* Control features: 2" %in% single, info = class)
        }
    }
})

test_that("a value that cannot be read is not recorded, and Not Applied needs no correction in the table", {
    for (class in c("MetaboliteAssayData", "LipidomicsAssayData")) {
        lines <- writtenParameters(class, list(ruv_number_k = list(LCMS_Pos = 1L), ctrl = list(LCMS_Pos = 3.5)))
        expect_identical(ruvStatus(lines), "* Status: Applied", info = class)
        expect_true("    - LCMS_Pos: k=1, controls=not recorded" %in% lines, info = class)
        # the whole RUV read fails (k is not a value)
        expect_identical(ruvStatus(writtenParameters(class, list(ruv_number_k = mean))), "* Status: not recorded", info = class)
        expect_identical(ruvStatus(writtenParameters(class, list(normalisation_method = "none"))), "* Status: Not Applied",
            info = class)
    }
})
