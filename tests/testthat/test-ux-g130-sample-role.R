# G1-30 (VAL-1253, owner's S-6): pooled and QC samples are out of every filter decision and every differential model;
# blank and empty samples leave the design when it is saved.
library(testthat)

test_that("names are suggested by whole word, and not for names that say they are part of the experiment", {
    names_given <- c("QC1", "QC_01", "Pool-2", "pooled_3", "Blank", "empty2", "QCD1", "Poolside", "SampleQCA", "Ctrl_1",
        "blankA", "PoolA", "QCs", "LTQC_1", "BLK_1", "blanks", "SolventBlank_1", "ProcessBlank", "MethodBlank2",
        "QualityControl_1", "Poolé")
    expect_identical(suggestOmicsSampleRole(names_given), c("qc", "qc", "pooled", "pooled", "blank", "empty", "sample",
        "sample", "sample", "sample", "sample", "pooled", "qc", "qc", "blank", "blank", "blank", "blank", "blank", "qc",
        "sample"))
    experiment <- c("Empty_vector_1", "Blank_control_1", "Empty beads 1", "KO_pool_1", "sgRNA pool 2", "KO_QC")
    expect_identical(suggestOmicsSampleRole(experiment), rep("sample", 6L))
    expect_identical(suggestOmicsSampleRole("run7", "Pool"), "pooled")
    expect_identical(suggestOmicsSampleRole(paste0("run", 1:3), c("PoolQC", "PooledQC", "QCPool")), rep("qc", 3L))
})

design <- data.frame(Run = c(paste0("A", 1:3), paste0("B", 1:3), "Pool_1", "Pool_2", "Blank1"),
    group = c(rep("A", 3), rep("B", 3), "Pool", "Pool", NA), factor1 = NA_character_, tech_reps = NA_integer_,
    replicates = c(1:3, 1:3, 1:2, NA), stringsAsFactors = FALSE)
data <- list(assay = data.frame(id = c("m1", "m2"), stats::setNames(as.data.frame(matrix(1:18, 2)), design$Run)))
contrasts <- data.frame(contrast_name = c("AvB", "AvPool"), numerator = c("A", "A"), denominator = c("B", "Pool"))

test_that("a saved design marks pooled samples, removes blank ones, and offers no comparison against a pooled group", {
    # Names alone remove nothing and leave nothing out: only the confirmed types do.
    unanswered <- buildOmicsDesignSavePayload(design[1:8, ], character(), data, list(lipid_id_col = "id"), contrasts,
        list(), "~ 0 + group", idKey = "lipid_id_col")
    expect_identical(unanswered$design_matrix$sample_role, rep("sample", 8L))
    expect_identical(unanswered$contrasts_tbl$contrasts, c("groupA-groupB", "groupA-groupPool"))
    answered <- omicsAnswerSampleRoles(design, omicsSuggestedSampleRoles(design), keep = FALSE)
    saved <- buildOmicsDesignSavePayload(answered, character(), data, list(lipid_id_col = "id"), contrasts, list(),
        "~ 0 + group", idKey = "lipid_id_col")
    expect_identical(saved$design_matrix$Run, design$Run[1:8])
    expect_identical(saved$design_matrix$sample_role, c(rep("sample", 6), "pooled", "pooled"))
    expect_false("Blank1" %in% names(saved$data_cln$assay))
    expect_identical(saved$contrasts_tbl$contrasts, "groupA-groupB")
    expect_identical(saved$config_list$sampleRoles$removed_blank, "Blank1")
})

test_that("the user's choice wins over the name, and a design with nothing to say is saved as before", {
    chosen <- design[1:8, ]
    chosen$sample_role <- c(rep(NA, 6), "sample", "sample")
    settled <- settleOmicsSampleRoles(chosen)
    expect_identical(settled$pooled, character())
    expect_identical(settled$design$sample_role, rep("sample", 8))
    plain <- design[1:6, ]
    expect_identical(settleOmicsSampleRoles(plain)$design, plain)
    # An import takes only what the file says.
    expect_identical(settleOmicsSampleRoles(design, declare = FALSE)$design, design)
})

test_that("the filters count no pooled sample, and names decide only for a design that says nothing", {
    declared <- data.frame(Run = c("s1", "s2", "s3", "s4"), group = c("Poolside", "Poolside", "Ref", "Ref"),
        sample_role = c("sample", "sample", "pooled", "pooled"))
    labels <- omicsFilterGroupLabels(declared, "group", declared$Run)
    expect_identical(as.vector(omicsIntensityFilterCountedGroups(labels)), c("Poolside", "Poolside", NA, NA))
    old <- omicsFilterGroupLabels(declared[, 1:2], "group", declared$Run)
    expect_identical(omicsIntensityFilterCountedGroups(old), c(NA, NA, "Ref", "Ref"))
})

test_that("the lipid intensity filter decides without the pooled samples", {
    values <- data.frame(id = c("only_pool", "in_a"), A1 = c(NA, 50), A2 = c(NA, 60), B1 = c(NA, 70), B2 = c(NA, 80),
        P1 = c(90, NA), P2 = c(90, NA))
    d <- data.frame(Run = names(values)[-1], group = c("A", "A", "B", "B", "Mix", "Mix"),
        sample_role = c(rep("sample", 4), "pooled", "pooled"))
    kept <- lipidIntensityFilteringHelper(values, 1, 0.5, "id", sample_columns = d$Run,
        group_labels = omicsFilterGroupLabels(d, "group", d$Run), min_values_per_group = 2, min_groups = 1)
    expect_identical(kept$id, "in_a")
})

test_that("the protein replicate and missing-value filters decide without the pooled samples", {
    d <- data.frame(Run = c("A1", "A2", "B1", "B2", "P1", "P2"), group = c("A", "A", "B", "B", "Mix", "Mix"),
        sample_role = c(rep("sample", 4), "pooled", "pooled"))
    wide <- data.frame(id = c("p1", "p2"), A1 = c(10, NA), A2 = c(11, NA), B1 = c(12, NA), B2 = c(13, NA),
        P1 = c(9, 9), P2 = c(9, 9))
    long <- tidyr::pivot_longer(wide, -id, names_to = "Run", values_to = "q")
    one <- removeProteinsWithOnlyOneReplicateHelper(long, d, Run, Run, group, id, q, core_utilisation = NA, min_groups = 1L)
    expect_identical(unique(one$id), "p1")
    expect_true(all(c("P1", "P2") %in% one$Run))
    percent <- removeRowsWithMissingValuesPercentHelper(wide, cols = "id", design_matrix = d, sample_id = Run,
        row_id = id, grouping_variable = group, groupwise_percentage_cutoff = 50, max_groups_percentage_cutoff = 50,
        proteins_intensity_cutoff_percentile = 1)
    expect_identical(percent$id, "p1")
    expect_true(all(c("P1", "P2") %in% names(percent)))
})

test_that("the object a model reads has no pooled sample", {
    object <- methods::new("LipidomicsAssayData", lipid_data = data, lipid_id_column = "id",
        design_matrix = omicsAnswerSampleRoles(design[1:8, ],
            omicsSuggestedSampleRoles(design[1:8, ]), keep = FALSE), sample_id = "Run", group_id = "group",
        technical_replicate_id = "replicates", args = list())
    modelled <- omicsModelObject(object)
    expect_identical(modelled@design_matrix$Run, design$Run[1:6])
    expect_identical(names(modelled@lipid_data$assay), c("id", design$Run[1:6], "Blank1"))
})

test_that("the transcript filter and model leave pooled samples out, on TMM factors of every sample", {
    skip_if_not_installed("edgeR")
    set.seed(1253L)
    counts <- matrix(stats::rnbinom(300L * 8L, mu = 50, size = 5), 300L,
        dimnames = list(paste0("g", 1:300), c(paste0("A", 1:3), paste0("B", 1:3), "P1", "P2")))
    pdata <- data.frame(Run = colnames(counts), group = factor(c(rep("A", 3), rep("B", 3), "Pool", "Pool")),
        sample_role = c(rep("sample", 6), "pooled", "pooled"), row.names = colnames(counts))
    fit <- trxDaFit(counts, pdata, "~ 0 + group")
    expect_identical(colnames(fit$design), c("groupA", "groupB"))
    expect_identical(ncol(fit$counts), 6L)
    excluded <- pdata$sample_role != "sample"
    filtered <- trxExpressionFilter(counts, pdata$group, excluded = excluded)
    expect_identical(ncol(filtered$filtered_counts), 8L)
    expect_identical(filtered$min_sample_size, 3L)
})

test_that("a comparison naming a group that has only pooled samples leaves the builder list at once", {
    runs <- c("A1", "A2", "B1", "B2", "C1", "C2")
    start <- data.frame(Run = runs, group = rep(c("A", "B", "C"), each = 2), stringsAsFactors = FALSE)
    listed <- data.frame(contrast_name = c("A.vs.B", "A.vs.C"), numerator = c("A", "A"), denominator = c("B", "C"))
    state <- list(design_matrix = shiny::reactiveVal(start), removed_samples = shiny::reactiveVal(character()),
        contrasts = shiny::reactiveVal(listed))
    shiny::testServer(function(input, output, session) registerOmicsSampleRoleObservers(input, output, session, state), {
        session$flushReact()
        expect_identical(shiny::isolate(state$contrasts()), listed)
        session$setInputs(sample_role_runs = "C1", sample_role_type = "pooled")
        session$setInputs(set_sample_role = 1L)
        expect_identical(shiny::isolate(state$contrasts()), listed) # one ordinary sample is left in C
        session$setInputs(sample_role_runs = "C2", sample_role_type = "pooled")
        session$setInputs(set_sample_role = 2L)
        session$flushReact()
        expect_identical(shiny::isolate(state$contrasts())$contrast_name, "A.vs.B")
    })
})

test_that("the DIA-limpa quantification fits its detection curve on every sample, pooled included", {
    skip_if_not_installed("limpa")
    peptides <- local({
        utils::capture.output(value <- suppressWarnings(suppressMessages(log2TransformPeptideMatrix(calcPeptideMatrix(
            rollUpPrecursorToPeptide(makeWorkflowCheckpointPeptide(readWorkflowCheckpointRecipe("small")),
                core_utilisation = NA))))))
        value
    })
    runs <- as.character(peptides@design_matrix[[peptides@sample_id]])
    pooled <- utils::tail(runs, 2L)
    peptides@design_matrix$sample_role <- ifelse(runs %in% pooled, "pooled", "sample")
    values <- peptides@peptide_matrix
    values <- values[rowSums(is.na(values)) < ncol(values), , drop = FALSE]
    fitted <- function() {
        utils::capture.output(value <- suppressWarnings(suppressMessages(proteinMissingValueImputationLimpa(peptides,
            verbose = FALSE, engine = "limpa"))))
        unname(as.numeric(value@args$limpa_dpc_quant_results$dpc_parameters_used))
    }
    curve <- function(x) unname(as.numeric(suppressWarnings(limpa::dpc(x))$dpc))

    # VAL-1257: pooled and QC samples stay in the missing-value model.
    expect_equal(fitted(), curve(values))
})

test_that("an RNA design with a blank sample passes the save check", {
    runs <- paste0("S", 1:7)
    assays <- list(counts = cbind(data.frame(GeneID = c("G1", "G2"), GeneName = c("N1", "N2")),
        as.data.frame(matrix(1:14, nrow = 2L, dimnames = list(NULL, runs)))))
    mapping <- list(lipid_id_col = "GeneID", annotation_col = "GeneName", sample_columns = runs)
    suppressMessages(shiny::testServer(mod_omic_design_builder_server, args = list(data_tbl = function() assays,
        config_list = shiny::reactive(list(deAnalysisParameters = list(formula_string = "~ 0 + group"))),
        column_mapping = shiny::reactive(mapping), config = omicGuiConfig("transcriptomics")), {
        session$flushReact()
        for (group in c("Ctrl", "Trt")) {
            session$setInputs(new_factor = group)
            session$setInputs(add_factor = match(group, c("Ctrl", "Trt")))
        }
        session$setInputs(selected_runs = runs[1:3], factor1_select = "Ctrl", factor2_select = "",
            factor3_select = "", replicate_start = 1L, assign_metadata = 1L)
        session$setInputs(selected_runs = runs[4:7], factor1_select = "Trt", assign_metadata = 2L)
        session$setInputs(sample_role_runs = "S7", sample_role_type = "blank", set_sample_role = 1L)
        session$setInputs(formula_string = "~ 0 + group", save_results = 1L)
        saved <- result_rv()
        expect_identical(as.character(saved$design_matrix$Run), runs[1:6])
        expect_identical(saved$excluded_runs, "S7")
        expect_identical(trxDesignCheck(saved, mapping), list(valid = TRUE, errors = character()))
    }))
})

g130Quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

test_that("Save asks before a name takes effect, and keeping every sample is one button", {
    runs <- c("A1", "A2", "B1", "B2", "Blank_1")
    assays <- list(counts = cbind(data.frame(GeneID = c("G1", "G2"), GeneName = c("N1", "N2")),
        as.data.frame(matrix(1:10, nrow = 2L, dimnames = list(NULL, runs)))))
    mapping <- list(lipid_id_col = "GeneID", annotation_col = "GeneName", sample_columns = runs)
    for (button in c("sample_roles_keep", "sample_roles_use")) {
        suppressMessages(shiny::testServer(mod_omic_design_builder_server, args = list(data_tbl = function() assays,
            config_list = shiny::reactive(list(deAnalysisParameters = list(formula_string = "~ 0 + group"))),
            column_mapping = shiny::reactive(mapping), config = omicGuiConfig("transcriptomics")), {
            session$flushReact()
            for (group in c("Ctrl", "Trt")) {
                session$setInputs(new_factor = group)
                session$setInputs(add_factor = match(group, c("Ctrl", "Trt")))
            }
            session$setInputs(selected_runs = runs[1:2], factor1_select = "Ctrl", factor2_select = "",
                factor3_select = "", replicate_start = 1L, assign_metadata = 1L)
            session$setInputs(selected_runs = runs[3:5], factor1_select = "Trt", assign_metadata = 2L)
            session$setInputs(formula_string = "~ 0 + group", save_results = 1L)
            expect_null(result_rv())
            do.call(session$setInputs, stats::setNames(list(1L), button))
            saved <- result_rv()
            keep <- button == "sample_roles_keep"
            expect_identical(as.character(saved$design_matrix$Run), if (keep) runs else runs[1:4])
            expect_identical(saved$excluded_runs, if (keep) character(0) else "Blank_1")
        }))
    }
})

test_that("the protein intensity cutoffs and filter do not count marked samples", {
    set.seed(11L)
    special <- paste0("P", 1:6)
    design <- data.frame(Run = c(paste0("A", 1:3), paste0("B", 1:3), special), group = c(rep("A", 3), rep("B", 3),
        rep("Pool", 6)), sample_role = c(rep("sample", 6), rep("pooled", 6)), stringsAsFactors = FALSE)
    expect_identical(missingValueCutoffs(design, 2L, 2L), missingValueCutoffs(design[1:6, ], 2L, 2L))
    preview <- buildProteinIntensityThresholdPreview
    expect_identical(preview(design, 2, 2), preview(design[1:6, ], 2, 2))
})

test_that("pooled samples are out of the protein thresholds", {
    design <- data.frame(Run = c("A1", "A2", "B1", "B2", "P1", "P2"), group = c("A", "A", "B", "B", "Mix", "Mix"),
        sample_role = c(rep("sample", 4), "pooled", "pooled"))
    wide <- data.frame(id = paste0("p", 1:40), A1 = 101:140, A2 = 101:140, B1 = 101:140, B2 = 101:140,
        P1 = 1:40, P2 = 1:40)
    marker <- workflowReplayRuleMarkers$threshold_values_in_filter
    kept <- function() nrow(g130Quiet(removeRowsWithMissingValuesPercentHelper(wide, cols = "id", design_matrix = design,
        sample_id = Run, row_id = id, grouping_variable = group, groupwise_percentage_cutoff = 0,
        max_groups_percentage_cutoff = 0, proteins_intensity_cutoff_percentile = 50,
        temporary_abundance_column = "q")))
    low <- function() sum(nzchar(lowIntensityGroupsByProtein(wide, design, "id", "Run", "group", 50)))
    # The rule under which the threshold decides what is present (a replay of an earlier record).
    do.call(withr::local_options, stats::setNames(list(marker$earlier), marker$option))
    expect_identical(c(kept(), low()), c(20L, 20L))
})

test_that("a comparison against a group of blanks is left out, and the record follows a corrected mark", {
    d <- data.frame(Run = c("A1", "A2", "B1", "B2", "X1", "X2"), group = c("A", "A", "B", "B", "Water", "Water"),
        factor1 = NA_character_, tech_reps = NA_integer_, replicates = c(1, 2, 1, 2, 1, 2),
        sample_role = c(rep("sample", 4), "blank", "blank"), batch = c("1", "2", "1", "2", NA, NA))
    expect_identical(omicsDesignBatchMissingRuns(d), character(0))
    values <- list(a = stats::setNames(data.frame("m", matrix(1:6, 1)), c("id", d$Run)))
    listed <- data.frame(contrast_name = c("AvB", "AvWater"), numerator = c("A", "A"), denominator = c("B", "Water"))
    saved <- buildOmicsDesignSavePayload(d, character(), values, list(lipid_id_col = "id"), listed, list(), "~ 0 + group",
        idKey = "lipid_id_col")
    expect_identical(saved$contrasts_tbl$contrasts, "groupA-groupB")
    config <- recordOmicsRemovedSamples(list(), c(X1 = "blank", X2 = "blank"))
    expect_identical(config$sampleRoles$removed_blank, "X1, X2")
    expect_identical(recordOmicsRemovedSamples(config, stats::setNames(character(), character()), "X1")$sampleRoles,
        list(removed_blank = "X2"))
    expect_null(recordOmicsRemovedSamples(config, stats::setNames(character(), character()), c("X1", "X2"))$sampleRoles)
})

test_that("a group name with a hyphen or a space is read whole when comparisons are left out", {
    text <- c("groupA-QC-groupB", "groupB-groupQC", "groupA-groupPool-1", "x=groupA-groupB")
    expect_identical(omicsContrastsNaming(text, c("QC", "Pool-1"), c("A-QC", "B", "QC", "Pool-1", "A")),
        c(FALSE, TRUE, TRUE, FALSE))
})

test_that("technical replicates with different sample types are refused", {
    d <- data.frame(Run = c("A1", "A2", "B1"), tech_reps = c(1L, 1L, NA), tech_rep_group = c("A_1", "A_1", "B_1"),
        sample_role = c("sample", "pooled", "sample"))
    expect_match(omicsDesignSaveRefusal(d), "A1, A2 are technical replicates of one sample but have different sample types",
        fixed = TRUE)
    d$sample_role <- "sample"
    expect_false(any(grepl("different sample types", omicsDesignSaveRefusal(d), fixed = TRUE)))
})

test_that("a single pooled sample in its own group is not refused, and no code is shown with a refusal", {
    runs <- c("A1", "A2", "B1", "B2", "P1")
    results <- list(design_matrix = data.frame(Run = runs, group = c("A", "A", "B", "B", "Pool"),
        tech_rep_group = paste0("u", 1:5), sample_role = c(rep("sample", 4), "pooled")))
    mapping <- list(sample_columns = runs)
    expect_identical(trxDesignCheck(results, mapping), list(valid = TRUE, errors = character()))
    refused <- trxDesignCheck(results, list(sample_columns = c(runs, "Z")))
    expect_false(refused$valid)
    expect_false(grepl("trx_", refused$errors, fixed = TRUE))
})

test_that("the sample-correlation filter follows the marks, and names only where there are none", {
    set.seed(6L)
    runs <- c("A1", "A2", "A3", "K1", "K2", "K3", "M1", "M2", "M3")
    base <- stats::rnorm(200, 20, 2)
    values <- sapply(runs, function(r) base + stats::rnorm(200, 0, 0.2))
    d <- data.frame(Run = runs, group = c(rep("A", 3), rep("KO_QC", 3), rep("Mix", 3)), replicates = rep(1:3, 3))
    pairs <- function(design) {
        object <- ProteinQuantitativeData(protein_quant_table = data.frame(Protein.Ids = paste0("p", 1:200), values,
            check.names = FALSE, row.names = NULL), design_matrix = design, sample_id = "Run", group_id = "group",
            technical_replicate_id = "replicates", protein_id_column = "Protein.Ids",
            protein_id_table = data.frame(Protein.Ids = paste0("p", 1:200)), args = list())
        unique(g130Quiet(pearsonCorForSamplePairs(object, correlation_group = "group"))$group)
    }
    expect_setequal(pairs(d), c("A", "Mix"))
    d$sample_role <- c(rep("sample", 6), rep("pooled", 3))
    expect_setequal(pairs(d), c("A", "KO_QC"))
})

test_that("the reset text says what happens to sample types, and the saved note names what was marked", {
    expect_match(protDesignResetDescription("all"), "sample types", fixed = TRUE)
    expect_match(protDesignResetDescription("sample_names"), "sample types, comparisons and the formula are kept", fixed = TRUE)
    note <- omicsSavedSampleRoleNote(data.frame(Run = c("A1", "P1"), sample_role = c("sample", "pooled")),
        list(sampleRoles = list(removed_blank = "B1")))
    expect_match(note, "Pooled or QC samples: 1 (P1)", fixed = TRUE)
    expect_match(note, "removed from the analysis: 1 (B1)", fixed = TRUE)
    expect_null(omicsSavedSampleRoleNote(data.frame(Run = "A1", sample_role = "sample")))
})

test_that("the study parameters name the marked samples, and say nothing without marks", {
    source_dir <- withr::local_tempdir()
    written <- function(design) {
        path <- suppressMessages(suppressWarnings(createWorkflowArgsFromConfig(workflow_name = "proteomics",
            source_dir_path = source_dir, final_s4_object = methods::new("ProteinQuantitativeData"),
            workflow_data = list(design_matrix = design, config_list = list()))))
        readLines(path, warn = FALSE)
    }
    marked <- written(data.frame(Run = c("A1", "P1"), group = c("A", "A"), sample_role = c("sample", "pooled")))
    expect_true("Sample types:" %in% marked)
    expect_true(any(grepl("P1", marked, fixed = TRUE)))
    expect_false("Sample types:" %in% written(data.frame(Run = "A1", group = "A")))
})

test_that("(re-audit R3) a group that holds pool, QC or blank is asked about, whatever else its name says", {
    groups <- c("QC_control", "Pooled_control", "Pool control", "control_pool", "QC_KO", "Pool KO", "Blank_control",
        "Mock_QC", "QC_guide", "QC beads")
    asked <- suggestOmicsSampleRole(paste0("run", seq_along(groups)), groups)
    expect_identical(asked, c("qc", "pooled", "pooled", "pooled", "qc", "pooled", "blank", "qc", "qc", "qc"))
    expect_identical(suggestOmicsSampleRole(c("PooledSample1", "SamplePool_1", "sQC_2", "QC1a", "Solvent_1")),
        c("pooled", "pooled", "qc", "qc", "solvent"))
    ordinary <- c("Sample_1", "Control_1", "KO_2", "Solventless_1", "Spooled_1", "Liverpool_1", "SQCase", "Treated")
    expect_identical(suggestOmicsSampleRole(ordinary), rep("sample", length(ordinary)))
    # A group named so changes nothing by itself: every sample is saved as ordinary until the user answers.
    d <- data.frame(Run = c("a", "b"), group = c("QC_control", "A"))
    saved <- settleOmicsSampleRoles(d, character())
    expect_identical(saved$design$sample_role, c("sample", "sample"))
})

test_that("(re-audit R3, low) the page does not deny a suggestion that exists, and the low-intensity help reads whole", {
    d <- data.frame(Run = c("Pool_1", "A1"), group = c("Pool", "A"), sample_role = c("sample", "sample"))
    lines <- omicsBuilderSampleRoleLines(d, character())
    expect_false(any(grepl("name suggests one", lines, fixed = TRUE)))
    d <- data.frame(Run = c("A1", "A2"), group = c("A", "A"))
    expect_true(any(grepl("name suggests one", omicsBuilderSampleRoleLines(d, character()), fixed = TRUE)))
    help <- omicGuiFeatureQcTexts("lipid", "LipidomicsAssayData")[["intensity_share_help"]]
    expect_false(grepl("in the threshold and", help, fixed = TRUE))
    expect_true(grepl("are not in the differential analysis", help, fixed = TRUE))
})

test_that("(re-audit low) a partly filled imported column still gets the note for the unmarked names", {
    d <- data.frame(Run = c("Pool_1", "Blank_1", "A1"), group = c("A", "A", "A"), sample_role = c("pooled", NA, NA))
    note <- omicsImportedSampleRoleNote(d)
    expect_match(note, "Pooled or QC samples: 1 (Pool_1)", fixed = TRUE)
    expect_match(note, "pooled, QC, blank or empty: Blank_1.", fixed = TRUE)
    imported <- settleOmicsSampleRoles(d, character(), declare = FALSE)
    expect_identical(imported$design$sample_role, c("pooled", NA, NA))
})

test_that("(re-audit low) the transcriptomics sentences do not speak of imputation", {
    d <- data.frame(Run = c("A1", "P1"), sample_role = c("sample", "pooled"))
    rna <- omicsSavedSampleRoleNote(d, omic = "transcriptomics")
    expect_false(grepl("imputation", rna, fixed = TRUE))
    expect_match(rna, "normalisation", fixed = TRUE)
    expect_match(omicsSavedSampleRoleNote(d, omic = "lipidomics"), "imputation", fixed = TRUE)
})

test_that("(re-audit low) a sample renamed to a pooled name after saving is asked about again", {
    state <- list(design_matrix = shiny::reactiveVal(NULL), removed_samples = shiny::reactiveVal(character()),
        contrasts = shiny::reactiveVal(data.frame()), omic_type = "proteomics")
    server <- function(input, output, session) registerOmicsSampleRoleObservers(input, output, session, state)
    suppressMessages(shiny::testServer(server, {
        state$design_matrix(data.frame(Run = c("A1", "A2"), group = c("A", "A"), sample_role = c("sample", "sample")))
        session$flushReact()
        state$design_matrix(data.frame(Run = c("A1", "A2"), group = c("A", "Pool"), sample_role = c("sample", "sample")))
        session$flushReact()
        expect_identical(state$design_matrix()$sample_role, c("sample", NA))
    }))
})

test_that("(re-audit low) the control ANOVA keeps a group named pool that the design says is ordinary", {
    set.seed(3L)
    samples <- paste0("S", 1:9)
    data <- matrix(stats::rnorm(60L * 9L, 20), 60L, dimnames = list(paste0("p", 1:60), samples))
    design <- data.frame(group = rep(c("A", "B", "pool"), each = 3L), sample_role = "sample", row.names = samples)
    said <- character()
    utils::capture.output(withCallingHandlers(suppressWarnings(getNegCtrlProtAnovaHelper(data, design, ruv_fdr_method = "BH")),
        message = function(m) {
            said <<- c(said, conditionMessage(m))
            invokeRestart("muffleMessage")
        }))
    expect_false(any(grepl("Excluding", said, fixed = TRUE)))
})

test_that("(re-audit low) the RNA test recommendation counts ordinary samples only", {
    design <- data.frame(Run = paste0("s", 1:10), group = rep(c("A", "B"), each = 5L),
        sample_role = c(rep("sample", 3), "pooled", "pooled", rep("sample", 5)))
    testthat::local_mocked_bindings(trxDaReadMetadata = function(workflowData) list(design_matrix = design,
        slots = list(group_id = "group")), trxDaRecommendedTest = function(sizes, ...) sizes)
    expect_identical(trxDaRecommendation(list(contrasts_tbl = NULL), "~ 0 + group"), c(A = 3L, B = 5L))
})

test_that("(re-audit low) the two RNA messages for too large a k count the ordinary runs", {
    set.seed(4L)
    counts <- matrix(stats::rpois(500L, 50), 50L, dimnames = list(paste0("g", 1:50), paste0("s", 1:10)))
    design <- data.frame(Run = colnames(counts), group = c(rep("A", 4), rep("B", 4), "Pool", "Pool"),
        sample_role = c(rep("sample", 8), "pooled", "pooled"))
    refused <- expect_error(trxRuvFactors(counts, log2(counts + 1), design, rownames(counts), 6L, "RUVs"),
        class = "trx_ruv_k_unavailable")
    expect_match(conditionMessage(refused), "8 runs in 2 groups leave a residual degree of freedom for at most 5 factor", fixed = TRUE)
    testthat::local_mocked_bindings(trxRuvGrid = function(...) list(max_acceptable_k = 1L))
    capped <- expect_error(trxChooseRuv(list(counts = counts, design = design), log2(counts + 1),
        list(ruv_mode = "manual", manual_k = 3L, manual_percentage = 10, k_penalty_weight = 1)), class = "trx_ruv_k_above_cap")
    expect_match(conditionMessage(capped), "manual k 3 is above the cap of 1 for 8 samples", fixed = TRUE)
})

test_that("(re-audit low) pooled samples inside an ordinary group do not count towards the rank test's group size", {
    boundary <- as.integer(TRX_DA_RANK_MIN_GROUP)
    n <- c(boundary - 1L, boundary)
    design <- data.frame(Run = paste0("s", seq_len(sum(n) + 3L)), group = c(rep("A", n[[1L]]), rep("B", n[[2L]]), rep("A", 3L)),
        sample_role = c(rep("sample", sum(n)), rep("pooled", 3L)))
    testthat::local_mocked_bindings(readWorkflowOmicsMetadata = function(...) list(design_matrix = design,
        slots = list(group_id = "group")))
    contrasts <- data.frame(contrasts = "groupB-groupA", friendly_names = "B vs A", full_format = "B_vs_A=groupB-groupA")
    refused <- expect_error(trxDaTestRefusal(NULL, NULL, list(da_test = "wilcoxon", formula_string = "~ 0 + group"), contrasts),
        class = "da_rank_test_refused")
    expect_match(conditionMessage(refused), "samples in a group", fixed = TRUE)
})

test_that("(third audit N2) a bare solvent name is asked about and no type is suggested", {
    expect_identical(suggestOmicsSampleRole(c("Solvent", "Solvent_1", "DMSO_solvent")), rep("solvent", 3L))
    expect_identical(suggestOmicsSampleRole(c("SolventBlank", "Solvent_blank_2")), rep("blank", 2L))
    d <- data.frame(Run = c("DMSO_solvent", "Pool_1", "A1", "A2"), group = c("A", "A", "A", "A"))
    suggested <- omicsSuggestedSampleRoles(d)
    expect_identical(suggested, c(DMSO_solvent = "solvent", Pool_1 = "pooled"))
    expect_identical(omicsAnswerSampleRoles(d, suggested, keep = FALSE)$sample_role, c("sample", "pooled", NA, NA))
    shown <- function(d) paste(omicsBuilderSampleRoleLines(d, character()), collapse = " ")
    expect_match(shown(d), "Pooled: Pool_1", fixed = TRUE)
    expect_match(shown(d), "can be a blank or a vehicle control: DMSO_solvent. No type is suggested", fixed = TRUE)
    only <- d[-2L, ]
    expect_false(grepl("Suggested by their names", shown(only), fixed = TRUE))
    none <- data.frame(contrast_name = character(), numerator = character(), denominator = character())
    question <- function(d) as.character(omicsSampleRoleQuestion(shiny::NS("x"), d, omicsSuggestedSampleRoles(d), none))
    expect_false(grepl("sample_roles_use", question(only), fixed = TRUE))
    expect_true(grepl("sample_roles_keep", question(only), fixed = TRUE))
    expect_true(grepl("sample_roles_use", question(d), fixed = TRUE))
    expect_false(grepl("Blank: ", question(d), fixed = TRUE))
})

test_that("(third audit N3) the sample types are not a design column of the diagnostics", {
    design <- data.frame(Run = c("a", "b"), group = c("A", "B"), sample_role = c("sample", "sample"), site = c("x", "y"))
    expect_setequal(names(ruvDiagDesignColumns(design, "group", sample_column = "Run")$values), c("group", "site"))
})

test_that("(third audit N4) a sample said to be ordinary is not asked about again when it changes group", {
    start <- data.frame(Run = c("s1", "s2"), group = c("A", "A"), sample_role = c("sample", "sample"))
    kept <- new.env(parent = emptyenv())
    state <- list(design_matrix = shiny::reactiveVal(start), removed_samples = shiny::reactiveVal(character()),
        contrasts = shiny::reactiveVal(NULL), kept_ordinary = kept)
    shiny::testServer(function(input, output, session) registerOmicsSampleRoleObservers(input, output, session, state), {
        session$flushReact()
        session$setInputs(sample_role_runs = "s1", sample_role_type = "sample")
        session$setInputs(set_sample_role = 1L)
        moved <- shiny::isolate(state$design_matrix())
        moved$group <- "Pool"
        state$design_matrix(moved)
        session$flushReact()
        expect_identical(shiny::isolate(state$design_matrix())$sample_role, c("sample", NA))
    })
})

# The fourth audit: what the pages count, and what is remembered about an answer.
g130Pooled <- function() {
    design <- data.frame(Run = c(sprintf("S%02d", 1:12), paste0("P", 1:3)), group = rep(c("A", "B", "Pool"), c(6L, 6L, 3L)),
        batch = c(rep(c("b1", "b2"), 6L), rep("b3", 3L)), stringsAsFactors = FALSE)
    design$sample_role <- rep(c("sample", "pooled"), c(12L, 3L))
    design
}

test_that("(fourth audit P1a) the page judges the batch on the ordinary samples", {
    head <- NULL
    testthat::local_mocked_bindings(withWorkflowStateScope = function(manager, operation) operation(),
        getWorkflowStateReference = function(manager, state_name = NULL) "reference",
        readWorkflowStateMetadata = function(manager, reference = NULL) list(data = list(
            components = list(design_matrix = "design"), slots = list(group_id = "group"))),
        materializeWorkflowTable = function(context, reference, ...) head, .package = "MultiScholaR")
    withr::local_options(MultiScholaR.ruv_design_panel = NULL)
    adapter <- structure(new.env(), class = "DIAStateAdapter")
    # pools alone in a batch of their own
    head <- g130Pooled()
    expect_identical(omicNormRuvHeadBatchDeclaration(adapter)[c("class", "n_levels")], list(class = "estimable", n_levels = 2L))
    # batch confounded with the groups among the ordinary samples, the pools in both batches
    head$batch <- c(rep(c("b1", "b2"), each = 6L), "b1", "b2", "b1")
    expect_identical(omicNormRuvHeadBatchDeclaration(adapter)$class, "aliased")
})

test_that("(fourth audit P1b, P1c) the planned and the design page's degrees of freedom do not count pooled samples", {
    design <- g130Pooled()
    ordinary <- design[1:12, ]
    result <- list(design = "groups_all_features", legacy = FALSE, assays = list(all = list(applied = TRUE, k = 1L)))
    planned <- function(d) as.character(omicNormRuvPlannedDfTags(result, list(design = d, group_id = "group"),
        omicGuiRuvTexts("features")))
    expect_identical(planned(design), planned(ordinary))
    expect_match(paste(planned(design), collapse = " "), "\\b9\\b")
    for (features in c("features", "lipids", "metabolites")) {
        page <- function(d) as.character(daPlannedResidualDfTags(d, "~ 0 + group", features))
        expect_identical(page(design), page(ordinary), info = features)
        expect_match(paste(page(design), collapse = " "), "\\b10\\b", info = features)
    }
})

test_that("(fourth audit P1) pooled samples in a set with an ordinary value do not warn about the RUV grouping", {
    design <- g130Pooled()
    design$replicates <- c(1:12, 1:3)
    seen <- character()
    spans <- omicNormWarnRuvGrouping(list(state_manager = NULL, design_matrix = design), "replicates", "automatic",
        showNotificationFn = function(text, ...) seen <<- c(seen, text))
    expect_identical(spans, character(0))
    expect_identical(seen, character(0))
})

test_that("(fourth audit P1) an RNA group with one ordinary and one pooled sample has too few samples", {
    runs <- paste0("S", 1:5)
    assays <- list(counts = cbind(data.frame(GeneID = c("G1", "G2"), GeneName = c("N1", "N2")),
        as.data.frame(matrix(1:10, nrow = 2L, dimnames = list(NULL, runs)))))
    mapping <- list(lipid_id_col = "GeneID", annotation_col = "GeneName", sample_columns = runs)
    suppressMessages(shiny::testServer(mod_omic_design_builder_server, args = list(data_tbl = function() assays,
        config_list = shiny::reactive(list(deAnalysisParameters = list(formula_string = "~ 0 + group"))),
        column_mapping = shiny::reactive(mapping), config = omicGuiConfig("transcriptomics")), {
        session$flushReact()
        for (group in c("Ctrl", "Trt")) {
            session$setInputs(new_factor = group)
            session$setInputs(add_factor = match(group, c("Ctrl", "Trt")))
        }
        session$setInputs(selected_runs = runs[1:3], factor1_select = "Ctrl", factor2_select = "",
            factor3_select = "", replicate_start = 1L, assign_metadata = 1L)
        session$setInputs(selected_runs = runs[4:5], factor1_select = "Trt", assign_metadata = 2L)
        session$setInputs(sample_role_runs = "S5", sample_role_type = "pooled", set_sample_role = 1L)
        session$setInputs(formula_string = "~ 0 + group", save_results = 1L)
        checked <- trxDesignCheck(result_rv(), mapping)
        expect_false(checked$valid)
        expect_match(checked$errors, "fewer than two samples: Trt", fixed = TRUE)
    }))
})

test_that("(fourth audit P2) the memory is cleared with new data and follows a rename", {
    wide <- function(values) list(counts = cbind(data.frame(GeneID = c("G1", "G2"), GeneName = c("N1", "N2")),
        as.data.frame(matrix(values, nrow = 2L, dimnames = list(NULL, c("Pool_1", "A1", "A2"))))))
    data <- shiny::reactiveVal(wide(1:6))
    mapping <- list(lipid_id_col = "GeneID", annotation_col = "GeneName", sample_columns = c("Pool_1", "A1", "A2"))
    # the builder's memory, as its observers are given it
    state <- NULL
    register <- registerOmicsDesignBuilderObservers
    testthat::local_mocked_bindings(registerOmicsDesignBuilderObservers = function(...) {
        state <<- list(...)[[8L]]
        register(...)
    }, .package = "MultiScholaR")
    suppressMessages(shiny::testServer(mod_omic_design_builder_server, args = list(data_tbl = data,
        config_list = shiny::reactive(list(deAnalysisParameters = list(formula_string = "~ 0 + group"))),
        column_mapping = shiny::reactive(mapping), config = omicGuiConfig("transcriptomics")), {
        session$flushReact()
        session$setInputs(sample_role_runs = "Pool_1", sample_role_type = "sample", set_sample_role = 1L)
        expect_identical(state$kept_ordinary$runs, "Pool_1")
        session$setInputs(sample_to_rename = "Pool_1", new_sample_name = "X", rename_sample = 1L)
        expect_identical(state$kept_ordinary$runs, "X")
        data(wide(7:12))
        session$flushReact()
        expect_identical(state$kept_ordinary$runs, character(0))
    }))
    # S1 was answered and becomes X; S2 takes the name S1 without an answer
    kept <- new.env()
    kept$runs <- "Pool_1"
    design <- data.frame(Run = c("X", "Pool_1"), group = c("A", "A"), sample_role = c("sample", "sample"))
    out <- omicsRenameRemembered(list(kept_ordinary = kept), design, c(Pool_1 = "X", Pool_2 = "Pool_1"))
    expect_identical(kept$runs, "X")
    expect_identical(out$sample_role, c("sample", NA))
})

test_that("(fourth audit P2) an import is remembered only where a name or group suggests a type", {
    kept <- new.env()
    design <- data.frame(Run = c("A1", "Pool_1", "A2", "Pool_2"), group = c("A", "A", "QC", "A"),
        sample_role = c("sample", "sample", "sample", NA))
    omicsRememberImported(list(kept_ordinary = kept), design)
    expect_identical(kept$runs, c("Pool_1", "A2"))
})

test_that("(fourth audit) the import note asks about a solvent name without a type", {
    note <- omicsImportedSampleRoleNote(data.frame(Run = c("Solvent_1", "Pool_1"), group = c("A", "A")))
    expect_identical(note, paste("By their names these samples look pooled, QC, blank or empty: Pool_1. The imported design",
        "does not mark them, so they are analysed as before. To apply it, open the Design page, check the list and press",
        "Save Design. These names say solvent, which can be a blank or a vehicle control: Solvent_1. No type is suggested",
        "for them. The imported design does not mark them, so they are analysed as before. To give one a type, open the",
        "Design page, set it and press Save Design."))
})

# The fifth audit.
test_that("(fifth audit) an import forgets the names it does not hold", {
    kept <- new.env()
    kept$runs <- c("renamed", "A1")
    omicsRememberImported(list(kept_ordinary = kept), data.frame(Run = c("Pool_1", "A1"), group = c("A", "A")))
    expect_identical(kept$runs, "A1")
})

test_that("(fifth audit) the summaries say how many groups are not compared", {
    design <- g130Pooled()
    expect_identical(omicsGroupCountText(design, "group"), "3, of which 1 pooled or QC (not compared)")
    expect_identical(omicsGroupCountText(design[1:12, ], "group"), 2L)
    design$sample_role <- NULL
    expect_identical(omicsGroupCountText(design, "group"), 3L)
    # a pooled sample inside a compared group takes nothing from the count
    design <- g130Pooled()
    design$group[13:15] <- "A"
    expect_identical(omicsGroupCountText(design, "group"), 2L)
    meta <- list(class = "LipidomicsAssayData", design_matrix = g130Pooled(), assay_rows = 3L,
        slots = list(group_id = "group", sample_id = "Run", lipid_id_column = "id"))
    shown <- as.character(omicQcMetadataSummaryUi(meta, omicGuiConfig("lipidomics")))
    expect_match(paste(shown, collapse = " "), "3, of which 1 pooled or QC (not compared)", fixed = TRUE)
})
