# G1-30 (VAL-1253, owner's S-6): pooled and QC samples are out of every filter decision and every differential model;
# blank and empty samples leave the design when it is saved.
library(testthat)

test_that("names are suggested by whole word only", {
    names_given <- c("QC1", "QC_01", "Pool-2", "pooled_3", "Blank", "empty2", "QCD1", "Poolside", "SampleQCA", "Ctrl_1", "blankA")
    expect_identical(suggestOmicsSampleRole(names_given),
        c("qc", "qc", "pooled", "pooled", "blank", "empty", "sample", "sample", "sample", "sample", "sample"))
    expect_identical(suggestOmicsSampleRole("run7", "Pool"), "pooled")
})

design <- data.frame(Run = c(paste0("A", 1:3), paste0("B", 1:3), "Pool_1", "Pool_2", "Blank1"),
    group = c(rep("A", 3), rep("B", 3), "Pool", "Pool", NA), factor1 = NA_character_, tech_reps = NA_integer_,
    replicates = c(1:3, 1:3, 1:2, NA), stringsAsFactors = FALSE)
data <- list(assay = data.frame(id = c("m1", "m2"), stats::setNames(as.data.frame(matrix(1:18, 2)), design$Run)))
contrasts <- data.frame(contrast_name = c("AvB", "AvPool"), numerator = c("A", "A"), denominator = c("B", "Pool"))

test_that("a saved design marks pooled samples, removes blank ones, and offers no comparison against a pooled group", {
    saved <- buildOmicsDesignSavePayload(design, character(), data, list(lipid_id_col = "id"), contrasts, list(),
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
    expect_identical(settleOmicsSampleRoles(design, suggest = FALSE)$design, design)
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
        design_matrix = settleOmicsSampleRoles(design[1:8, ])$design, sample_id = "Run", group_id = "group",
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

test_that("the DIA-limpa quantification fits its detection curve through the one pooled-sample switch", {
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

    expect_equal(fitted(), curve(values))
    testthat::local_mocked_bindings(omicsPooledInDpcFit = function() FALSE)
    expect_equal(fitted(), curve(values[, !colnames(values) %in% pooled]))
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
