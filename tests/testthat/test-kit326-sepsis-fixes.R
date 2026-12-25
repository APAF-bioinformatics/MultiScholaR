# KIT-326: defects found running the sepsis data through transcriptomics and metabolomics (out-trx-metab-FINDINGS.md).
# Each test fails on the code before the ticket.

k326Request <- function(assay, samples, handling = NULL, flag = NULL) {
    list(assay1_name = "LCMS_Pos", assay1_data = assay, assay1_file = NULL, assay2_file = NULL, assay2_name = "",
        vendor_format = "custom", detected_format = NULL, id_col = "lipid_id", annotation_col = "annotation",
        sample_columns = samples, sanitize_names = FALSE, is_pattern = "", experiment_paths = list(),
        negative_handling = handling, is_flag_col = flag)
}

# ---- 1. negative intensities (VAL-754) ---------------------------------------------------------------------------------

test_that("KIT-326 (1): a negative intensity is set to missing by default, with the features and cell counts named", {
    samples <- module_ci_lipid_sample_cols()
    for (omic in c("lipidomics", "metabolomics")) {
        assay <- module_ci_lipid_custom_assay(numeric_as_character = FALSE)
        assay[[samples[[1L]]]][[1L]] <- -5
        assay[[samples[[2L]]]][[1L]] <- -7
        payload <- importOmicsTables(k326Request(assay, samples), omicGuiConfig(omic))
        got <- payload$assays[[1L]]
        expect_true(is.na(got[[samples[[1L]]]][[1L]]), info = omic)
        expect_true(is.na(got[[samples[[2L]]]][[1L]]), info = omic)
        expect_identical(payload$negative_as_missing$cells, stats::setNames(2L, names(payload$assays)[[1L]]), info = omic)
        feature <- as.character(assay$lipid_id[[1L]])
        expect_identical(payload$negative_as_missing$features[[1L]], stats::setNames(2L, feature), info = omic)
        expect_true(any(grepl(feature, payload$validation$warnings, fixed = TRUE)), info = omic)
        expect_identical(payload$processing_log$negative_intensities$handling, "missing", info = omic)
    }
})

test_that("KIT-326 (1): the refusing choice names the features, and the handling is recorded in the column mapping", {
    samples <- module_ci_lipid_sample_cols()
    for (omic in c("lipidomics", "metabolomics")) {
        assay <- module_ci_lipid_custom_assay(numeric_as_character = FALSE)
        assay[[samples[[1L]]]][[2L]] <- -5
        feature <- as.character(assay$lipid_id[[2L]])
        expect_error(importOmicsTables(k326Request(assay, samples, "refuse"), omicGuiConfig(omic)), feature, fixed = TRUE,
            class = "omics_import_invalid")
        clean <- module_ci_lipid_custom_assay(numeric_as_character = FALSE)
        payload <- importOmicsTables(k326Request(clean, samples, "missing"), omicGuiConfig(omic))
        expect_identical(payload$column_mapping$negative_handling, "missing", info = omic)
    }
})

# ---- 2. the table's own internal-standard flag -------------------------------------------------------------------------

k326Table <- function() tibble::tibble(metabolite = c("ITSD-Valine", "ITSD-Sorbitol", "Glucose", "Lactate"),
    metabolite_identification = c("unknown", "unknown", "D-Glucose", "Lactic acid"),
    is_internal_standard = c(TRUE, TRUE, FALSE, FALSE),
    S1 = c(100, 200, 50, 60), S2 = c(110, 190, 55, 61), S3 = c(90, 210, 70, 65), S4 = c(120, 180, 72, 66))

# The object an import that declared the flag column builds: the flagged ids are in `args` (the design save drops the column).
k326Object <- function(flag = TRUE, regex = NA_character_, table = k326Table()) {
    design <- data.frame(Run = c("S1", "S2", "S3", "S4"), group = c("A", "A", "B", "B"), stringsAsFactors = FALSE)
    createMetaboliteAssayData(metabolite_data = list(GCMS = table[, setdiff(names(table), "is_internal_standard")]),
        design_matrix = design, metabolite_id_column = "metabolite", annotation_id_column = "metabolite_identification",
        sample_id = "Run", group_id = "group", internal_standard_regex = regex,
        args = if (flag) list(internal_standard_flag_column = "is_internal_standard",
            internal_standard_ids = list(GCMS = c("ITSD-Valine", "ITSD-Sorbitol"))) else list())
}

test_that("KIT-326 (2): the flagged ids name the standards (identification 'unknown'); no flag, no ids", {
    expect_identical(metabInternalStandardIdsFromFlag(k326Object(TRUE)), list(GCMS = c("ITSD-Valine", "ITSD-Sorbitol")))
    expect_identical(metabInternalStandardIdsFromFlag(k326Object(FALSE)), list())
})

test_that("KIT-326 (2): ITSD normalisation removes the flagged standards, with no pattern (an NA slot does not stop it)", {
    normalised <- suppressWarnings(suppressMessages(normaliseUntransformedData(k326Object(TRUE), method = "ITSD")))
    assay <- normalised@metabolite_data$GCMS
    expect_false(any(c("ITSD-Valine", "ITSD-Sorbitol") %in% assay$metabolite))
    expect_setequal(assay$metabolite, c("Glucose", "Lactate"))
    expect_true(isTRUE(normalised@args$ITSDNormalization$applied_per_assay$GCMS))
})

test_that("KIT-326 (2): an assay with no flagged row uses the pattern; with neither it is not normalised, with a reason", {
    two <- k326Object(TRUE, regex = "Glucose")
    second <- two@metabolite_data$GCMS
    second$metabolite <- c("ITSD2", "x2", "Glucose2", "y2")
    two@metabolite_data$OTHER <- second
    normalised <- suppressWarnings(suppressMessages(normaliseUntransformedData(two, method = "ITSD")))
    expect_setequal(normalised@metabolite_data$GCMS$metabolite, c("Glucose", "Lactate"))
    expect_true(isTRUE(normalised@args$ITSDNormalization$applied_per_assay$OTHER))
    expect_false("Glucose2" %in% normalised@metabolite_data$OTHER$metabolite)
    none <- k326Object(TRUE)
    none@metabolite_data$OTHER <- second
    kept <- suppressWarnings(suppressMessages(normaliseUntransformedData(none, method = "ITSD")))
    expect_false(isTRUE(kept@args$ITSDNormalization$applied_per_assay$OTHER))
    expect_identical(kept@metabolite_data$OTHER$metabolite, second$metabolite)
})

test_that("KIT-326 (2): from the import through the design save and the build, the flagged standards reach the normalisation and the IS tab", {
    skip_if_not(workflowOwnerCapable())
    config <- omicGuiConfig("metabolomics")
    import <- config$import
    table <- k326Table()
    table <- rbind(table, tibble::tibble(metabolite = c("Pyruvate", "Citrate"), metabolite_identification = c("Pyruvic acid", "Citric acid"),
        is_internal_standard = FALSE, S1 = c(10, 20), S2 = c(11, 21), S3 = c(12, 22), S4 = c(13, 23)))
    request <- list(assay1_name = "GCMS", assay1_data = as.data.frame(table), assay1_file = NULL, assay2_file = NULL,
        assay2_name = "", vendor_format = "custom", detected_format = NULL, id_col = "metabolite",
        annotation_col = "metabolite_identification", sample_columns = c("S1", "S2", "S3", "S4"), sanitize_names = FALSE,
        is_pattern = "", experiment_paths = list(), is_flag_col = "is_internal_standard")
    imported <- importOmicsTables(request, config)
    expect_identical(imported$column_mapping$is_flag_ids, list(GCMS = c("ITSD-Valine", "ITSD-Sorbitol")))
    data_cln <- buildOmicsDesignSaveDataList(imported$assays, c("S1", "S2", "S3", "S4"), imported$column_mapping, import$id_mapping_key)
    expect_false("is_internal_standard" %in% names(data_cln$GCMS))  # the design save drops the column
    design <- data.frame(Run = c("S1", "S2", "S3", "S4"), group = c("A", "A", "B", "B"), tech_rep_group = c("A_1", "A_2", "B_1", "B_2"))
    object <- config$design$build_object(list(data_cln = data_cln, design_matrix = design, config_list = list()), imported$column_mapping)
    expect_identical(metabInternalStandardIdsFromFlag(object), list(GCMS = c("ITSD-Valine", "ITSD-Sorbitol")))
    normalised <- suppressWarnings(suppressMessages(normaliseUntransformedData(object, method = "ITSD")))
    expect_setequal(normalised@metabolite_data$GCMS$metabolite, c("Glucose", "Lactate", "Pyruvate", "Citrate"))
    owner <- omicsTestOwner(object, "raw", config = list(qc = list(mode = "kit326")))$state_manager
    found <- suppressMessages(suppressWarnings(analyzeWorkflowOmicsItsd(metabolomicsDeclarationBinding, owner, "", config$qc$itsd)))
    expect_setequal(as.data.frame(found$metrics)$is_id, c("ITSD-Valine", "ITSD-Sorbitol"))
    expect_match(found$result_text, "Flag column used: is_internal_standard", fixed = TRUE)
})

test_that("KIT-326 (1, 2): the import's negative handling and the flagged ids reach the object's args and the record's design step", {
    table <- k326Object(TRUE)@metabolite_data$GCMS
    design <- data.frame(Run = c("S1", "S2", "S3", "S4"), group = c("A", "A", "B", "B"),
        tech_rep_group = c("S1", "S2", "S3", "S4"), stringsAsFactors = FALSE)
    mapping <- list(metabolite_id_col = "metabolite", annotation_col = "metabolite_identification", is_pattern = NA_character_,
        is_flag_col = "is_internal_standard", is_flag_ids = list(GCMS = "ITSD-Valine"), negative_handling = "refuse")
    object <- metabDesignObject(list(data_cln = list(GCMS = table), design_matrix = design, config_list = list()), mapping)
    expect_identical(object@args$negative_handling, "refuse")
    expect_identical(object@args$internal_standard_flag_column, "is_internal_standard")
    expect_identical(object@args$internal_standard_ids, list(GCMS = "ITSD-Valine"))
    plain <- metabDesignObject(list(data_cln = list(GCMS = table), design_matrix = design, config_list = list()),
        mapping[c("metabolite_id_col", "annotation_col", "is_pattern")])
    expect_null(plain@args$negative_handling)
    skip_if_not(workflowOwnerCapable())
    owner <- omicsTestOwner(NULL, config = list(), omic_type = "metabolomics")$state_manager
    recordWorkflowOmicsDesignProvenance(metabolomicsDeclarationBinding, owner, object)
    step <- owner$.context$pending_provenance
    expect_true("negative_handling" %in% unlist(step$parameter_names))
    expect_identical(step$values$negative_handling, "refuse")
})

test_that("KIT-326 (2): the IS QC lists the flagged standards of an assay and the pattern's rows for one without", {
    skip_if_not(workflowOwnerCapable())
    object <- k326Object(TRUE, regex = "Glucose")
    second <- object@metabolite_data$GCMS
    second$metabolite <- c("ITSD2", "x2", "Glucose2", "y2")
    object@metabolite_data$OTHER <- second
    owner <- omicsTestOwner(object, "raw", config = list(qc = list(mode = "kit326")))$state_manager
    found <- suppressMessages(suppressWarnings(analyzeWorkflowOmicsItsd(metabolomicsDeclarationBinding, owner, "",
        omicGuiConfig("metabolomics")$qc$itsd)))
    ids <- as.data.frame(found$metrics)
    expect_setequal(ids$is_id[ids$assay == "GCMS"], c("ITSD-Valine", "ITSD-Sorbitol"))
    # S-5: an assay without flagged rows is searched in the annotation column, as the run searches it.
    expect_setequal(ids$is_id[ids$assay == "OTHER"], "D-Glucose")
})

# ---- 3. the MetaboLights MAF layout ------------------------------------------------------------------------------------

test_that("KIT-326 (3): the MAF layout is recognised; the other formats are detected as before", {
    maf <- c("metabolite", "metabolite_identification", "database_identifier", "chemical_formula", "smiles", "inchi",
        "is_internal_standard", "50913", "50914")
    expect_identical(detectMetabolomicsFormat(maf)$format, "metabolights_maf")
    msdial <- c("Alignment ID", "Average Rt(min)", "Average Mz", "Metabolite name", "Adduct type", "Formula", "SMILES")
    expect_identical(detectMetabolomicsFormat(msdial)$format, "msdial")
    expect_identical(detectMetabolomicsFormat(c("Compound", "Neutral mass (Da)", "m/z", "Charge", "Retention time (min)",
        "Score", "Fragmentation score"))$format, "progenesis")
    expect_identical(detectMetabolomicsFormat(c("featureid", "mz", "mzmin", "mzmax", "rt", "rtmin", "rtmax"))$format, "xcms")
    expect_identical(detectMetabolomicsFormat(c("Compound Name", "Molecular Formula", "Molecular Weight", "RT [min]",
        "Area", "Delta Mass [ppm]"))$format, "compound_discoverer")
})

test_that("KIT-326 (3): the MAF reader proposes the id, annotation, runs and the flag column", {
    path <- withr::local_tempfile(fileext = ".tsv")
    table <- data.frame(metabolite = c("a", "b"), metabolite_identification = c("A", "unknown"),
        database_identifier = c("x", "y"), chemical_formula = c("NA", "NA"), smiles = c("NA", "NA"), inchi = c("NA", "NA"),
        is_internal_standard = c(FALSE, TRUE), `50913` = c(1, 2), `50914` = c(3, 4), check.names = FALSE)
    utils::write.table(table, path, sep = "\t", row.names = FALSE, quote = FALSE)
    result <- suppressMessages(importMetabolightsMafData(path))
    expect_identical(result$detected_columns$metabolite_id, "metabolite")
    expect_identical(result$detected_columns$annotation, "metabolite_identification")
    expect_identical(result$sample_columns, c("50913", "50914"))
    expect_identical(result$is_flag_col, "is_internal_standard")
})

# ---- 4. internal error strings ------------------------------------------------------------------------------------------

test_that("KIT-326 (4): a matrix value survives the record's encode and decode, and its text is a value", {
    w <- matrix(c(1.5, 2, 3, 4, 5, 6), nrow = 3)
    expect_identical(decodeWorkflowRecordValue(encodeWorkflowRecordValue(w)), w)
    text <- workflowRecordValueText(encodeWorkflowRecordValue(list(GCMS = list(W = w, k = 2L))))
    expect_false(grepl("ERROR", text, fixed = TRUE))
})

test_that("KIT-326 (4): the session summary reports the k of a declared-design RUV-III run", {
    expect_match(omicsRuvSessionSummaryLines(list(ruv_design_applied = list(GCMS = list(k = 2L)))), "GCMS: k=2 (RUV-III applied)",
        fixed = TRUE)
    expect_match(omicsRuvSessionSummaryLines(list()), "RUV skipped or not applied", fixed = TRUE)
})

# ---- 5. duplicates help ------------------------------------------------------------------------------------------------

test_that("KIT-326 (5): the duplicates help says that only the ID column is checked", {
    for (omic in c("lipidomics", "metabolomics")) {
        help <- paste(omicGuiConfig(omic)$qc$texts[["duplicates_help"]], collapse = " ")
        expect_match(help, "different IDs are different features and are all kept", ignore.case = TRUE)
    }
})

# ---- 6. rows without a fold change -------------------------------------------------------------------------------------

test_that("KIT-326 (6): a feature without a fold change says why; estimated rows are unchanged", {
    expr <- rbind(f1 = c(1, 2, 3, 4), f2 = c(NA, NA, 3, 4))
    colnames(expr) <- c("S1", "S2", "S3", "S4")
    design <- data.frame(sample_id = colnames(expr), group = c("A", "A", "B", "B"))
    long <- data.frame(metabolite_id = c("f1", "f2"), logFC = c(1, NA), comparison = "B-A", fdr_qvalue = c(0.1, NA),
        stringsAsFactors = FALSE)
    out <- suppressMessages(createMetabDaResultsLongFormat(long, expr, design, "sample_id", "group", "metabolite_id"))
    expect_identical(out$estimate_status[out$metabolite_id == "f1"], "estimated")
    expect_identical(out$estimate_status[out$metabolite_id == "f2"], "not estimated: no measured value in group A")
    expect_identical(out$logFC[order(out$metabolite_id)], c(1, NA))
})

# ---- 7. transcriptomics volcano -----------------------------------------------------------------------------------------

test_that("KIT-326 (7): the transcriptomics volcano draws no fold-change lines unless a cutoff is part of the call", {
    de <- data.frame(logFC = c(-2, 0.3, 1.5), FDR = c(0.001, 0.2, 0.01), DisplaySymbol = c("a", "b", "c"))
    geoms <- function(p) vapply(p$layers, function(layer) class(layer$geom)[[1L]], "")
    expect_false("GeomVline" %in% geoms(suppressWarnings(trxVolcano(de, "x")$plot)))
    expect_true("GeomVline" %in% geoms(suppressWarnings(trxVolcano(de, "x", lfc_lines = 1)$plot)))
})

# ---- 8. composite QC figure ---------------------------------------------------------------------------------------------

test_that("KIT-326 (8): the composite is no taller than its images need", {
    skip_if_not_installed("png")
    skip_if_not_installed("patchwork")
    dir <- withr::local_tempdir()
    files <- file.path(dir, paste0("p", 1:6, ".png"))
    for (file in files) {
        grDevices::png(file, width = 300, height = 200)
        graphics::plot(1)
        grDevices::dev.off()
    }
    composite <- suppressMessages(omicsNormCompositeFromFiles(files, ncol = 3, columnLabels = c("a", "b", "c"),
        rowLabels = list(r1 = c("a)", "b)", "c)"), r2 = c("d)", "e)", "f)"))))
    expect_identical(composite$width, 13)
    expect_lt(composite$height, 4 + 5 * 2)
})

# ---- 9. publication copy ------------------------------------------------------------------------------------------------

test_that("KIT-326 (9): the transcriptomics copy list leaves out the canonical-correlation files that were not written", {
    root <- withr::local_tempdir()
    graphs <- file.path(root, "graphs")
    dir.create(graphs)
    paths <- list(publication_graphs_dir = graphs, gene_qc_dir = file.path(root, "qc"), da_output_dir = file.path(root, "da"))
    labels <- function() vapply(transcriptomicsResultsSummaryFiles(paths), function(spec) spec$display_name, "")
    expect_false(any(grepl("CCA Panels|RUV Grid Optimization", labels())))
    file.create(file.path(graphs, c("canonical_correlation_panels.png", "canonical_correlation_optimization_summary.xlsx")))
    expect_true("CCA Panels .png" %in% labels())
    expect_true("RUV Grid Optimization Workbook" %in% labels())
    expect_false("CCA Panels .pdf" %in% labels())
})

# ---- 8b. the pre-normalisation RLE axis ---------------------------------------------------------------------------------

test_that("KIT-326 (8): every RLE panel keeps the log2 axis (the pre-normalisation panel is drawn on log2 values, KIT-344)", {
    limits <- list()
    testthat::local_mocked_bindings(
        plotRle = function(theObject, grouping_variable, yaxis_limit = c(), ...) {
            limits[length(limits) + 1L] <<- list(yaxis_limit)
            ggplot2::ggplot()
        },
        plotPca = function(...) list(GCMS = ggplot2::ggplot()),
        plotDensity = function(...) list(ggplot2::ggplot()),
        plotPearson = function(...) list(GCMS = ggplot2::ggplot()))
    testthat::local_mocked_bindings(ggsave = function(filename, ...) invisible(filename), .package = "ggplot2")
    object <- k326Object(FALSE)
    paths <- list(metabolite_qc_dir = withr::local_tempdir())
    for (stage in c("post_filter", "post_norm")) {
        suppressMessages(generateMetabQcPlots(object, paths, stage = stage))
    }
    # KIT-344 (VAL-836): the pre-normalisation panel is drawn on log2 values, so every stage keeps the axis.
    expect_identical(limits[[1L]], c(-6, 6))
    expect_identical(limits[[2L]], c(-6, 6))
})

# ---- 6b/6c/8c. review corrections -------------------------------------------------------------------------------------

test_that("KIT-326 (6): the status names only the groups of the row's own comparison", {
    expr <- rbind(f1 = c(NA, NA, 3, 4, 5, 6), f2 = c(1, 2, 3, 4, NA, NA))
    colnames(expr) <- c("S1", "S2", "S3", "S4", "S5", "S6")
    design <- data.frame(sample_id = colnames(expr), group = c("A", "A", "B", "B", "C", "C"))
    long <- data.frame(metabolite_id = c("f1", "f2"), logFC = NA_real_, comparison = "B-A", fdr_qvalue = NA_real_,
        stringsAsFactors = FALSE)
    out <- suppressMessages(createMetabDaResultsLongFormat(long, expr, design, "sample_id", "group", "metabolite_id"))
    expect_identical(out$estimate_status[out$metabolite_id == "f1"], "not estimated: no measured value in group A")
    # f2 is unmeasured only in C, which this comparison does not use.
    expect_identical(out$estimate_status[out$metabolite_id == "f2"], "not estimated: too few measured values to fit the model")
})

test_that("KIT-326 (1): an unknown negative_handling is refused, and the handling that was asked for is recorded", {
    samples <- module_ci_lipid_sample_cols()
    for (omic in c("lipidomics", "metabolomics")) {
        assay <- module_ci_lipid_custom_assay(numeric_as_character = FALSE)
        expect_error(importOmicsTables(k326Request(assay, samples, "Refuse"), omicGuiConfig(omic)), "negative_handling",
            class = "omics_import_invalid")
        payload <- importOmicsTables(k326Request(assay, samples, "refuse"), omicGuiConfig(omic))
        expect_identical(payload$column_mapping$negative_handling, "refuse", info = omic)
        # A request that names no handling is imported as before (the frozen import digests include the column mapping).
        plain <- importOmicsTables(k326Request(assay, samples), omicGuiConfig(omic))
        expect_null(plain$column_mapping$negative_handling)
        expect_identical(plain$negative_handling, "missing", info = omic)  # the applied default, in a field the digests do not hash
    }
})

test_that("KIT-326 (4): a matrix keeps its dimnames through the record; an older record of a matrix decodes as a vector", {
    w <- matrix(c(1.5, 2, 3, 4), nrow = 2, dimnames = list(c("S1", "S2"), NULL))
    expect_identical(decodeWorkflowRecordValue(encodeWorkflowRecordValue(w)), w)
    old <- list(type = "double", value = list(1, 2, 3, 4), class = "matrix", length = 4L)
    expect_identical(decodeWorkflowRecordValue(old), c(1, 2, 3, 4))
})
