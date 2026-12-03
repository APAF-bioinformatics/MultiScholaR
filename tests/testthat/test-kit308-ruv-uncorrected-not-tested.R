# KIT-308 (VAL-525, VAL-526). Failing-first on the base, by value.
# VAL-525: on the legacy route, a feature RUV-III-C cannot correct (fewer residual dimensions than k) is made all-missing and
# the RUV step removes it silently; it is kept as a "not tested" row instead (VAL-499): its id is in the correction record,
# it is a row without statistics in the legacy differential test, the other features' p-values are unchanged.
# VAL-526: the control-list box label, the count line under it, and the refusal hint (app only).

kit308Quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

# 6 + 6 runs; 30 complete features (the controls), 4 features with exactly two values in each group (residual dimension 2,
# below k = 3), 6 features with five or six values per group (residual dimension above k)
kit308Fixture <- function(seed = 308101L) {
    set.seed(seed)
    n <- 12L
    groups <- rep(c("control", "treated"), each = 6L)
    p <- 40L
    x <- matrix(stats::rnorm(p * n, 22, 1.5), p, n, dimnames = list(sprintf("PG_%05d", seq_len(p)), sprintf("run_%03d", seq_len(n))))
    x[1:8, 7:12] <- x[1:8, 7:12] + 1
    x[31:34, c(3:6, 9:12)] <- NA_real_
    x[35:40, c(6L, 12L)] <- NA_real_
    list(x = x, uncorrectable = rownames(x)[31:34], controls = rownames(x)[1:30],
        design = data.frame(Run = colnames(x), group = groups, replicates = seq_len(n), tech_rep_group = paste0("u", seq_len(n)),
            stringsAsFactors = FALSE))
}

kit308ProtObject <- function(fixture, extra_args = list()) {
    x <- fixture$x
    quant <- as.data.frame(c(list(Protein.Group = rownames(x)), as.data.frame(x)), check.names = FALSE, stringsAsFactors = FALSE)
    methods::new("ProteinQuantitativeData", protein_quant_table = quant, protein_id_column = "Protein.Group",
        protein_id_table = data.frame(Protein.Group = rownames(x), stringsAsFactors = FALSE), design_matrix = fixture$design,
        sample_id = "Run", group_id = "group", technical_replicate_id = "tech_rep_group",
        args = c(list(globalParameters = list(workflow_type = "LFQ")), extra_args))
}

kit308Contrast <- function() data.frame(contrasts = "treated_vs_control=grouptreated-groupcontrol", stringsAsFactors = FALSE)

kit308ProtDa <- function(object) {
    messages <- character()
    result <- NULL
    withCallingHandlers(
        utils::capture.output(result <- suppressWarnings(differentialAbundanceAnalysis(object, contrasts_tbl = kit308Contrast(),
            formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE,
            args_row_id = "Protein.Group", qvalue_column = "fdr_qvalue", raw_pvalue_column = "raw_pvalue"))),
        message = function(m) {
            messages <<- c(messages, conditionMessage(m))
            invokeRestart("muffleMessage")
        })
    list(result = result, messages = messages, table = result$contrasts_results$results[[1L]])
}

test_that("(KIT-308 T1) the legacy RUV step at k = 3 records the features it cannot correct, and the test lists them as not tested", {
    fixture <- kit308Fixture()
    object <- kit308ProtObject(fixture)
    ctrl <- stats::setNames(rownames(fixture$x) %in% fixture$controls, rownames(fixture$x))
    corrected <- kit308Quiet(ruvIII_C_Varying(object, ruv_grouping_variable = "group", ruv_number_k = 3L, ctrl = ctrl))
    expect_identical(ruvRecordedK(corrected@args), 3L)
    # KIT-309 (F-05): the table's rows first, so that on the base this fails by value (the four rows are absent) before any
    # check of the record that the base does not hold
    da <- kit308ProtDa(corrected)
    expect_true(all(fixture$uncorrectable %in% rownames(da$table)))
    expect_identical(nrow(da$table), nrow(fixture$x))
    expect_setequal(corrected@args$ruv_correction_applied$uncorrected_features, fixture$uncorrectable)
    expect_false(any(fixture$uncorrectable %in% corrected@protein_quant_table$Protein.Group))
    expect_setequal(ruvRecordedUncorrected(corrected@args), fixture$uncorrectable)

    listed <- da$table[fixture$uncorrectable, , drop = FALSE]
    expect_identical(nrow(listed), 4L)
    expect_true(all(is.na(listed$raw_pvalue)))
    expect_true(all(is.na(listed$fdr_qvalue)))
    expect_true(all(is.na(listed$logFC)))
    expect_setequal(da$result$da_model$ruv_df_adjustment$not_tested, fixture$uncorrectable)
    expect_setequal(da$result$da_model$ruv_df_adjustment$not_tested_by_ruv, fixture$uncorrectable) # KIT-309 (VAL-531)
    expect_true(any(grepl("4 proteins were measured in too few samples", da$messages, fixed = TRUE)) ||
        any(grepl("4 protein(s) with no value", da$messages, fixed = TRUE)))

    # the other features' p-values and q-values are those of the same test without the listed rows
    table <- corrected@protein_quant_table
    x <- as.matrix(table[, fixture$design$Run, drop = FALSE])
    rownames(x) <- table$Protein.Group
    dm <- fixture$design
    rownames(dm) <- dm$Run
    before <- kit308Quiet(runTestsContrasts(x, contrast_strings = "grouptreated-groupcontrol", design_matrix = dm,
        formula_string = "~ 0 + group", weights = NA, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE,
        group_id = "group", technical_replicate_id = "tech_rep_group", ruv_removed_k = 3L))$results[[1L]]
    kept <- rownames(before)
    expect_identical(sort(setdiff(rownames(da$table), kept)), sort(fixture$uncorrectable))
    expect_equal(da$table[kept, "raw_pvalue"], before[kept, "raw_pvalue"], tolerance = 1e-12)
    expect_equal(da$table[kept, "fdr_qvalue"], before[kept, "fdr_qvalue"], tolerance = 1e-12)
})

test_that("(KIT-308 T2) a record without uncorrected features changes nothing", {
    fixture <- kit308Fixture()
    object <- kit308ProtObject(fixture, list(ruv_correction_applied = list(k = 2L, grouping = "group", replicate_structure = "group")))
    expect_identical(ruvRecordedUncorrected(object@args), character())
    da <- kit308ProtDa(object)
    expect_identical(nrow(da$table), nrow(fixture$x))
})

kit308OmicObject <- function(class, record) {
    set.seed(308102L)
    y <- matrix(stats::rnorm(60L * 12L, 20, 2), 60L, dimnames = list(sprintf("m%03d", 1:60), sprintf("S%02d", 1:12)))
    y[1:10, 7:12] <- y[1:10, 7:12] + 1.5
    design <- data.frame(Sample_ID = colnames(y), group = rep(c("A", "B"), each = 6L), stringsAsFactors = FALSE)
    table <- tibble::as_tibble(data.frame(Name = rownames(y), y, check.names = FALSE, stringsAsFactors = FALSE))
    args <- list(ruv_correction_applied = record)
    if (identical(class, "LipidomicsAssayData")) {
        methods::new(class, lipid_data = list(a = table), lipid_id_column = "Name", annotation_id_column = "Name",
            design_matrix = design, sample_id = "Sample_ID", group_id = "group", args = args)
    } else {
        methods::new(class, metabolite_data = list(a = table), metabolite_id_column = "Name", annotation_id_column = "Name",
            design_matrix = design, sample_id = "Sample_ID", group_id = "group", args = args)
    }
}

for (class in c("LipidomicsAssayData", "MetaboliteAssayData")) {
    local({
        class <- class
        test_that(sprintf("(KIT-308 T3) %s: features RUV-III-C could not correct are listed as not tested, the others unchanged", class), {
            gone <- c("gone_001", "gone_002", "gone_003")
            with_ids <- list(k = list(a = 3L), grouping = "group", replicate_structure = NA_character_,
                uncorrected_features = list(a = gone))
            without_ids <- with_ids
            without_ids$uncorrected_features <- NULL
            contrasts <- data.frame(contrasts = "groupB-groupA", friendly_names = "B_vs_A", stringsAsFactors = FALSE)
            run <- function(record) {
                object <- kit308OmicObject(class, record)
                kit308Quiet(if (identical(class, "LipidomicsAssayData")) runLipidsDA(object, contrasts, "~ 0 + group", 0.05, 0, FALSE, FALSE) else
                    runMetabolitesDA(object, contrasts, "~ 0 + group", 0.05, 0, FALSE, FALSE))
            }
            long <- function(result) if (identical(class, "LipidomicsAssayData")) result$da_lipids_long else result$da_metabolites_long
            id_col <- if (identical(class, "LipidomicsAssayData")) "lipid_id" else "metabolite_id"
            after <- run(with_ids)
            base <- run(without_ids)
            table_after <- long(after)
            table_base <- long(base)
            expect_true(all(gone %in% table_after[[id_col]]))
            expect_false(any(gone %in% table_base[[id_col]]))
            expect_true(all(is.na(table_after$raw_pvalue[table_after[[id_col]] %in% gone])))
            expect_true(all(is.na(table_after$fdr_qvalue[table_after[[id_col]] %in% gone])))
            kept <- table_base[[id_col]]
            expect_equal(table_after$raw_pvalue[match(kept, table_after[[id_col]])], table_base$raw_pvalue, tolerance = 1e-12)
            expect_equal(table_after$fdr_qvalue[match(kept, table_after[[id_col]])], table_base$fdr_qvalue, tolerance = 1e-12)
            expect_setequal(after$ruv_df_adjustment$a$not_tested, gone)
        })
    })
}

test_that("(KIT-308 T4) the lipid and metabolite RUV steps record the ids their step removes, per assay", {
    for (class in c("LipidomicsAssayData", "MetaboliteAssayData")) {
        record <- list(k = list(a = 3L), grouping = "group", replicate_structure = NA_character_,
            uncorrected_features = list(a = c("x1", "x2")))
        object <- kit308OmicObject(class, record)
        expect_identical(ruvRecordedUncorrected(object@args, "a"), c("x1", "x2"))
        expect_identical(ruvRecordedUncorrected(object@args, "b"), character())
    }
})

kit308RecordFixture <- function(root) {
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "record-test", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    manager$setWorkflowType("DIA")
    manager$.context$reference_states <- TRUE
    peptide <- makeWorkflowCheckpointPeptide(readWorkflowCheckpointRecipe("small"))
    peptide@args$filterMinNumPeptidesPerSample <- list(peptides_per_sample_cutoff = 500,
        inclusion_list = paste0("sample_", seq_len(40)))
    manager$saveState("raw_data_s4", peptide, list(), "imported")
    filtered <- peptide
    filtered@args$srlQvalueProteotypicPeptideClean <- list(qvalue_threshold = 0.05, global_qvalue_threshold = 0.01,
        global_pg_qvalue_threshold = 0.01, confidence_provenance_mode = "diann_main_report")
    entry <- workflowOperationEntry("peptide_qvalue_filter")
    setDIAStepProvenance(manager, "peptide_qvalue_filter", "whole", entry$parameters)
    manager$saveState("qvalue_filtered", filtered, list(proteotypic_only = TRUE), "q-value filter")
    fasta <- file.path(root, "proteins.fasta")
    writeLines(c(">sp|P1|ONE", "MPEPTIDE"), fasta)
    recordDIAWorkflowInputs(manager, c(fasta = fasta))
    protein <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small"))
    protein@args$chooseBestProteinAccession <- list(delim = ";", aggregation_method = "mean")
    entry <- workflowOperationEntry("protein_accession_cleanup")
    setDIAStepProvenance(manager, "protein_accession_cleanup", "whole", entry$parameters)
    manager$saveState("protein_accession_cleaned", protein, list(delimiter = ";", aggregation_method = "mean",
        fasta_sha256 = digest::digest(file = fasta, algo = "sha256")), "accession cleanup")
    recordWorkflowExternalResource(manager, "string-db", "12.0", "api_version", query_summary = "fixture")
    list(manager = manager, peptide = peptide, fasta = fasta)
}

test_that("(KIT-308 T5; KIT-309 C-2) the legacy Manual record keeps 'not set' on the requested k, and shows the applied k as the outcome", {
    fixture <- kit308RecordFixture(withr::local_tempdir())
    manager <- fixture$manager
    withr::defer(closeDIAStateAdapter(manager))
    protein <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small"))
    norm <- workflowOperationEntry("normalization-ruv")
    requested <- list(norm_method = "cyclicloess", ruv_mode = "manual", auto_percentage_min = NA, auto_percentage_max = NA,
        separation_metric = NA, k_penalty_weight = NA, adaptive_k_penalty = NA, ruv_percentage = 5,
        ruv_k = NA, grouping = "group")
    controls <- c(rep(TRUE, 7), rep(FALSE, 13))
    product <- saveDIAStateValue(manager$.context, list(best_k = 3, controls = controls, percentage = 5), "normalization-science", codec = "rds")
    checkpoint <- checkpointDIAExecutionResult(manager, protein)
    checkpoint$products <- list(normalization_science = product)
    setDIAStepProvenance(manager, "normalization-ruv", "whole", norm$parameters, values = requested)
    commitDIAReferenceState(manager, "ruv_corrected", checkpoint, list(norm_method = "cyclicloess", ruv_mode = "manual",
        ruv_k = 3, percentage_as_neg_ctrl = 5), "ruv")
    record <- buildWorkflowAnalysisRecord(manager)
    by_state <- stats::setNames(record$steps, vapply(record$steps, `[[`, "", "state"))
    ruv <- stats::setNames(by_state$ruv_corrected$parameters, vapply(by_state$ruv_corrected$parameters, `[[`, "", "name"))
    expect_true(is.na(decodeWorkflowRecordValue(ruv$ruv_k$value)))
    expect_identical(ruv$ruv_k$provenance, "not_set")
    expect_identical(by_state$ruv_corrected$outcomes$k, 3)
})

test_that("(KIT-308 T6) the box label is the owner's text through the existing frame, with the frame's subject word", {
    texts <- omicGuiRuvTexts("metabolites")
    expect_identical(texts[["control_list"]], paste("Your control metabolites: one identifier per line, exactly as it appears in your data's",
        "identifier column. Spaces, commas and semicolons are part of the identifier."))
    expect_identical(omicGuiRuvTexts("lipids")[["control_list"]], paste("Your control lipids: one identifier per line, exactly as it appears in",
        "your data's identifier column. Spaces, commas and semicolons are part of the identifier."))
})

test_that("(KIT-308 T7) the count line says how many identifiers were read from the typed list (draft wording)", {
    texts <- omicGuiRuvTexts("metabolites")
    text_of <- function(typed) {
        tag <- omicNormControlListCountTag(typed, texts)
        if (is.null(tag)) NULL else paste(as.character(htmltools::tagList(tag)), collapse = "")
    }
    expect_null(text_of(""))
    expect_null(text_of(" \n\t\n"))
    expect_match(text_of("Taurocholic acid"), "1 identifier read from your list", fixed = TRUE)
    expect_match(text_of("Taurocholic acid\nPC 34:1\nL-alanine, free\nA\nA"), "4 identifiers read from your list", fixed = TRUE)
    expect_match(text_of("P1, P2, P3"), "1 identifier read from your list", fixed = TRUE)
})

test_that("(KIT-308 T8; KIT-309 C-5) the hint follows the app's refusal after a full stop when nothing matched, and no other message", {
    hint <- omicGuiRuvTexts("features")[["control_list_none_matched"]]
    expect_identical(hint, paste("None of the identifiers in your list was found in your data. Put each identifier on its own line, exactly",
        "as it appears in your data: a line with commas, semicolons or tabs (for example a row copied from a spreadsheet) is read as one",
        "identifier."))
    # the producers' own wording is tied in test-kit309-lipid-metab-app-route.R (T8)
    message <- "none of the 3 listed control identifiers is a protein of this data set"
    expect_identical(omicNormRuvControlListHint(message), paste0(message, ". ", hint))
    # a message that already ends with a full stop does not get two
    expect_identical(omicNormRuvControlListHint(paste0(message, ".")), paste0(message, ". ", hint))
    other <- "RUV-III cannot estimate 3 factors from 2 control proteins observed in every sample"
    expect_identical(omicNormRuvControlListHint(other), other)
    expect_identical(omicNormRuvControlListHint("3 of the 5 supplied control ids are genes of the filtered counts; at least 10 are needed"),
        "3 of the 5 supplied control ids are genes of the filtered counts; at least 10 are needed")
    # 10 of the ... is not 0 of the ...
    expect_identical(omicNormRuvControlListHint("10 of the 50 supplied control ids are genes of the filtered counts; at least 10 are needed"),
        "10 of the 50 supplied control ids are genes of the filtered counts; at least 10 are needed")
})
