# KIT-324: the DIA with limpa route's results tables, gene names, study parameters and filtering-progress count
# (the sepsis local run, 2026-12-08). Each test fails on the code before the change.

test_that("(KIT-324 T1) the long results table carries the BH column beside the q-value", {
    table <- data.frame(uniprot_acc = c("a", "b"), logFC = c(1.5, -0.2), raw_pvalue = c(0.001, 0.4),
        fdr_qvalue = c(0.004, 0.5), fdr_value_bh_adjustment = c(0.006, 0.6), stringsAsFactors = FALSE)
    result <- getSignificantData(
        list_of_da_tables = list(list(`A_vs_B=groupA-groupB` = table)),
        list_of_descriptions = list("RUV applied"),
        row_id = uniprot_acc, p_value_column = raw_pvalue, q_value_column = fdr_qvalue,
        fdr_value_column = fdr_value_bh_adjustment, log_q_value_column = lqm, log_fc_column = logFC,
        comparison_column = "comparison", expression_column = "expression", facet_column = analysis_type,
        q_val_thresh = 0.05)
    expect_true("fdr_value_bh_adjustment" %in% names(result))
    expect_identical(which(names(result) == "fdr_value_bh_adjustment"), which(names(result) == "fdr_qvalue") + 1L)
    expect_identical(result$fdr_value_bh_adjustment, c(0.006, 0.6))
    # the significance column still decides the colour
    expect_identical(as.character(result$colour), c("purple", "black"))
    # a table without the column is as before
    result <- getSignificantData(
        list_of_da_tables = list(list(`A_vs_B=groupA-groupB` = table[setdiff(names(table), "fdr_value_bh_adjustment")])),
        list_of_descriptions = list("RUV applied"), row_id = uniprot_acc, p_value_column = raw_pvalue,
        q_value_column = fdr_qvalue, log_q_value_column = lqm, log_fc_column = logFC, comparison_column = "comparison",
        expression_column = "expression", facet_column = analysis_type, q_val_thresh = 0.05)
    expect_false("fdr_value_bh_adjustment" %in% names(result))
})

test_that("(KIT-324 T2) gene names UniProt lacks come from each accession's own FASTA GN=; UniProt's stay", {
    annotations <- data.frame(Entry = c("P1", "P2"), gene_names = c("UNI1", ""), stringsAsFactors = FALSE)
    attr(annotations, "annotation_outcome") <- list(reason = "x")
    # The S. aureus case shape of the sepsis data: DIA-NN lists this group's Genes as EW029_RS07655;EW029_RS10620, the
    # reverse of the accession order; the FASTA says which gene belongs to which accession.
    fasta <- data.frame(database_id = c("P1", "P2", "WP_000705236.1", "WP_000705240.1", "WP_9.1", "WP_10.1"),
        gene_name = c("FASTA1", "murA", "EW029_RS10620", "EW029_RS07655", NA, ""), stringsAsFactors = FALSE)
    identifiers <- c("P1", "P2", "WP_000705236.1;WP_000705240.1", "WP_9.1;WP_10.1;WP_11.1")
    result <- fillAnnotationGeneNamesFromFasta(annotations, identifiers, fasta)
    gene <- stats::setNames(result$gene_names, result$Entry)
    expect_identical(gene[["P1"]], "UNI1")
    expect_identical(gene[["P2"]], "murA")
    expect_identical(gene[["WP_000705236.1"]], "EW029_RS10620")
    expect_identical(gene[["WP_000705240.1"]], "EW029_RS07655")
    # a member with no GN= (missing, blank or not in the FASTA) stays blank: it is not given a neighbour's gene
    expect_false(any(c("WP_9.1", "WP_10.1", "WP_11.1") %in% names(gene)))
    expect_identical(attr(result, "annotation_outcome"), list(reason = "x"))
    expect_identical(fillAnnotationGeneNamesFromFasta(annotations, identifiers, NULL), annotations)
})

test_that("(KIT-324 T3) the design step fills the FASTA gene names after the empty-table test, and never into an empty table", {
    fasta <- data.frame(database_id = c("P1", "WP_1.1", "WP_2.1"), gene_name = c("FASTA1", "murA", "eno"),
        stringsAsFactors = FALSE)
    retrieve <- function(uniprot_table, source_dir) {
        testthat::local_mocked_bindings(
            recordUniprotOutcome = function(...) invisible(NULL),
            uniprotRecordRows = function() 0L,
            readDIAAnnotationIdentifiers = function(...) data.frame(Protein.Group = c("P1", "WP_1.1;WP_2.1")),
            getUniprotAnnotationsFull = function(...) uniprot_table,
            .package = "MultiScholaR")
        retrieveProtDesignUniprotAnnotations(NULL, NULL, "Protein.Group", 1280, resultsDir = withr::local_tempdir(),
            sourceDir = source_dir, fastaTable = fasta)
    }
    # UniProt gave one row: the accessions it does not know are filled, and the saved table holds them
    source_dir <- withr::local_tempdir()
    table <- retrieve(data.frame(Entry = "P1", gene_names = "UNI1", stringsAsFactors = FALSE), source_dir)
    expect_identical(table$gene_names[match(c("P1", "WP_1.1", "WP_2.1"), table$Entry)], c("UNI1", "murA", "eno"))
    expect_identical(readRDS(file.path(source_dir, "uniprot_dat_cln.RDS"))$Entry, table$Entry)
    # UniProt gave nothing: the table stays empty (not saved, enrichment refuses it, a retry is possible)
    source_dir <- withr::local_tempdir()
    table <- retrieve(createEmptyUniprotTable(), source_dir)
    expect_identical(nrow(table), 0L)
    expect_false(file.exists(file.path(source_dir, "uniprot_dat_cln.RDS")))
})

test_that("(KIT-324 T5) the study parameter pieces state real values and leave out what does not apply", {
    record <- list(steps = list(
        list(operation = "protein_peptide_count_filter", outcomes = list(proteins_after = 1503L)),
        list(operation = "protein_ruv_covariates", outcomes = list(rows = 1503L)),
        list(operation = "peptide_accession_cleanup", outcomes = list(protein_groups_before = 1600L, protein_groups_after = 1518L))))
    lines <- studyParameterProteinCountLines(list(final_for_de = 1503L), record)
    expect_identical(lines, c("Protein Filtering Summary:", "-------------------------",
        "* Proteins after QC filtering: 1503", "* Proteins after RUV filtering: 1503",
        "* Final proteins for DE analysis: 1503", ""))
    expect_identical(studyParameterProteinCountLines(list(), NULL), character(0))
    # a count the record holds as NA is unknown and is not printed
    na_record <- list(steps = list(list(operation = "protein_ruv_covariates", outcomes = list(rows = NA_integer_))))
    expect_false(any(grepl("RUV", studyParameterProteinCountLines(list(final_for_de = 5L), na_record))))
    # the cleanup counts: the producer's results carry none for the peptide-level cleanup, its record step does
    results <- list(cleanup_applied = TRUE, aggregation_method = "best")
    expect_identical(studyParameterCleanupCount(results, "before", record), 1600L)
    expect_identical(studyParameterCleanupCount(results, "after", record), 1518L)
    expect_identical(studyParameterCleanupCount(list(proteins_before = 7L), "before", record), 7L)
    expect_identical(studyParameterCleanupCount(results, "after", NULL), "N/A")
    # the quantity differs by route: the raw quantity through imputation to IQ on DIA, the normalised one on limpa
    expect_length(studyParameterQuantityLines("TMT"), 0L)
    dia <- paste(studyParameterQuantityLines("DIA"), collapse = " ")
    expect_match(dia, "Precursor.Quantity", fixed = TRUE)
    expect_false(grepl("Precursor.Normalised", dia, fixed = TRUE))
    expect_match(paste(studyParameterQuantityLines("DIA_LIMPA"), collapse = " "), "Precursor.Normalised", fixed = TRUE)
    expect_identical(studyParameterWorkflowType(list(globalParameters = list(workflow_type = "DIA_LIMPA"))), "DIA_LIMPA")
})

test_that("(KIT-324 T7) the sections left out of the limpa file are none the report or the record overlay reads", {
    unused <- studyParameterUnusedSections$DIA_LIMPA
    read_sections <- unique(vapply(workflowRecordReportSources, function(source) if (is.null(source$file)) NA_character_ else source$file[[1L]], ""))
    expect_length(intersect(unused, read_sections), 0L)
    expect_true(all(c("deAnalysisParameters", "normaliseBetweenSamples", "ruvIII_C_Varying", "peptideIntensityFiltering")
        %in% setdiff(read_sections, unused)))
    # the overlay's "default shown" note is the same for the file with and without the left-out sections
    config <- readConfigFile(system.file("config", "config.ini", package = "MultiScholaR"), create_workers = FALSE)
    record_path <- withr::local_tempfile(fileext = ".json")
    writeLines(jsonlite::toJSON(list(steps = list()), auto_unbox = TRUE), record_path)
    params <- stats::setNames(rep(list(1), length(workflowRecordReportSources)), names(workflowRecordReportSources))
    note <- function(sections) workflowRecordReportParameters(record_path, params,
        list(`Workflow Parameters` = list(`Parameters from Final S4 Object` = sections)))$record_defaults_note
    expect_identical(note(config[setdiff(names(config), unused)]), note(config))
})

test_that("(KIT-324 T8) the RUV optimisation block is skipped only when a covariates or correction result has no value", {
    empty <- list(best_percentage = NA_real_, best_k = NULL, best_control_genes_index = NULL)
    for (mode in c("covariates", "correction")) {
        expect_identical(buildWorkflowRuvOptimizationLines(empty, list(ruvCovariates = list(ruv_mode = mode))), character(0))
    }
    # a declared factors-in-model design (KIT-126 F-05) and the legacy sweep carry values: their block stays
    carried <- list(best_percentage = 100, best_k = 2L, best_control_genes_index = c(TRUE, FALSE, TRUE))
    for (mode in c("covariates", "correction", NA)) {
        printed <- utils::capture.output(lines <- buildWorkflowRuvOptimizationLines(carried, list(ruvCovariates = list(ruv_mode = mode))))
        expect_true("Automatic RUV Optimization Results:" %in% lines, info = mode)
        expect_true(any(grepl("100.0%", lines, fixed = TRUE)), info = mode)
    }
    # a result without a ruv_mode is as before
    printed <- utils::capture.output(lines <- buildWorkflowRuvOptimizationLines(empty, list()))
    expect_true("Automatic RUV Optimization Results:" %in% lines)
})

test_that("(KIT-324 T6) the progress total counts protein groups when two groups share one accession", {
    data <- data.frame(Run = "r1", Protein.Ids = c("p1", "p1", "p2"), Stripped.Sequence = c("s1", "s2", "s3"),
        Protein.Group = c("g1", "g2", "g3"), stringsAsFactors = FALSE)
    accumulator <- newDIAFilteringAccumulator(data[0, ], "Protein.Group")
    accumulator$push(data)
    expect_identical(accumulator$finish()$summary$proteins, 3L)
})

test_that("(KIT-324 T9) the DA publishes FASTA gene names when UniProt gave no row, without touching the project's annotation", {
    # the sepsis shape: RefSeq accessions UniProt does not know, the FASTA carries GN= (a member with none stays blank)
    fasta <- data.frame(database_id = c("WP_000705236.1", "WP_000705240.1", "WP_9.1"),
        gene_name = c("EW029_RS10620", "EW029_RS07655", NA), stringsAsFactors = FALSE)
    workflow <- list(uniprot_dat_cln = createEmptyUniprotTable(), aa_seq_tbl_final = fasta)
    shown <- protDaDisplayAnnotations(workflow$uniprot_dat_cln, workflow)
    expect_identical(shown$gene_names[match(c("WP_000705236.1", "WP_000705240.1"), shown$Entry)],
        c("EW029_RS10620", "EW029_RS07655"))
    expect_false("WP_9.1" %in% shown$Entry)
    # no annotation at all (NULL) gives the same names; without a FASTA table, or without any GN=, nothing changes
    expect_identical(protDaDisplayAnnotations(NULL, workflow)$gene_names, shown$gene_names)
    expect_null(protDaDisplayAnnotations(NULL, list()))
    expect_null(protDaDisplayAnnotations(NULL, list(aa_seq_tbl_final = fasta[3L, ])))
    # UniProt's own names are kept
    uniprot <- data.frame(Entry = "WP_000705236.1", gene_names = "murA", stringsAsFactors = FALSE)
    expect_identical(protDaDisplayAnnotations(uniprot, workflow)$gene_names, c("murA", "EW029_RS07655"))
    # the DA step's annotation carries them, and the project's table is as it was (so enrichment still refuses it)
    bus <- workflow
    fetched <- fetchProtDaAnnotations(bus, NULL, NULL)
    expect_identical(fetched$gene_names[match("WP_000705240.1", fetched$Entry)], "EW029_RS07655")
    expect_identical(nrow(bus$uniprot_dat_cln), 0L)
})
