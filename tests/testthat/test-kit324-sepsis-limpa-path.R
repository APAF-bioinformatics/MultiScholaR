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

test_that("(KIT-324 T2) gene names UniProt lacks come from the search output; UniProt's stay", {
    annotations <- data.frame(Entry = c("P1", "P2"), gene_names = c("UNI1", ""), stringsAsFactors = FALSE)
    attr(annotations, "annotation_outcome") <- list(reason = "x")
    groups <- data.frame(Protein.Group = c("P1", "P2", "WP_1.1", "WP_2.1;WP_3.1", "WP_4.1;WP_5.1", "WP_6.1"),
        Genes = c("DIAN1", "murA", "eno", "geneA;geneB", "oneGene", "a;b"), stringsAsFactors = FALSE)
    result <- fillAnnotationGeneNamesFromSearch(annotations, groups)
    gene <- stats::setNames(result$gene_names, result$Entry)
    expect_identical(gene[["P1"]], "UNI1")
    expect_identical(gene[["P2"]], "murA")
    expect_identical(gene[["WP_1.1"]], "eno")
    expect_identical(gene[["WP_2.1"]], "geneA")
    expect_identical(gene[["WP_3.1"]], "geneB")
    expect_identical(gene[["WP_4.1"]], "oneGene")
    expect_identical(gene[["WP_5.1"]], "oneGene")
    expect_false("WP_6.1" %in% names(gene))
    expect_identical(attr(result, "annotation_outcome"), list(reason = "x"))
    expect_identical(attr(result, "gene_names_from_search"), 6L)
    expect_identical(fillAnnotationGeneNamesFromSearch(annotations, NULL), annotations)
})

test_that("(KIT-324 T3) the design step's annotation fills the gene names when UniProt gave nothing", {
    testthat::local_mocked_bindings(
        recordUniprotOutcome = function(...) invisible(NULL),
        uniprotRecordRows = function() 0L,
        readDIAAnnotationIdentifiers = function(...) data.frame(Protein.Group = c("WP_1.1", "WP_2.1")),
        getUniprotAnnotationsFull = function(...) createEmptyUniprotTable(),
        readDIAAnnotationGenes = function(...) data.frame(Protein.Group = c("WP_1.1", "WP_2.1"), Genes = c("murA", "eno")),
        .package = "MultiScholaR")
    source_dir <- withr::local_tempdir()
    table <- retrieveProtDesignUniprotAnnotations(NULL, NULL, "Protein.Group", 1280,
        resultsDir = withr::local_tempdir(), sourceDir = source_dir)
    expect_identical(table$gene_names[match(c("WP_1.1", "WP_2.1"), table$Entry)], c("murA", "eno"))
    expect_true(file.exists(file.path(source_dir, "uniprot_dat_cln.RDS")))
})

test_that("(KIT-324 T4) the notice says the gene names came from the search results", {
    notice <- uniprotAnnotationNotice(list(reason = "no_uniprot_accessions", requested = 3L, gene_names_from_search = 3L))
    expect_match(notice, "gene names of 3 proteins are taken from the search results", fixed = TRUE)
    expect_false(grepl("results tables have no gene names", notice, fixed = TRUE))
})

test_that("(KIT-324 T5) the study parameter pieces state real values and leave out what does not apply", {
    record <- list(steps = list(
        list(operation = "protein_peptide_count_filter", outcomes = list(proteins_after = 1503L)),
        list(operation = "protein_ruv_covariates", outcomes = list(rows = 1503L))))
    lines <- studyParameterProteinCountLines(list(final_for_de = 1503L), record)
    expect_identical(lines, c("Protein Filtering Summary:", "-------------------------",
        "* Proteins after QC filtering: 1503", "* Proteins after RUV filtering: 1503",
        "* Final proteins for DE analysis: 1503", ""))
    expect_false(any(grepl("N/A", studyParameterProteinCountLines(list(), NULL))))
    expect_identical(studyParameterProteinCountLines(list(), NULL), character(0))
    expect_identical(studyParameterCleanupCount(list(protein_groups_before = 1518L), "before"), 1518L)
    expect_identical(studyParameterCleanupCount(list(), "after"), "N/A")
    expect_length(studyParameterQuantityLines("TMT"), 0L)
    expect_match(paste(studyParameterQuantityLines("DIA_LIMPA"), collapse = " "), "Precursor.Normalised", fixed = TRUE)
    expect_identical(studyParameterWorkflowType(list(globalParameters = list(workflow_type = "DIA_LIMPA"))), "DIA_LIMPA")
    expect_true(all(c("ruvIII_C_Varying", "normaliseBetweenSamples") %in% studyParameterUnusedSections$DIA_LIMPA))
    expect_identical(buildWorkflowRuvOptimizationLines(list(best_k = 2L), list(ruvCovariates = list(ruv_mode = "covariates"))),
        character(0))
    legacy <- utils::capture.output(lines <- buildWorkflowRuvOptimizationLines(list(best_k = 2L), list()))
    expect_true("Automatic RUV Optimization Results:" %in% lines)
})

test_that("(KIT-324 T6) the progress total counts protein groups when two groups share one accession", {
    data <- data.frame(Run = "r1", Protein.Ids = c("p1", "p1", "p2"), Stripped.Sequence = c("s1", "s2", "s3"),
        Protein.Group = c("g1", "g2", "g3"), stringsAsFactors = FALSE)
    accumulator <- newDIAFilteringAccumulator(data[0, ], "Protein.Group")
    accumulator$push(data)
    expect_identical(accumulator$finish()$summary$proteins, 3L)
})
