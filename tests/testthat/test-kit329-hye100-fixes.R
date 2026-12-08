# KIT-329: the HYE100 benchmark through the DIA and DIA_LIMPA routes (2026-12-08). Each test fails on the code before
# the change. Synthetic data only; the identifiers have the shapes of a DIA-NN 1.6 report.

kit329Quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

kit329Groups <- c(
    "1/sp|P37108|SRP14_HUMAN",
    "2/sp|P0A6F5|CH60_ECOLI/reverse_sp|Q9Y2X3|NOP58_HUMAN",
    "1/tr|C8Z3E4|C8Z3E4_YEAS8",
    "3/sp|P05091|ALDH2_HUMAN/sp|P49189|AL9A1_HUMAN/reverse_sp|P48448|AL3B2_HUMAN")

test_that("(KIT-329 T1a) a DIA-NN 1.6 group is read as its accessions, decoys tagged, other texts untouched", {
    expect_identical(normaliseProteinGroupText(kit329Groups), c("P37108", "P0A6F5;REV__Q9Y2X3", "C8Z3E4",
        "P05091;P49189;REV__P48448"))
    expect_identical(normaliseProteinGroupText("1/sp|P37108|SRP14_HUMAN", delim = ":"), "P37108")
    plain <- c("P12345;Q67890", "WP_1.1;WP_2.1", "sp|P1|N_HUMAN", "REV__P1", "1/12345", NA_character_, "")
    expect_identical(normaliseProteinGroupText(plain), plain)
    expect_identical(normaliseProteinGroupText(character()), character())
})

test_that("(KIT-329 T1b) the organism count matches a mixed-species FASTA to the entries of the groups", {
    mapping <- dplyr::tibble(
        uniprot_acc = c("P37108", "P0A6F5", "Q9Y2X3", "P05091", "P49189", "Q99999"),
        organism_name = c("Homo sapiens", "Escherichia coli (strain K12)", "Homo sapiens", "Homo sapiens",
            "Homo sapiens", "Saccharomyces cerevisiae"),
        taxon_id = c(9606L, 83333L, 9606L, 9606L, 9606L, 559292L))
    distribution <- kit329Quiet(analyzeOrganismDistribution(kit329Groups, mapping))
    counted <- stats::setNames(distribution$protein_count, distribution$organism_name)
    # SRP14, ALDH2, AL9A1 are human; CH60 is E. coli; the two decoy entries are not counted; C8Z3E4 is not in the FASTA
    expect_identical(counted[["Homo sapiens"]], 3L)
    expect_identical(counted[["Escherichia coli (strain K12)"]], 1L)
    expect_identical(counted[["[Unmatched/Unknown]"]], 1L)
    expect_false(any(is.na(distribution$taxon_id) & distribution$organism_name != "[Unmatched/Unknown]"))
    # the import check that stops an import whose FASTA holds none of the proteins does not stop this one
    expect_false(protImportFastaLacksDataProteins(mapping, kit329Groups))
    # F12: an all-decoy group, or a decoy accession in a plain list, is not counted for any input
    withDecoys <- c(kit329Groups, "1/reverse_sp|Q9Y2X3|NOP58_HUMAN", "REV__P37108;P05091")
    again <- kit329Quiet(analyzeOrganismDistribution(withDecoys, mapping))
    expect_identical(stats::setNames(again$protein_count, again$organism_name), counted)
})

test_that("(KIT-329 T1c) the accession cleanup picks each group's accession, not the group text; decoys are left out", {
    groups <- data.frame(Protein.Group = kit329Groups, Protein.Ids = kit329Groups, stringsAsFactors = FALSE)
    detail <- data.frame(uniprot_acc = c("P37108", "P0A6F5", "Q9Y2X3", "P05091", "P49189"),
        gene_name = c("SRP14", "groL", "NOP58", "ALDH2", "ALDH9A1"), annotation_score = 5, stringsAsFactors = FALSE)
    chosen <- kit329Quiet(chooseBestProteinAccessionHelper(input_tbl = groups, acc_detail_tab = detail,
        accessions_column = Protein.Ids, row_id_column = "uniprot_acc", group_id = Protein.Group, delim = ";"))
    accession <- stats::setNames(chosen$uniprot_acc, chosen$Protein.Group)
    expect_identical(accession[[kit329Groups[[1]]]], "P37108")
    expect_identical(accession[[kit329Groups[[2]]]], "P0A6F5")      # the decoy Q9Y2X3 is dropped
    expect_identical(accession[[kit329Groups[[3]]]], "C8Z3E4")      # not in the FASTA: its own accession
    expect_setequal(strsplit(accession[[kit329Groups[[4]]]], ";")[[1]], c("P05091", "P49189"))
    ranked <- kit329Quiet(rankProteinAccessionHelper(input_tbl = data.frame(id = kit329Groups[[1]],
        id_list = "1/sp|P37108|SRP14_HUMAN", stringsAsFactors = FALSE), acc_detail_tab = detail,
        accessions_column = id_list, row_id_column = "uniprot_acc", group_id = id, delim = ";"))
    expect_identical(ranked$uniprot_acc, "P37108")
})

kit329DaObject <- function() {
    set.seed(3290001)
    proteins <- 60L
    groups <- rep(c("A", "B"), each = 4L)
    level <- stats::rnorm(proteins, 22, 2)
    effect <- as.numeric(seq_len(proteins) <= 40L) * 4
    x <- level + outer(effect, as.numeric(groups == "B")) + matrix(stats::rnorm(proteins * 8L, sd = 0.2), proteins)
    dimnames(x) <- list(paste0("P", seq_len(proteins)), paste0("S", 1:8))
    design <- data.frame(Run = colnames(x), group = groups, replicates = colnames(x), stringsAsFactors = FALSE)
    ProteinQuantitativeData(protein_quant_table = data.frame(Protein.Ids = rownames(x), x, row.names = NULL,
        check.names = FALSE, stringsAsFactors = FALSE), design_matrix = design, sample_id = "Run", group_id = "group",
        technical_replicate_id = "replicates", protein_id_column = "Protein.Ids",
        protein_id_table = data.frame(Protein.Ids = rownames(x), gene_names = paste0("GENE_", rownames(x)),
            stringsAsFactors = FALSE), args = list())
}

test_that("(KIT-329 T2) the proteomics volcano is drawn at the raw p-value height, so strong proteins keep their order", {
    testthat::local_mocked_bindings(plotRle = function(...) ggplot2::ggplot(), plotPca = function(...) ggplot2::ggplot(),
        plotNumOfValuesNoLog = function(...) ggplot2::ggplot(), .package = "MultiScholaR")
    result <- kit329Quiet(differentialAbundanceAnalysis(kit329DaObject(),
        contrasts_tbl = data.frame(contrasts = "B_vs_A=groupB-groupA", stringsAsFactors = FALSE),
        formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = TRUE,
        eBayes_robust = TRUE, args_row_id = "Protein.Ids", qvalue_column = "fdr_qvalue", raw_pvalue_column = "raw_pvalue"))
    plot <- result$list_of_volcano_plots$plot[[1L]]
    data <- plot$data
    expect_equal(data$lqm, -log10(data$raw_pvalue))
    # the adjusted value ties many strong proteins on one height; the raw p-value does not
    expect_lt(length(unique(round(-log10(data$fdr_qvalue), 8))), length(unique(round(data$lqm, 8))))
    # the colours still follow the adjusted column
    expect_identical(as.character(data$colour) == "purple", data$fdr_qvalue < 0.05)
    # the threshold line is the largest significant p-value on the same scale
    line <- plot$layers[[which(vapply(plot$layers, function(l) inherits(l$geom, "GeomHline"), NA))]]$data$yintercept
    if (is.null(line)) line <- plot$layers[[which(vapply(plot$layers, function(l) inherits(l$geom, "GeomHline"), NA))]]$geom_params$yintercept
    expect_equal(line, -log10(max(data$raw_pvalue[data$fdr_qvalue < 0.05])))
})

test_that("(KIT-329 T2b) the written contrast volcano is drawn at the raw p-value height, with the adjusted call kept", {
    raw_p <- c(1e-14, 1e-13, 1e-12, 1e-9, 0.01, 0.2, 0.6)
    q <- c(3e-12, 3e-12, 3e-12, 3e-12, 0.02, 0.4, 0.7)       # the running minimum ties the strongest proteins
    table <- data.frame(log2FC = c(3, -3, 3.2, 2.9, 0.1, 0.0, -0.1), raw_pvalue = raw_p, fdr_qvalue = q) |>
        dplyr::mutate(lqm = -log10(fdr_qvalue), label = ifelse(fdr_qvalue < 0.05, "Significant", "Not sig."),
            colour = factor(ifelse(fdr_qvalue < 0.05, "purple", "black"), levels = c("black", "purple")))
    plot <- plotProtVolcanoAtPValue(table, "A-B", log_fc_column = "log2FC", fdr_column = "fdr_qvalue", q_val_thresh = 0.05)
    expect_equal(plot$data$lqm, -log10(raw_p))
    expect_identical(length(unique(plot$data$lqm)), 7L)
    expect_identical(as.character(plot$data$label), table$label)
    hline <- plot$layers[[which(vapply(plot$layers, \(l) inherits(l$geom, "GeomHline"), NA))]]
    intercept <- hline$data$yintercept %||% hline$geom_params$yintercept
    expect_equal(intercept, -log10(0.01))
    # without a raw p-value column the plot is as before
    old <- plotProtVolcanoAtPValue(table[setdiff(names(table), "raw_pvalue")], "A-B", log_fc_column = "log2FC",
        fdr_column = "fdr_qvalue", q_val_thresh = 0.05)
    expect_equal(old$data$lqm, -log10(q))
})

test_that("(KIT-329 T3) a PCA axis never reports more than 100% of the variance", {
    expect_identical(formatPcaPercentExplained(1.02), 100)
    expect_identical(formatPcaPercentExplained(0.994), 99)
    expect_identical(formatPcaPercentExplained(-0.001), 0)
    set.seed(3290002)
    x <- matrix(stats::rnorm(40 * 6, 20, 2), 40, 6, dimnames = list(paste0("P", 1:40), paste0("S", 1:6)))
    x[1:40, ] <- x[1:40, ] + stats::rnorm(40, sd = 5)
    x[sample(length(x), 12)] <- NA
    design <- data.frame(Sample_ID = colnames(x), group = rep(c("A", "B"), 3), stringsAsFactors = FALSE)
    plot <- kit329Quiet(plotPcaHelper(x, design, sample_id_column = "Sample_ID", grouping_variable = "group",
        title = "t", cv_percentile = 0))
    percent <- as.numeric(sub("^PC[12] \\(([0-9]+)%.*", "\\1", c(plot$labels$x, plot$labels$y)))
    expect_true(all(percent <= 100))
})

test_that("(KIT-329 T4) a protein step that removes proteins removes their peptides from the carried totals", {
    owner <- new.env()
    owner$filtering_progress <- methods::new("FilteringProgress", steps = "2_qval_filtered", proteins = 3,
        total_peptides = 10, peptides_per_protein = list(data.frame(Protein.Ids = c("P1", "P2", "P3"),
            n_peptides = c(5, 3, 2), stringsAsFactors = FALSE)),
        proteins_per_run = list(data.frame(Run = "r1", n_proteins = 3)),
        peptides_per_run = list(data.frame(Run = "r1", n_peptides = 10)))
    summary <- structure(list(is_protein_quant = TRUE, proteins = 2L, proteins_per_run = data.frame(Run = "r1",
        n_proteins = 2L), protein_ids = c("P1", "P3"), total_peptides = NA_integer_, peptides_per_protein = data.frame(),
        peptides_per_run = data.frame()), class = "DIAFilteringSummary")
    kit329Quiet(updateProteinFiltering(summary, "11_peptide_count_filtered", progress_owner = owner))
    progress <- owner$filtering_progress
    expect_identical(progress@total_peptides, c(10, 7))
    expect_identical(progress@peptides_per_protein[[2L]]$Protein.Ids, c("P1", "P3"))
    # peptides keyed by one accession per group (the limpa route after its accession cleanup), proteins keyed by group
    owner$filtering_progress@peptides_per_protein[[2L]] <- data.frame(Protein.Ids = c("P1", "P2", "P3"),
        n_peptides = c(5, 3, 2), stringsAsFactors = FALSE)
    summary$protein_ids <- c("1/sp|P1|A_HUMAN", "2/sp|P3|C_HUMAN/reverse_sp|P2|B_HUMAN")
    kit329Quiet(updateProteinFiltering(summary, "11b_by_accession", progress_owner = owner))
    expect_identical(owner$filtering_progress@total_peptides[[3L]], 7)
    # a summary without its protein ids carries the earlier step forward, as before
    summary$protein_ids <- NULL
    kit329Quiet(updateProteinFiltering(summary, "12_next", progress_owner = owner))
    expect_identical(owner$filtering_progress@total_peptides, c(10, 7, 7, 7))
})

test_that("(KIT-329 T4b) progress ids are matched per row: direct, isoform-stripped or by entry, nothing silently dropped", {
    carried <- function(keys, n) methods::new("FilteringProgress", steps = "2_qval_filtered", proteins = length(keys),
        total_peptides = sum(n), peptides_per_protein = list(data.frame(Protein.Ids = keys, n_peptides = n,
            stringsAsFactors = FALSE)), proteins_per_run = list(data.frame(Run = "r1", n_proteins = length(keys))),
        peptides_per_run = list(data.frame(Run = "r1", n_peptides = sum(n))))
    summary <- function(ids) structure(list(is_protein_quant = TRUE, proteins = length(ids), proteins_per_run =
        data.frame(Run = "r1", n_proteins = length(ids)), protein_ids = ids, total_peptides = NA_integer_,
        peptides_per_protein = data.frame(), peptides_per_run = data.frame()), class = "DIAFilteringSummary")
    run <- function(keys, n, ids) {
        owner <- new.env()
        owner$filtering_progress <- carried(keys, n)
        kit329Quiet(updateProteinFiltering(summary(ids), "11_peptide_count_filtered", progress_owner = owner))
        owner$filtering_progress
    }
    # mixed: one group matches exactly, one differs by an isoform suffix, one is keyed by an entry of a shared group;
    # nothing is removed, so the total is carried exactly (all-or-nothing matching dropped the last two)
    kept <- run(c("P11111", "P22222", "P33333"), c(5, 3, 2), c("P11111", "P22222-2", "P33333;P44444"))
    expect_identical(kept@total_peptides, c(10, 10))
    expect_identical(kept@peptides_per_protein[[2L]]$Protein.Ids, c("P11111", "P22222", "P33333"))
    # the same with a group removed: the total is reduced by exactly its peptides
    less <- run(c("P11111", "P22222", "P33333"), c(5, 3, 2), c("P11111", "P33333;P44444"))
    expect_identical(less@total_peptides, c(10, 7))
    # nothing matches: carried unchanged
    none <- run(c("P11111", "P22222"), c(5, 3), "Z99999")
    expect_identical(none@total_peptides, c(8, 8))
})

test_that("(KIT-329 T4c) the carried keys are read as group text (iq route) and a row without a key stays", {
    owner <- new.env()
    owner$filtering_progress <- methods::new("FilteringProgress", steps = "2_qval_filtered", proteins = 4,
        total_peptides = 14, peptides_per_protein = list(data.frame(Protein.Ids = c("1/sp|P1|A_HUMAN",
            "2/sp|P2|B_HUMAN/sp|P3|C_HUMAN", "1/sp|P4|D_HUMAN", NA), n_peptides = c(5, 3, 4, 2), stringsAsFactors = FALSE)),
        proteins_per_run = list(data.frame(Run = "r1", n_proteins = 4)),
        peptides_per_run = list(data.frame(Run = "r1", n_peptides = 14)))
    summary <- structure(list(is_protein_quant = TRUE, proteins = 2L, proteins_per_run = data.frame(Run = "r1",
        n_proteins = 2L), protein_ids = c("1/sp|P1|A_HUMAN", "2/sp|P2|B_HUMAN/sp|P3|C_HUMAN"),
        total_peptides = NA_integer_, peptides_per_protein = data.frame(), peptides_per_run = data.frame()),
        class = "DIAFilteringSummary")
    kit329Quiet(updateProteinFiltering(summary, "11_peptide_count_filtered", progress_owner = owner))
    # P4 is removed (4 peptides); the keyless row (2) stays, so the total is an upper bound: 14 - 4 = 10
    expect_identical(owner$filtering_progress@total_peptides, c(14, 10))
})

test_that("(KIT-329 F13) gene names from the FASTA are looked up for the accessions of count-prefixed group text", {
    annotations <- data.frame(Entry = "P1", gene_names = "UNI1", stringsAsFactors = FALSE)
    fasta <- data.frame(database_id = c("P1", "P2", "P3"), gene_name = c("FASTA1", "geneB", "geneC"),
        stringsAsFactors = FALSE)
    result <- fillAnnotationGeneNamesFromFasta(annotations, c("1/sp|P1|A_HUMAN", "2/sp|P2|B_HUMAN/sp|P3|C_HUMAN"), fasta)
    gene <- stats::setNames(result$gene_names, result$Entry)
    expect_identical(gene[["P1"]], "UNI1")
    expect_identical(gene[["P2"]], "geneB")
    expect_identical(gene[["P3"]], "geneC")
    expect_false(any(grepl("|", result$Entry, fixed = TRUE)))
})

test_that("(KIT-329 F9) a failed read of the retained protein ids is logged with the step named, not swallowed", {
    summary <- structure(list(is_protein_quant = TRUE, protein_ids = NULL), class = "DIAFilteringSummary")
    messages <- character()
    result <- withCallingHandlers(
        suppressWarnings(withDIAProteinProgressIds("not a manager", list(), summary, step = "11_peptide_count_filtered")),
        message = function(m) { messages <<- c(messages, conditionMessage(m)); invokeRestart("muffleMessage") })
    expect_identical(result, summary)
    expect_true(any(grepl("11_peptide_count_filtered", messages, fixed = TRUE)))
    expect_true(any(grepl("could not be read", messages, fixed = TRUE)))
})

test_that("(KIT-329 F2) the enrichment organism filter reads the HYE report shape and drops decoy-only groups", {
    table <- data.frame(Protein.Group = c("2/sp|P1|A_HUMAN/reverse_sp|P2|B_HUMAN", "1/sp|P3|C_ECOLI",
        "1/reverse_sp|P1|A_HUMAN"), logFC = c(1, 2, 3), stringsAsFactors = FALSE)
    mapping <- data.frame(uniprot_acc = c("P1", "P2", "P3"), taxon_id = c("9606", "9606", "83333"),
        stringsAsFactors = FALSE)
    methods::setClass("kit329IdStub", representation(protein_id_column = "character"))
    withr::defer(methods::removeClass("kit329IdStub"))
    stub <- methods::new("kit329IdStub", protein_id_column = "Protein.Group")
    holder <- methods::new("da_results_for_enrichment", contrasts = tibble::tibble(contrast = "c1"),
        da_data = list(c1 = table), design_matrix = data.frame(sample = "S1", stringsAsFactors = FALSE))
    kept <- applyProtEnrichOrganismFilter(holder, mapping, "9606", currentS4Object = stub,
        catFn = function(...) invisible(NULL))$daResultsForEnrichment@da_data$c1
    expect_identical(kept$Protein.Group, "2/sp|P1|A_HUMAN/reverse_sp|P2|B_HUMAN")
})

test_that("(KIT-329 T5) the peptide intensity preview waits for an input the browser has not sent, and still names a bad one", {
    workflow <- list(state_manager = "present")
    expect_error(buildPeptideIntensityThresholdPreview(workflow, NULL, 1), class = "shiny.silent.error")
    expect_error(buildPeptideIntensityThresholdPreview(workflow, 2, NULL), class = "shiny.silent.error")
    expect_error(buildPeptideIntensityThresholdPreview(workflow, NA, 1), "Min replicates per group must be a positive integer")
    expect_error(buildPeptideIntensityThresholdPreview(workflow, 0, 1), "positive integer")
    expect_match(buildPeptideIntensityThresholdPreview(workflow, 2, 1)$groupwiseText, ">= 2 distinct")
})
