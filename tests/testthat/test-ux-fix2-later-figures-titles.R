# UX audit G4-14: a volcano's title reads "A compared with B" from the names the user gave, on the page and in the saved
# files. Names the user gave a comparison, stored keys and file names are unchanged.

test_that("a comparison is named 'A compared with B', and anything else is shown as it is", {
    expect_identical(daComparisonTitle("KO_vs_WT"), "KO compared with WT")
    expect_identical(daComparisonTitle("groupKO-groupWT"), "KO compared with WT")
    expect_identical(daComparisonTitle("KO_vs_WT=groupKO-groupWT"), "KO compared with WT")
    # A dot in a group name is `_` in the listed name; the expression keeps it.
    expect_identical(daComparisonTitle("day_1_vs_WT", "groupday.1-groupWT"), "day.1 compared with WT")
    # A name the user gave, and an expression that is not two groups.
    expect_identical(daComparisonTitle("Treatment effect", "groupKO-groupWT"), "Treatment effect")
    expect_identical(daComparisonTitle("(groupA+groupB)/2-groupC"), "(groupA+groupB)/2-groupC")
    expect_identical(daComparisonTitle("Dose"), "Dose")
    expect_identical(daComparisonTitle("a_vs_b_vs_c"), "a_vs_b_vs_c")
    expect_identical(daComparisonTitle(NA_character_), NA_character_)
})

volcanoRows <- function(id) {
    rows <- data.frame(comparison = "groupKO-groupWT", friendly_name = "KO_vs_WT", assay = "A1", logFC = c(2, -2, 0.1),
        raw_pvalue = c(0.001, 0.002, 0.5), fdr_value_bh = c(0.01, 0.02, 0.6),
        fdr_qvalue = c(0.01, 0.02, 0.6), significant = c("Up", "Down", "NS"))
    rows[[paste0(id, "_id")]] <- c("F1", "F2", "F3")
    rows[[paste0(id, "_name")]] <- c("One", "Two", "Three")
    rows
}

test_that("the lipid and metabolite volcano titles name the comparison for either stored name", {
    for (selected in c("KO_vs_WT", "groupKO-groupWT")) {
        lipid <- generateLipidDAVolcanoStatic(list(da_lipids_long = volcanoRows("lipid")), selected, show_labels = FALSE)
        metab <- generateMetabDAVolcanoStatic(list(da_metabolites_long = volcanoRows("metabolite")), selected,
            show_labels = FALSE)
        expect_identical(lipid$labels$title, "Volcano Plot: KO compared with WT")
        expect_identical(metab$labels$title, "Volcano Plot: KO compared with WT")
    }
})

test_that("the proteomics and transcriptomics volcano titles name the comparison", {
    protein <- data.frame(comparison = "KO_vs_WT", Protein.Ids = c("P1", "P2", "P3"), log2FC = c(2, -2, 0.1),
        raw_pvalue = c(0.001, 0.002, 0.5), fdr_qvalue = c(0.01, 0.02, 0.6), fdr_value_bh = c(0.01, 0.02, 0.6))
    plot <- suppressMessages(generateProtDAVolcanoStatic(list(da_proteins_long = protein), "KO_vs_WT", show_labels = FALSE))
    expect_identical(plot$labels$title, "Volcano Plot: KO compared with WT")
    genes <- data.frame(GeneID = c("g1", "g2", "g3"), DisplaySymbol = c("a", "b", "c"), logFC = c(2, -2, 0.1),
        PValue = c(0.001, 0.002, 0.5), FDR = c(0.01, 0.02, 0.6))
    expect_identical(trxVolcano(genes, "KO_vs_WT")$plot$labels$title, "Volcano Plot: KO compared with WT")
})

test_that("enrichment plot titles and comparison axes name the comparison", {
    expect_identical(daComparisonLabels(factor(c("KO_vs_WT", "Dose"))), c("KO compared with WT", "Dose"))
    terms <- list(result = data.frame(source = "GO:BP", p_value = 0.01, term_size = 10L, intersection_size = 3L,
        term_name = "a term", term_id = "GO:1"), meta = list(query_metadata = list(user_threshold = 0.05)))
    built <- buildEnrichmentGgplot(terms, "KO_vs_WT", "up")
    expect_identical(built$labels$title, "Enrichment for KO compared with WT (up-regulated)")
})
