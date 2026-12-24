# G2-05: an identifier column that holds only numbers runs through the differential analysis; identifiers are labels.

g205Assay <- function(ids) {
    data.frame(id = ids, name = paste("feature", seq_along(ids)), s1 = c(1, 2, 3), s2 = c(2, 3, 4),
        s3 = c(3, 5, 7), s4 = c(4, 6, 9))
}
g205Design <- data.frame(Run = paste0("s", 1:4), group = c("A", "A", "B", "B"))

test_that("G2-05: numeric and text identifiers name the matrix rows and the annotation alike", {
    for (prepare in list(prepareLipidDaAssayInput, prepareMetabDaAssayInput)) {
        numbers <- prepare(g205Assay(c(1, 100000, 200000)), "a", g205Design, "Run", "id", "name")
        expect_identical(rownames(numbers$expr_matrix), c("1", "100000", "200000"))
        expect_identical(numbers$annotation_info[[1L]], c("1", "100000", "200000"))
        text <- prepare(g205Assay(c("007", "A-1", "100000")), "a", g205Design, "Run", "id", "name")
        expect_identical(rownames(text$expr_matrix), c("007", "A-1", "100000"))
        expect_identical(text$annotation_info[[1L]], c("007", "A-1", "100000"))
    }
})

test_that("G2-05: numeric gene identifiers join the transcriptomics results", {
    top <- data.frame(logFC = c(1, -1), FDR = c(0.01, 0.02), row.names = c("100000", "7157"))
    counts <- data.frame(GeneID = c(7157, 100000), GeneName = c("TP53", ""))
    out <- trxAnnotateDe(top, counts, "B-A")$de_annotated
    expect_identical(out$GeneID, c("100000", "7157"))
    expect_identical(out$DisplaySymbol, c("100000", "TP53"))
})

test_that("G2-05: the preflight before the run does not take a numeric identifier column for a sample", {
    design <- data.frame(Run = c("s1", "s2", "s3", "s4"), group = rep(c("A", "B"), each = 2), replicates = c(1, 2, 1, 2))
    contrasts <- data.frame(contrasts = "groupB-groupA", friendly_names = "B_vs_A")
    assay <- data.frame(Feature.Name = 1001:1003, s1 = c(1, 2, 3), s2 = c(2, 3, 4), s3 = c(3, 4, 5), s4 = c(4, 5, 6))
    metab <- methods::new("MetaboliteAssayData", metabolite_data = list(a = assay), design_matrix = design,
        metabolite_id_column = "Feature.Name", annotation_id_column = "Feature.Name", sample_id = "Run", group_id = "group")
    preflight <- omicGuiMetabDa()$preflight(metab, contrasts, "~ 0 + group")
    expect_identical(preflight$errors, character())
    lipid <- methods::new("LipidomicsAssayData", lipid_data = list(a = assay), design_matrix = design,
        lipid_id_column = "Feature.Name", annotation_id_column = "Feature.Name", sample_id = "Run", group_id = "group")
    expect_identical(validateLipidDaAnalysisPreflight(lipid, contrasts, "~ 0 + group")$errors, character())
})
