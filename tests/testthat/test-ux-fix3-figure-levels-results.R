# The design's list of values is for figures only: an object with it and one without it (saved by an earlier version)
# give the same result tables, for every omic.

withoutLevels <- function(object) {
    object@args$figure_levels <- NULL
    object
}

contrasts <- data.frame(contrasts = "KO_vs_WT=groupKO-groupWT", stringsAsFactors = FALSE)

tables <- function(result) lapply(result, function(one) one@contrasts_results_table)

design <- data.frame(Run = paste0("s", 1:6), group = rep(c("WT", "KO"), each = 3L), replicates = rep(1:3, 2L))

quantTable <- function(id) {
    set.seed(3L)
    values <- matrix(stats::rnorm(40L * 6L, 20), 40L, dimnames = list(NULL, design$Run))
    stats::setNames(data.frame(paste0("F", 1:40), values, check.names = FALSE), c(id, design$Run))
}

test_that("lipid and metabolite differential results do not depend on the list", {
    objects <- list(
        createLipidomicsAssayData(lipid_data = list(Assay1 = quantTable("Name")), design_matrix = design,
            lipid_id_column = "Name", sample_id = "Run", group_id = "group"),
        createMetaboliteAssayData(metabolite_data = list(Assay1 = quantTable("Name")), design_matrix = design,
            metabolite_id_column = "Name", sample_id = "Run", group_id = "group"))
    for (object in objects) {
        stamped <- omicsStampFigureLevels(object)
        run <- function(x) suppressWarnings(suppressMessages(differentialAbundanceAnalysis(list(a = x),
            contrasts_tbl = contrasts, formula_string = "~ 0 + group", treat_lfc_cutoff = 0)))
        first <- tables(run(stamped))
        expect_gt(length(first$a), 0L)
        expect_identical(first, tables(run(withoutLevels(stamped))))
    }
})

test_that("protein differential results do not depend on the list", {
    object <- ProteinQuantitativeData(protein_quant_table = quantTable("Protein.Ids"), protein_id_column = "Protein.Ids",
        protein_id_table = data.frame(Protein.Ids = paste0("F", 1:40)), design_matrix = design, sample_id = "Run",
        group_id = "group", technical_replicate_id = NA_character_, args = list())
    stamped <- omicsStampFigureLevels(object)
    run <- function(x) {
        result <- NULL
        utils::capture.output(result <- suppressWarnings(suppressMessages(differentialAbundanceAnalysis(x,
            contrasts_tbl = contrasts, formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0,
            eBayes_trend = TRUE, eBayes_robust = TRUE, args_row_id = "Protein.Ids", qvalue_column = "fdr_qvalue",
            raw_pvalue_column = "raw_pvalue"))))
        result
    }
    first <- run(stamped)
    second <- run(withoutLevels(stamped))
    compared <- intersect(c("contrasts_results_table", "results_table_long", "num_sig_diff_table"), methods::slotNames(first))
    expect_gt(length(compared), 0L)
    for (slot in compared) expect_identical(methods::slot(first, slot), methods::slot(second, slot))
})

test_that("the transcriptomics test reads the same counts and design with and without the list", {
    set.seed(4L)
    design <- data.frame(Run = paste0("s", 1:6), group = rep(c("WT", "KO"), each = 3L), replicates = rep(1:3, 2L))
    counts <- data.frame(GeneID = paste0("g", 1:50), GeneName = paste0("n", 1:50),
        matrix(stats::rpois(300L, 200), 50L, dimnames = list(NULL, design$Run)), check.names = FALSE)
    object <- trxDesignObject(list(data_cln = list(rna = counts), design_matrix = design, group_levels = c("WT", "KO")),
        list(lipid_id_col = "GeneID", annotation_col = "GeneName"))
    expect_identical(object@args$figure_levels$group, c("KO", "WT"))
    with <- trxAssayInputs(object)
    without <- trxAssayInputs(withoutLevels(object))
    expect_identical(with[setdiff(names(with), "figure_levels")], without[setdiff(names(without), "figure_levels")])
})
