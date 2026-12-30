# The design's list of values is for figures only: an object with it and one without it (saved by an earlier version)
# give the same result tables, for every omic.

withoutLevels <- function(object) {
    object@args$figure_levels <- NULL
    object
}

contrasts <- data.frame(friendly_names = "KO_vs_WT", contrasts = "groupKO-groupWT",
    full_format = "KO_vs_WT=groupKO-groupWT", stringsAsFactors = FALSE)

tables <- function(result) if (isS4(result)) result@contrasts_results_table else
    lapply(result, function(one) one@contrasts_results_table)

test_that("lipid and metabolite differential results do not depend on the list", {
    for (object in list(module_ci_lipid_da_object("pos_neg"), module_ci_metab_da_object())) {
        stamped <- omicsStampFigureLevels(object)
        run <- function(x) suppressWarnings(suppressMessages(differentialAbundanceAnalysis(list(a = x),
            contrasts_tbl = contrasts, formula_string = "~ 0 + group", treat_lfc_cutoff = 0)))$a
        expect_identical(tables(run(stamped)), tables(run(withoutLevels(stamped))))
    }
})

test_that("protein differential results do not depend on the list", {
    set.seed(3L)
    runs <- paste0("s", 1:6)
    values <- matrix(stats::rnorm(40L * 6L, 20), 40L, dimnames = list(NULL, runs))
    object <- ProteinQuantitativeData(
        protein_quant_table = data.frame(Protein.Ids = paste0("P", 1:40), values, check.names = FALSE),
        protein_id_column = "Protein.Ids", protein_id_table = data.frame(Protein.Ids = paste0("P", 1:40)),
        design_matrix = data.frame(Run = runs, group = rep(c("WT", "KO"), each = 3L), replicates = rep(1:3, 2L)),
        sample_id = "Run", group_id = "group", technical_replicate_id = NA_character_, args = list())
    stamped <- omicsStampFigureLevels(object)
    run <- function(x) suppressWarnings(suppressMessages(differentialAbundanceAnalysis(x, contrasts_tbl = contrasts,
        formula_string = "~ 0 + group")))
    first <- run(stamped)
    second <- run(withoutLevels(stamped))
    for (slot in intersect(c("contrasts_results_table", "results_table_long", "num_sig_diff_table"), methods::slotNames(first))) {
        expect_identical(methods::slot(first, slot), methods::slot(second, slot))
    }
    if (!isS4(first)) expect_identical(first$results, second$results)
})

test_that("the transcriptomics test reads the same counts and design with and without the list", {
    set.seed(4L)
    design <- data.frame(Run = paste0("s", 1:6), group = rep(c("WT", "KO"), each = 3L), replicates = rep(1:3, 2L))
    counts <- data.frame(GeneID = paste0("g", 1:50), GeneName = paste0("n", 1:50),
        matrix(stats::rpois(300L, 200), 50L, dimnames = list(NULL, design$Run)), check.names = FALSE)
    object <- trxDesignObject(list(data_cln = list(rna = counts), design_matrix = design, group_levels = c("WT", "KO")),
        list(lipid_id_col = "GeneID", annotation_col = "GeneName"))
    expect_identical(object@args$figure_levels$group, c("WT", "KO"))
    with <- trxAssayInputs(object)
    without <- trxAssayInputs(withoutLevels(object))
    expect_identical(with[setdiff(names(with), "figure_levels")], without[setdiff(names(without), "figure_levels")])
})
