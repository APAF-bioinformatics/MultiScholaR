# A group keeps one colour in every figure by group, also when another group has no samples left, and every such
# figure uses the shared colours (audit items A1 and A2 of the 29 December 2026 approval).

groups <- c("A", "B", "C")
full <- c(A = "#0072B2", B = "#D55E00", C = "#009E73")

design <- data.frame(Run = paste0("s", 1:9), group = rep(groups, each = 3L), replicates = rep(1:3, 3L),
    batch = rep(c("x", "y", "z"), 3L), stringsAsFactors = FALSE)
design$tech_rep_group <- paste(design$group, design$replicates, sep = "_")

# The colour or fill each group is drawn in, read from the built figure.
drawnColours <- function(plot, groupOfRow, aesthetic = "colour") {
    built <- ggplot2::ggplot_build(plot)$data[[1L]]
    stats::setNames(built[[aesthetic]], as.character(groupOfRow))
}

lipidObject <- function() {
    set.seed(1L)
    values <- matrix(2^stats::rnorm(30L * 9L, 10, 1), 30L, dimnames = list(NULL, design$Run))
    table <- data.frame(Lipid = sprintf("L%02d", 1:30), values, check.names = FALSE)
    lipidDesignObject(list(data_cln = list(positive = table), design_matrix = design, config_list = list()),
        list(lipid_id_col = "Lipid", annotation_col = "Lipid", is_pattern = NA_character_))
}

# Every sample of group B taken out, as a sample removal leaves the object.
withoutB <- function(object, slot) {
    gone <- design$Run[design$group == "B"]
    methods::slot(object, slot) <- lapply(methods::slot(object, slot), \(table) table[, setdiff(names(table), gone), drop = FALSE])
    object@design_matrix <- object@design_matrix[!object@design_matrix$Run %in% gone, , drop = FALSE]
    object
}

test_that("a lipid PCA and RLE keep each group's colour when another group loses all its samples", {
    object <- lipidObject()
    for (current in list(object, withoutB(object, "lipid_data"))) {
        pca <- suppressWarnings(plotPca(current, grouping_variable = "group"))[[1L]]
        drawn <- drawnColours(pca, pca$data$group)
        expect_identical(unname(drawn), unname(full[names(drawn)]))
        rle <- suppressWarnings(plotRle(current, grouping_variable = "group"))[[1L]]
        drawn <- drawnColours(rle, rle$data$rowinfo, "fill")
        expect_identical(unname(drawn), unname(full[names(drawn)]))
        # a text column other than the groups: its own full list
        pca <- suppressWarnings(plotPca(current, grouping_variable = "batch"))[[1L]]
        drawn <- drawnColours(pca, pca$data$batch)
        expect_identical(unname(drawn), unname(c(x = "#0072B2", y = "#D55E00", z = "#009E73")[names(drawn)]))
    }
})

test_that("the colours are the same after the session saves and loads the object", {
    path <- withr::local_tempfile(fileext = ".rds")
    saveRDS(withoutB(lipidObject(), "lipid_data"), path)
    pca <- suppressWarnings(plotPca(readRDS(path), grouping_variable = "group"))[[1L]]
    expect_identical(unname(drawnColours(pca, pca$data$group)), unname(full[as.character(pca$data$group)]))
})

test_that("the transcriptomics figures use the shared colours, also with a group removed", {
    set.seed(2L)
    counts <- data.frame(GeneID = paste0("g", 1:50), GeneName = paste0("n", 1:50),
        matrix(stats::rpois(450L, 200), 50L, dimnames = list(NULL, design$Run)), check.names = FALSE)
    object <- trxDesignObject(list(data_cln = list(rna = counts), design_matrix = design, group_levels = groups),
        list(lipid_id_col = "GeneID", annotation_col = "GeneName"))
    gone <- design$Run[design$group == "B"]
    object@count_data[[1L]] <- object@count_data[[1L]][, setdiff(names(object@count_data[[1L]]), gone)]
    object@design_matrix <- droplevels(object@design_matrix[!object@design_matrix$Run %in% gone, ])
    object@args$group_levels <- c("A", "C")
    stats <- trxQcStageStats(object)
    for (case in list(list(trxPcaPlot(stats$pca, "p"), stats$pca$pca_scores$group, "colour"),
        list(trxRlePlot(stats$rle, "r"), stats$rle$rle_matrix$group, "fill"),
        list(trxDensityPlot(stats$density, "d"), stats$density$group, "colour"))) {
        built <- ggplot2::ggplot_build(case[[1L]])
        expect_setequal(unique(built$data[[1L]][[case[[3L]]]]), unname(full[c("A", "C")]))
    }
})

test_that("the integration figures use the shared colours", {
    results <- list(factor_values = data.frame(group = c("B", "A", "C", NA), Factor1 = c(1, 2, 3, 4),
        Factor2 = c(4, 3, 1, 2), views_missing = ""), shown = c("Factor1", "Factor2"))
    plot <- integrationPlotFactorPairs(results)
    built <- ggplot2::ggplot_build(plot)$data[[1L]]
    expect_setequal(unique(built$colour), c(unname(full), "grey60"))
})

test_that("saved QC figures and the diagnostics' D4 use the design's colours", {
    rle <- data.frame(rle.x.factor = c("s1", "s7"), min = -2, lower = -1, middle = 0, upper = 1, max = 2,
        rowinfo = factor(c("A", "C"), levels = groups))
    plot <- rebuildWorkflowDiaQcPlot(list(data = rle, plot_type = "rle", render_metadata = list(),
        scientific_parameters = list(rle_yaxis_limit = c(-6, 6))))
    expect_identical(ggplot2::ggplot_build(plot)$data[[1L]]$fill, unname(full[c("A", "C")]))
    d4 <- list(scores = matrix(1:4, 2L), group = c("A", "C"), labels = list())
    plot <- plotRuvDiagD4(d4, list(diag_axis_pattern = "Pattern %s", diag_axis_group = "Group"), group_levels = groups)
    expect_identical(ggplot2::ggplot_build(plot)$data[[1L]]$colour, unname(full[c("A", "C")]))
})
