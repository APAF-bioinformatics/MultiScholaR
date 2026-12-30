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

test_that("RNA groups declared out of alphabetical order keep one colour in every RNA figure, also with one removed", {
    set.seed(5L)
    runs <- paste0("r", 1:9)
    declared <- c("WT", "KO", "Drug")
    rna <- data.frame(Run = runs, group = rep(declared, each = 3L), replicates = rep(1:3, 3L))
    counts <- data.frame(GeneID = paste0("g", 1:50), GeneName = paste0("n", 1:50),
        matrix(stats::rpois(450L, 200), 50L, dimnames = list(NULL, runs)), check.names = FALSE)
    object <- trxDesignObject(list(data_cln = list(rna = counts), design_matrix = rna, group_levels = declared),
        list(lipid_id_col = "GeneID", annotation_col = "GeneName"))
    # as every other figure of the analysis: by name, in the same order on every computer
    expected <- c(Drug = "#0072B2", KO = "#D55E00", WT = "#009E73")
    for (removed in c("", declared)) {
        current <- object
        kept <- setdiff(declared, removed)
        gone <- rna$Run[rna$group == removed]
        current@count_data[[1L]] <- current@count_data[[1L]][, setdiff(names(current@count_data[[1L]]), gone)]
        current@design_matrix <- droplevels(current@design_matrix[!current@design_matrix$Run %in% gone, ])
        current@args$group_levels <- kept
        stats <- trxQcStageStats(current)
        d4 <- list(scores = matrix(seq_len(2L * length(kept)), length(kept)), group = kept, labels = list())
        plots <- list(list(trxPcaPlot(stats$pca, "p"), "colour"), list(trxRlePlot(stats$rle, "r"), "fill"),
            list(trxDensityPlot(stats$density, "d"), "colour"),
            list(plotRuvDiagD4(d4, list(diag_axis_pattern = "Pattern %s", diag_axis_group = "Group"),
                group_levels = current@args$figure_levels$group), "colour"))
        for (case in plots) {
            scale <- ggplot2::ggplot_build(case[[1L]])$plot$scales$get_scales(case[[2L]])
            expect_identical(unname(scale$map(kept)), unname(expected[kept]))
        }
        # with every group there, the RNA legends keep the declared order (without one, which only this hand-built object
        # can be: the RNA steps refuse an empty declared group)
        if (removed == "") {
            expect_identical(ggplot2::ggplot_build(plots[[1L]][[1L]])$plot$scales$get_scales("colour")$get_limits(), kept)
        }
    }
})

test_that("the colours do not depend on the computer's language", {
    design <- c("control", "WT", "KO")
    expected <- c(KO = "#0072B2", WT = "#D55E00", control = "#009E73")
    for (collation in c("C", "en_US.UTF-8")) {
        withr::with_collate(collation, {
            expect_identical(omicsGroupColours(design)[names(expected)], expected)
            expect_identical(omicsGroupColours(factor(design, levels = design))[names(expected)], expected)
        })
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

test_that("a column that still holds every value is left as it is, so figures are what they were", {
    object <- lipidObject()
    expect_identical(omicsFigureDesign(object), object@design_matrix)
    expect_true(is.factor(omicsFigureDesign(withoutB(object, "lipid_data"))$group))
    old <- object
    old@args$figure_levels <- NULL # an object saved by an earlier version
    expect_identical(omicsFigureDesign(withoutB(old, "lipid_data")), withoutB(old, "lipid_data")@design_matrix)
})

test_that("saving a design again replaces the list, and a legend names only the groups shown", {
    object <- lipidObject()
    object@design_matrix <- object@design_matrix[object@design_matrix$group != "B", ]
    object@design_matrix$group[object@design_matrix$group == "C"] <- "D"
    expect_identical(omicsStampFigureLevels(object)@args$figure_levels$group, c("A", "D"))
    current <- withoutB(lipidObject(), "lipid_data")
    pca <- suppressWarnings(plotPca(current, grouping_variable = "group"))[[1L]]
    built <- ggplot2::ggplot_build(pca)
    expect_identical(built$plot$scales$get_scales("colour")$get_breaks()[!is.na(
        built$plot$scales$get_scales("colour")$get_breaks())], c("A", "C"))
})

test_that("the list of values is no analysis setting: the study parameters do not print it", {
    args <- omicsAnalysisArgs(lipidObject()@args)
    expect_false("figure_levels" %in% names(args))
    source_dir <- withr::local_tempdir()
    shown <- utils::capture.output(written <- createWorkflowArgsFromConfig("test", source_dir_path = source_dir,
        final_s4_object = lipidObject(), omic_type = "lipidomics"))
    files <- list.files(source_dir, recursive = TRUE, full.names = TRUE)
    expect_gt(length(files), 0L)
    expect_false(any(grepl("figure_levels", c(shown, unlist(lapply(files, readLines))), fixed = TRUE)))
})

test_that("the correlation filters and a saved session keep the list", {
    object <- lipidObject()
    values <- matrix(stats::rnorm(20L * 9L, 10), 20L, dimnames = list(NULL, design$Run))
    protein <- omicsStampFigureLevels(ProteinQuantitativeData(
        protein_quant_table = data.frame(Protein.Ids = paste0("P", 1:20), values, check.names = FALSE),
        protein_id_column = "Protein.Ids", protein_id_table = data.frame(Protein.Ids = paste0("P", 1:20)),
        design_matrix = design, sample_id = "Run", group_id = "group", technical_replicate_id = "tech_rep_group",
        args = list()))
    # every pair of group B correlates badly, so the filter takes the whole group out
    pairs <- do.call(rbind, lapply(groups, function(g) {
        runs <- design$Run[design$group == g]
        data.frame(Run.x = runs[c(1L, 1L, 2L)], Run.y = runs[c(2L, 3L, 3L)],
            pearson_correlation = if (g == "B") 0.1 else 0.99)
    }))
    filtered <- filterSamplesByProteinCorrelationThreshold(protein, pearson_correlation_per_pair = pairs,
        min_pearson_correlation_threshold = 0.5)
    expect_false("B" %in% filtered@design_matrix$group)
    path <- withr::local_tempfile(fileext = ".rds")
    saveRDS(filtered, path)
    pca <- suppressWarnings(plotPca(readRDS(path), grouping_variable = "group", label_column = "", title = ""))
    drawn <- drawnColours(pca, pca$data$group)
    expect_identical(unname(drawn), unname(full[names(drawn)]))
})
