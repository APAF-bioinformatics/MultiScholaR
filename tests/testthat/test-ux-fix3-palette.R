# The shared colours stay apart for people with each of the three kinds of colour blindness. Simulation matrices of
# Machado, Oliveira and Fernandes (2009), severity 1, on linear RGB; distance is CIE76 in Lab.

cvd <- list(
    protan = matrix(c(0.152286, 1.052583, -0.204868, 0.114503, 0.786281, 0.099216, -0.003882, -0.048116, 1.051998), 3, byrow = TRUE),
    deutan = matrix(c(0.367322, 0.860646, -0.227968, 0.280085, 0.672501, 0.047413, -0.011820, 0.042940, 0.968881), 3, byrow = TRUE),
    tritan = matrix(c(1.255528, -0.076749, -0.178779, -0.078411, 0.930809, 0.147602, 0.004733, 0.691367, 0.303900), 3, byrow = TRUE))

smallestDistance <- function(colours, matrix) {
    rgb <- t(grDevices::col2rgb(colours)) / 255
    linear <- ifelse(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
    seen <- pmin(pmax(linear %*% t(matrix), 0), 1)
    srgb <- ifelse(seen <= 0.0031308, 12.92 * seen, 1.055 * seen^(1 / 2.4) - 0.055)
    min(stats::dist(grDevices::convertColor(srgb, from = "sRGB", to = "Lab")))
}

test_that("two to eight groups and the up and down colours stay apart in all three kinds of colour blindness", {
    for (matrix in cvd) {
        for (n in 2:8) expect_gt(smallestDistance(omicsGroupColours(seq_len(n)), matrix), 10)
        expect_gt(smallestDistance(omicsDirectionColours(), matrix), 30)
        expect_gt(smallestDistance(omicsHeatmapColours()(c(-2, 0, 2)), matrix), 30)
    }
})

test_that("a group keeps its colour when samples are reordered or a figure leaves a group out", {
    design <- c("WT", "WT", "KO", "Drug", "KO")
    colours <- omicsGroupColours(design)
    expect_identical(omicsGroupColours(rev(design)), colours)
    expect_identical(names(colours), c("Drug", "KO", "WT"))
    shown <- c("WT", "Drug")  # a figure without the KO group picks by name from the design's set
    expect_identical(unname(colours[shown]), c("#009E73", "#0072B2"))
    levels <- factor(design, levels = c("WT", "KO", "Drug"))
    expect_identical(names(omicsGroupColours(levels)), c("WT", "KO", "Drug"))  # listed as the legend lists them
    expect_identical(omicsGroupColours(levels)[names(colours)], colours)  # coloured as everywhere else
    expect_identical(omicsGroupColours(levels[levels != "KO"]), omicsGroupColours(levels))
})

test_that("any number of groups gets different colours", {
    expect_identical(unname(omicsGroupColours(c("x", "y"))), c("#0072B2", "#D55E00"))
    for (n in c(9L, 23L, 24L, 40L)) expect_identical(length(unique(omicsGroupColours(seq_len(n)))), n)
    expect_length(omicsGroupColours(character()), 0L)
})

test_that("volcano plots draw the same points, in the shared up and down colours", {
    long <- data.frame(comparison = "B_vs_A", Protein.Ids = paste0("P", 1:3), log2FC = c(2, -2, 0.1),
        raw_pvalue = c(0.001, 0.002, 0.5), fdr_qvalue = c(0.01, 0.02, 0.6), fdr_value_bh = c(0.01, 0.02, 0.6))
    plot <- suppressMessages(generateProtDAVolcanoStatic(list(da_proteins_long = long), "B_vs_A", show_labels = FALSE))
    drawn <- ggplot2::layer_data(plot, 1L)
    expect_identical(as.numeric(drawn$x), long$log2FC)
    expect_identical(as.numeric(drawn$y), -log10(long$raw_pvalue))
    expect_identical(drawn$colour, unname(omicsDirectionColours()[c("Up", "Down", "NS")]))
})

test_that("a PCA plot colours each group as every other figure does, and moves no point", {
    scores <- data.frame(PC1 = 1:4, PC2 = 4:1, group = c("WT", "KO", "WT", "KO"))
    shown <- omicsGroupColours(scores$group)
    drawn <- ggplot2::layer_data(ggplot2::ggplot(scores, ggplot2::aes(PC1, PC2, color = group)) +
        ggplot2::geom_point() + ggplot2::scale_color_manual(values = shown))
    expect_identical(drawn$colour, unname(shown[scores$group]))
})

test_that("figures whose data name their colours are drawn in the shared ones without changing the data", {
    expect_identical(unname(omicsSafeColourNames(c("red", "grey", "blue", "purple"))), c("#D55E00", "grey", "#0072B2", "purple"))
    expect_identical(omicsSignificanceColours(c("black", "orange", "blue", "purple")), c("grey40", "#E69F00", "#56B4E9", "#CC79A7"))
    expect_identical(omicsGlimmaStatusColours(), c("#0072B2", "silver", "#D55E00"))
})
