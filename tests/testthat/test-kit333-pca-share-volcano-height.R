# KIT-333 (VAL-820, owner decision 2026-12-09): the PCA axis share of variance is computed over the observed cells on
# both sides, and every volcano is drawn at -log10 of the raw p-value with the adjusted column keeping the colours, the
# call and the threshold line. Synthetic data only. Each test fails on the code before the change.

kit333Quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

# A samples-by-features matrix with one strong component and 25% of the cells missing (no row or column all missing).
kit333MissingMatrix <- function() {
    set.seed(3330001)
    scores <- stats::rnorm(12, sd = 3)
    loadings <- stats::rnorm(40)
    x <- outer(scores, loadings) + matrix(stats::rnorm(12 * 40, sd = 0.2), 12, 40)
    dimnames(x) <- list(paste0("S", 1:12), paste0("P", 1:40))
    x[sample(length(x), 120)] <- NA
    stopifnot(all(rowSums(!is.na(x)) > 0), all(colSums(!is.na(x)) > 0))
    x
}

# The share of the first component computed directly: the best rank-one fit over the observed cells (alternating least
# squares run to convergence, written independently of NIPALS), as the fall in the observed sum of squares.
kit333DirectShareOne <- function(x) {
    centred <- scale(x, center = TRUE, scale = FALSE)
    observed <- !is.na(centred)
    filled <- centred
    filled[!observed] <- 0
    w <- svd(filled)$v[, 1L]
    for (i in 1:2000) {
        t <- rowSums(filled * rep(w, each = nrow(filled))) / rowSums(observed * rep(w^2, each = nrow(filled)))
        w <- colSums(filled * t) / colSums(observed * t^2)
    }
    fit <- outer(t, w)
    1 - sum((centred - fit)[observed]^2) / sum(centred[observed]^2)
}

test_that("(KIT-333 T1a) with missing cells the stored share is over-stated and the plot share is computed directly", {
    skip_if_not_installed("mixOmics")
    x <- kit333MissingMatrix()
    pca <- pcaWithMissing(x, ncomp = 2)
    direct <- kit333DirectShareOne(x)
    # the stored proportion (the KIT-090 contract, unchanged) divides different sums: it passes 1 here, so the label
    # before this change was wrong (it was held at 100% by the cap of KIT-329)
    expect_gt(pca$prop_expl_var$X[["PC1"]], 1)
    expect_gt(pca$prop_expl_var$X[["PC1"]], direct + 0.1)
    shares <- pcaShareOfVariance(pca)
    expect_equal(shares[["PC1"]], direct, tolerance = 1e-6)
    expect_true(all(shares >= 0))
    expect_lte(sum(shares), 1)
    # the components and the stored proportions are untouched
    expect_identical(names(shares), c("PC1", "PC2"))
    expect_identical(pca$prop_expl_var$X, pcaWithMissing(x, ncomp = 2)$prop_expl_var$X)
})

test_that("(KIT-333 T1b) without missing cells the share is the stored proportion", {
    skip_if_not_installed("mixOmics")
    set.seed(3330002)
    x <- matrix(stats::rnorm(10 * 30), 10, 30, dimnames = list(paste0("S", 1:10), paste0("P", 1:30)))
    pca <- pcaWithMissing(x, ncomp = 3)
    expect_identical(pcaShareOfVariance(pca), pca$prop_expl_var$X)
})

test_that("(KIT-333 T1c) the PCA plot labels carry the share computed directly, on the plot helper and the pair plot", {
    skip_if_not_installed("mixOmics")
    x <- t(kit333MissingMatrix())
    design <- data.frame(Sample_ID = colnames(x), group = rep(c("A", "B"), 6), stringsAsFactors = FALSE)
    direct <- round(100 * kit333DirectShareOne(t(x)))
    plot <- kit333Quiet(plotPcaHelper(x, design, sample_id_column = "Sample_ID", grouping_variable = "group",
        title = "t", cv_percentile = 0))
    percent <- as.numeric(sub("^PC[12] \\(([0-9]+)%.*", "\\1", c(plot$labels$x, plot$labels$y)))
    expect_identical(percent[[1L]], direct)
    expect_true(all(percent <= 100))
})

kit333VolcanoLong <- function(extra = list()) {
    raw <- 10^-seq(12, 0.5, length.out = 20)
    adjusted <- pmax(stats::p.adjust(raw, "BH"), 1e-6) # the strongest ties, as an adjusted value does
    do.call(data.frame, c(list(comparison = "groupB-groupA", friendly_name = "groupB-groupA = B vs A",
        logFC = rep(c(1.5, -1.5), 10), raw_pvalue = raw, fdr_qvalue = adjusted,
        significant = ifelse(adjusted < 0.05, ifelse(rep(c(1.5, -1.5), 10) > 0, "Up", "Down"), "NS"),
        stringsAsFactors = FALSE), extra))
}

kit333LineHeight <- function(plot) {
    layer <- plot$layers[[which(vapply(plot$layers, function(l) inherits(l$geom, "GeomHline"), NA))[[1L]]]]
    layer$data$yintercept %||% layer$geom_params$yintercept
}

test_that("(KIT-333 T2a) the metabolomics and lipidomics static volcanoes are drawn at -log10 of the raw p-value", {
    for (omic in c("metab", "lipid")) {
        long <- kit333VolcanoLong(if (omic == "metab") list(metabolite_id = paste0("M", 1:20), metabolite_name = "",
            assay = "A1") else list(lipid_id = paste0("L", 1:20), lipid_name = "", assay = "A1"))
        plot <- if (omic == "metab") {
            generateMetabDAVolcanoStatic(list(da_metabolites_long = long), "groupB-groupA", "A1", 0.05, 1, FALSE)
        } else {
            generateLipidDAVolcanoStatic(list(da_lipids_long = long), "groupB-groupA", "A1", 0.05, 1, FALSE)
        }
        expect_equal(plot$data$neg_log10_q, -log10(long$raw_pvalue), info = omic)
        expect_gt(length(unique(round(plot$data$neg_log10_q, 8))), length(unique(round(-log10(long$fdr_qvalue), 8))))
        # the line stands at the largest raw p-value the adjusted column calls significant
        expect_equal(kit333LineHeight(plot), -log10(max(long$raw_pvalue[long$fdr_qvalue < 0.05])), info = omic)
        expect_identical(as.character(plot$data$significant), long$significant)
        expect_match(plot$labels$y, "p-value", info = omic)
    }
})

test_that("(KIT-333 T2b) the proteomics GUI static volcano and the transcriptomics volcano are drawn at the raw p-value", {
    long <- kit333VolcanoLong(list(Protein.Ids = paste0("P", 1:20)))
    names(long)[names(long) == "logFC"] <- "log2FC"
    plot <- generateProtDAVolcanoStatic(list(da_proteins_long = long), "groupB-groupA", 0.05, 1, FALSE)
    expect_equal(plot$data$neg_log10_q, -log10(long$raw_pvalue))
    expect_equal(kit333LineHeight(plot), -log10(max(long$raw_pvalue[long$fdr_qvalue < 0.05])))
    expect_identical(as.character(plot$data$significant_label), ifelse(long$fdr_qvalue < 0.05,
        ifelse(long$log2FC > 0, "Up", "Down"), "NS"))
    de <- data.frame(GeneID = paste0("G", 1:20), GeneName = paste0("N", 1:20), DisplaySymbol = paste0("N", 1:20),
        logFC = rep(c(1.5, -1.5), 10), PValue = long$raw_pvalue, FDR = long$fdr_qvalue, stringsAsFactors = FALSE)
    figure <- trxVolcano(de, "A_vs_B")
    expect_equal(figure$data$height, -log10(de$PValue))
    expect_equal(kit333LineHeight(figure$plot), -log10(max(de$PValue[de$FDR < 0.05])))
    expect_identical(as.character(figure$data$significance), ifelse(de$FDR < 0.05,
        ifelse(de$logFC > 0, "Upregulated", "Downregulated"), "Not Significant"))
})

test_that("(KIT-333 T2c) the interactive metabolomics and lipidomics volcanoes plot -log10 of the raw p-value", {
    skip_if_not_installed("limma")
    skip_if_not_installed("Glimma")
    set.seed(3330003)
    n <- 20L
    ids <- paste0("F", seq_len(n))
    design <- data.frame(Run = paste0("S", 1:4), group = c("A", "A", "B", "B"), stringsAsFactors = FALSE)
    mat <- matrix(stats::rnorm(4 * n), n, 4, dimnames = list(ids, design$Run))
    mm <- stats::model.matrix(~ 0 + group, data = design)
    fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(mat, mm), limma::makeContrasts(groupB - groupA, levels = mm)))
    for (omic in c("metab", "lipid")) {
        id_col <- if (omic == "lipid") "lipid_id" else "metabolite_id"
        name_col <- if (omic == "lipid") "lipid_name" else "metabolite_name"
        assay <- data.frame(ids, paste("Feature", seq_len(n)), mat, check.names = FALSE, stringsAsFactors = FALSE)
        names(assay)[1:2] <- c(id_col, name_col)
        long <- kit333VolcanoLong(stats::setNames(list(ids, paste("Feature", seq_len(n)), "Assay1"), c(id_col, name_col, "assay")))
        long$comparison <- "groupB - groupA"
        long$friendly_name <- "B_vs_A"
        if (omic == "lipid") {
            object <- methods::new("LipidomicsAssayData", lipid_data = list(Assay1 = assay), design_matrix = design,
                sample_id = "Run", group_id = "group", lipid_id_column = id_col, annotation_id_column = name_col)
            inputs <- list(theObject = object, da_lipids_long = long, contrasts_results = list(Assay1 = list(fit.eb = fit)))
            widget <- kit333Quiet(generateLipidDAVolcanoPlotGlimma(inputs, "B_vs_A", "Assay1"))
        } else {
            object <- methods::new("MetaboliteAssayData", metabolite_data = list(Assay1 = assay), design_matrix = design,
                sample_id = "Run", group_id = "group", metabolite_id_column = id_col, annotation_id_column = name_col)
            inputs <- list(theObject = object, da_metabolites_long = long, contrasts_results = list(Assay1 = list(fit.eb = fit)))
            widget <- kit333Quiet(generateMetabDAVolcanoPlotGlimma(inputs, "B_vs_A", "Assay1"))
        }
        expect_s3_class(widget, "glimmaXY")
        expect_equal(sort(widget$x$data$table[["-log10 p-value"]]), sort(signif(-log10(long$raw_pvalue), 4)), info = omic)
    }
})

test_that("(KIT-333 T2d) after KIT-325 the line follows the column that decided (Benjamini-Hochberg), not fdr_qvalue", {
    long <- kit333VolcanoLong()
    bh <- stats::p.adjust(long$raw_pvalue, "BH")
    long$fdr_qvalue <- 0.5 * bh                      # Storey's column calls one more feature than BH does
    long$fdr_value_bh <- bh
    long$fdr_value_bh_adjustment <- bh
    long$significant <- ifelse(bh < 0.05, ifelse(long$logFC > 0, "Up", "Down"), "NS")
    expect_gt(sum(long$fdr_qvalue < 0.05), sum(bh < 0.05))
    line <- -log10(max(long$raw_pvalue[bh < 0.05]))
    checkLine <- function(plot, heights, info) {
        expect_equal(kit333LineHeight(plot), line, info = info)
        expect_true(all(heights[bh < 0.05] >= line - 1e-12), info = info)
        expect_true(all(heights[bh >= 0.05] < line), info = info)     # no grey point above the line
    }
    metab <- generateMetabDAVolcanoStatic(list(da_metabolites_long = cbind(long, metabolite_id = paste0("M", 1:20),
        metabolite_name = "", assay = "A1"), da_significance_method = "bh"), "groupB-groupA", "A1", 0.05, 1, FALSE)
    checkLine(metab, metab$data$neg_log10_q, "metab")
    lipid <- generateLipidDAVolcanoStatic(list(da_lipids_long = cbind(long, lipid_id = paste0("L", 1:20),
        lipid_name = "", assay = "A1"), da_significance_method = "bh"), "groupB-groupA", "A1", 0.05, 1, FALSE)
    checkLine(lipid, lipid$data$neg_log10_q, "lipid")
    prot_long <- cbind(long, Protein.Ids = paste0("P", 1:20))
    names(prot_long)[names(prot_long) == "logFC"] <- "log2FC"
    prot <- generateProtDAVolcanoStatic(list(da_proteins_long = prot_long, da_significance_method = "bh"),
        "groupB-groupA", 0.05, 1, FALSE)
    checkLine(prot, prot$data$neg_log10_q, "prot")
})

test_that("(KIT-333 T1d) the pair plot carries the share computed directly", {
    skip_if_not_installed("mixOmics")
    skip_if_not_installed("GGally")
    x <- t(kit333MissingMatrix())
    design <- data.frame(Sample_ID = colnames(x), group = rep(c("A", "B"), 6), stringsAsFactors = FALSE)
    plot <- kit333Quiet(plotPcaGgpairs(x, design, grouping_variable = "group", sample_id_column = "Sample_ID", ncomp = 2))
    expect_true(sprintf("PC1 (%d%%)", round(100 * kit333DirectShareOne(t(x)))) %in% names(plot$data))
})

test_that("(KIT-333 T2e) the combined metabolomics view draws one line per assay panel from that panel's rows", {
    long <- rbind(kit333VolcanoLong(list(metabolite_id = paste0("M", 1:20), metabolite_name = "", assay = "A1")),
        kit333VolcanoLong(list(metabolite_id = paste0("N", 1:20), metabolite_name = "", assay = "A2")))
    long$raw_pvalue[21:40] <- long$raw_pvalue[21:40] * 1e3         # the second panel has fewer significant features
    long$fdr_qvalue[21:40] <- pmin(1, stats::p.adjust(long$raw_pvalue[21:40], "BH"))
    lines <- volcanoThresholdLines(long, 0.05)
    expect_identical(lines$assay, c("A1", "A2"))
    expect_equal(lines$yintercept, c(-log10(max(long$raw_pvalue[1:20][long$fdr_qvalue[1:20] < 0.05])),
        -log10(max(long$raw_pvalue[21:40][long$fdr_qvalue[21:40] < 0.05]))))
    expect_false(lines$yintercept[[1L]] == lines$yintercept[[2L]])
})
