# UX audit G4-14: a volcano's title reads "A compared with B" from the names the user gave, on the page and in the saved
# files. Names the user gave a comparison, stored keys and file names are unchanged.

test_that("a comparison is named 'A compared with B' only where its expression says the direction", {
    expect_identical(daComparisonTitle("KO_vs_WT", "groupKO-groupWT"), "KO compared with WT")
    expect_identical(daComparisonTitle("groupKO-groupWT"), "KO compared with WT")
    expect_identical(daComparisonTitle("groupKO-groupWT = KO vs WT"), "KO compared with WT")
    expect_identical(daComparisonTitle("KO_vs_WT=groupKO-groupWT"), "KO compared with WT")
    # A dot in a group name is `_` in the listed name; the expression keeps it.
    expect_identical(daComparisonTitle("day_1_vs_WT", "groupday.1-groupWT"), "day.1 compared with WT")
    expect_identical(daComparisonTitle("(groupA+groupB)/2_vs_C", "(groupA+groupB)/2-groupC"),
        "(groupA+groupB)/2 compared with C")
    # The name alone says nothing about direction.
    expect_identical(daComparisonTitle("KO_vs_WT"), "KO_vs_WT")
    # A name the user gave, and an expression that is not two groups.
    expect_identical(daComparisonTitle("Treatment effect", "groupKO-groupWT"), "Treatment effect")
    expect_identical(daComparisonTitle("(groupA+groupB)/2-groupC"), "(groupA+groupB)/2-groupC")
    expect_identical(daComparisonTitle("A_vs_B", "(groupC+groupD)/2-groupE"), "A_vs_B")
    expect_identical(daComparisonTitle(NA_character_), NA_character_)
})

test_that("a table's expression is found by name, and a table that contradicts the name leaves it as it is", {
    contrasts <- data.frame(contrasts = "groupKO-groupWT", friendly_names = "WT_vs_KO", full_format = "WT_vs_KO=groupKO-groupWT")
    lipid <- data.frame(comparison = "groupKO-groupWT", friendly_name = "WT_vs_KO")
    protein <- data.frame(comparison = "WT_vs_KO", numerator = "KO", denominator = "WT")
    for (table in list(contrasts, lipid, protein, protein[c("numerator", "denominator")])) {
        expression <- daComparisonExpression(table, "WT_vs_KO")
        expect_identical(expression, "groupKO-groupWT")
        expect_identical(daComparisonTitle("WT_vs_KO", expression), "WT_vs_KO")
    }
    expect_identical(daComparisonLabeller(protein)(c("WT_vs_KO", "Other")), c("WT_vs_KO", "Other"))
    expect_identical(daComparisonExpression(data.frame(contrasts = "groupKO-groupWT"), "KO_vs_WT"), "groupKO-groupWT")
    expect_null(daComparisonExpression(data.frame(contrasts = "groupKO-groupWT"), "WT_vs_KO"))
    expect_null(daComparisonExpression(NULL, "KO_vs_WT"))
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
    protein <- data.frame(comparison = "KO_vs_WT", numerator = "KO", denominator = "WT", Protein.Ids = c("P1", "P2", "P3"), log2FC = c(2, -2, 0.1),
        raw_pvalue = c(0.001, 0.002, 0.5), fdr_qvalue = c(0.01, 0.02, 0.6), fdr_value_bh = c(0.01, 0.02, 0.6))
    plot <- suppressMessages(generateProtDAVolcanoStatic(list(da_proteins_long = protein), "KO_vs_WT", show_labels = FALSE))
    expect_identical(plot$labels$title, "Volcano Plot: KO compared with WT")
    genes <- data.frame(GeneID = c("g1", "g2", "g3"), DisplaySymbol = c("a", "b", "c"), logFC = c(2, -2, 0.1),
        PValue = c(0.001, 0.002, 0.5), FDR = c(0.01, 0.02, 0.6))
    expect_identical(trxVolcano(genes, "KO_vs_WT=groupKO-groupWT")$plot$labels$title, "Volcano Plot: KO compared with WT")
})

test_that("enrichment plot titles and comparison axes name the comparison", {
    contrasts <- data.frame(contrasts = "groupKO-groupWT", friendly_names = "KO_vs_WT")
    expect_identical(daComparisonLabeller(contrasts)(factor(c("KO_vs_WT", "Dose"))), c("KO compared with WT", "Dose"))
    terms <- list(result = data.frame(source = "GO:BP", p_value = 0.01, term_size = 10L, intersection_size = 3L,
        term_name = "a term", term_id = "GO:1"), meta = list(query_metadata = list(user_threshold = 0.05)))
    built <- buildEnrichmentGgplot(terms, "KO_vs_WT", "up", "groupKO-groupWT")
    expect_identical(built$labels$title, "Enrichment for KO compared with WT (up-regulated)")
})

test_that("G5-12: the RUV and normalisation figures say what is drawn, with numbers from their own data only", {
    cancor <- ggplot2::ggplot(data.frame(featureset = factor(rep(c("All", "Control"), each = 3L)), K = rep(1:3, 2L),
        cc = c(0.9, 0.95, 1, 0.1, 0.2, 0.3)))
    expect_match(omicsRuvCancorAlt(cancor),
        "At k = 1 the squared correlation is 0.90 for all features and 0.10 for the control features.", fixed = TRUE)
    expect_match(omicsRuvCancorAlt(cancor), "At k = 3 the squared correlation is 1.00", fixed = TRUE)
    # No data (a drawn grob, or nothing): what is drawn, and no number.
    expect_false(grepl("[0-9]", omicsRuvCancorAlt(NULL)))
    estimate <- list(k = 2L, components = data.frame(observed_share = c(0.4, 0.2)))
    expect_identical(omicsRuvFactorCountAlt(estimate), paste("Share of residual variance of each component, observed and",
        "in permuted data. Estimated number of factors: 2. The first component holds 40.0% of the residual variance."))
    expect_identical(omicsRuvFactorCountAlt(NULL), "")
    expect_identical(omicsNormPictureAlt("pca", "post_norm", "proteins"), "PCA after normalisation, proteins")
    expect_identical(omicsNormPictureAlt("rle", "tmm", "counts"),
        "Relative log expression (RLE) plot after TMM normalisation, counts")
    pca <- ggplot2::ggplot(data.frame(PC1 = 1:4, PC2 = 4:1)) + ggplot2::labs(x = "PC1 (60%)", y = "PC2 (20%)")
    expect_identical(omicsProtFinalQcAlt(list(mode = "pca_only", finalQcPlot = pca)),
        "PCA of 4 samples in the final data. PC1 (60%); PC2 (20%).")
    expect_identical(omicsProtFinalQcAlt(list(mode = "placeholder")),
        "Apply correlation filter to generate final QC plot")
})

# The title states a direction: the first-named group must be the one in which a positive fold change means higher.
# 8 features are higher in KO and 2 in WT, so a reversed title or sign shows as 2 against 8.
directionFit <- function() {
    group <- factor(rep(c("KO", "WT"), each = 4L), levels = c("KO", "WT"))
    design <- stats::model.matrix(~ 0 + group)
    colnames(design) <- paste0("group", levels(group))
    values <- matrix(10 + rep(c(-0.03, 0.01, 0.02, 0), 2L), 30L, 8L, byrow = TRUE)
    values <- values + outer(seq_len(30L) %% 5L, seq_len(8L) %% 3L) / 100
    values[1:8, 1:4] <- values[1:8, 1:4] + 4
    values[9:10, 5:8] <- values[9:10, 5:8] + 4
    contrasts <- c("groupKO-groupWT", "groupWT-groupKO")
    fit <- limma::lmFit(values, design)
    fit <- limma::eBayes(limma::contrasts.fit(fit, limma::makeContrasts(contrasts = contrasts, levels = design)))
    stats::setNames(lapply(seq_along(contrasts), function(i) limma::topTable(fit, coef = i, number = Inf, sort.by = "none")),
        contrasts)
}

test_that("in every volcano the first-named group is the one a positive fold change means higher in", {
    fits <- directionFit()
    expected <- list("groupKO-groupWT" = list(title = "KO compared with WT", up = 8L, down = 2L),
        "groupWT-groupKO" = list(title = "WT compared with KO", up = 2L, down = 8L))
    sides <- function(plot) {
        points <- vapply(plot$layers, function(layer) inherits(layer$geom, "GeomPoint"), logical(1)) # not the gene labels
        x <- unlist(lapply(ggplot2::ggplot_build(plot)$data[points], function(layer) layer[["x"]]))
        c(sum(x > 2), sum(x < -2))
    }
    for (contrast in names(expected)) {
        table <- fits[[contrast]]
        want <- expected[[contrast]]
        friendly <- omicsDesignFriendlyContrastName(contrast)
        entry <- paste0(friendly, "=", contrast)
        call <- ifelse(table$adj.P.Val < 0.05, ifelse(table$logFC > 0, "Up", "Down"), "NS")
        rows <- function(id) {
            out <- data.frame(comparison = contrast, friendly_name = friendly, assay = "A1", logFC = table$logFC,
                raw_pvalue = table$P.Value, fdr_value_bh = table$adj.P.Val, fdr_qvalue = table$adj.P.Val, significant = call)
            out[[paste0(id, "_id")]] <- paste0("F", seq_len(nrow(table)))
            out[[paste0(id, "_name")]] <- out[[paste0(id, "_id")]]
            out
        }
        protein <- data.frame(comparison = friendly, numerator = if (friendly == "KO_vs_WT") "KO" else "WT",
            denominator = if (friendly == "KO_vs_WT") "WT" else "KO", Protein.Ids = paste0("P", seq_len(nrow(table))),
            log2FC = table$logFC, raw_pvalue = table$P.Value, fdr_qvalue = table$adj.P.Val, fdr_value_bh = table$adj.P.Val)
        genes <- data.frame(GeneID = paste0("g", seq_len(nrow(table))), DisplaySymbol = paste0("s", seq_len(nrow(table))),
            logFC = table$logFC, PValue = table$P.Value, FDR = table$adj.P.Val)
        plots <- list(
            lipid = generateLipidDAVolcanoStatic(list(da_lipids_long = rows("lipid")), friendly, show_labels = FALSE),
            metab = generateMetabDAVolcanoStatic(list(da_metabolites_long = rows("metabolite")), friendly, show_labels = FALSE),
            prot = suppressMessages(generateProtDAVolcanoStatic(list(da_proteins_long = protein), friendly, show_labels = FALSE)),
            trx = trxVolcano(genes, entry)$plot)
        for (omic in names(plots)) {
            expect_identical(plots[[omic]]$labels$title, paste("Volcano Plot:", want$title), info = omic)
            expect_identical(sides(plots[[omic]]), c(want$up, want$down), info = omic)
        }
        # The significance bar counts the same two sides under the same name.
        bar <- trxSignificanceBar(genes, entry)
        expect_identical(bar$plot$labels$title, paste("Significance Summary:", want$title))
        counts <- stats::setNames(bar$data$n, as.character(bar$data$significance))
        expect_identical(unname(counts[c("Upregulated", "Downregulated")]), c(want$up, want$down))
    }
})

test_that("a table named WT_vs_KO for groupKO-groupWT is titled by its name in every omic, never as a direction", {
    rows <- function(id) {
        out <- volcanoRows(id)
        out$friendly_name <- "WT_vs_KO"
        out
    }
    lipid <- generateLipidDAVolcanoStatic(list(da_lipids_long = rows("lipid")), "WT_vs_KO", show_labels = FALSE)
    metab <- generateMetabDAVolcanoStatic(list(da_metabolites_long = rows("metabolite")), "WT_vs_KO", show_labels = FALSE)
    protein <- data.frame(comparison = "WT_vs_KO", numerator = "KO", denominator = "WT", Protein.Ids = c("P1", "P2", "P3"),
        log2FC = c(2, -2, 0.1), raw_pvalue = c(0.001, 0.002, 0.5), fdr_qvalue = c(0.01, 0.02, 0.6),
        fdr_value_bh = c(0.01, 0.02, 0.6))
    prot <- suppressMessages(generateProtDAVolcanoStatic(list(da_proteins_long = protein), "WT_vs_KO", show_labels = FALSE))
    genes <- data.frame(GeneID = c("g1", "g2"), DisplaySymbol = c("a", "b"), logFC = c(2, -2), PValue = c(0.001, 0.002),
        FDR = c(0.01, 0.02))
    trx <- trxVolcano(genes, "WT_vs_KO=groupKO-groupWT")$plot
    for (plot in list(lipid, metab, prot, trx)) expect_identical(plot$labels$title, "Volcano Plot: WT_vs_KO")
    # A name the user gave is shown as it is: the expression does not say what its words mean.
    for (name in c("Mutant_vs_Control", "Control_vs_Mutant", "wt_vs_ko")) {
        expect_identical(daComparisonTitle(name, "groupKO-groupWT"), name)
        expect_identical(daComparisonTitle(paste0(name, "=groupKO-groupWT")), name)
    }
})

test_that("the proteomics volcano of a saved DIA result is titled from the result's contrasts", {
    product <- data.frame(comparison = "KO_vs_WT", Protein.Ids = c("P1", "P2"), log2FC = c(2, -2),
        raw_pvalue = c(0.001, 0.002), fdr_qvalue = c(0.01, 0.02), fdr_value_bh = c(0.01, 0.02))
    testthat::local_mocked_bindings(isDIAResultManifest = function(x) TRUE,
        generateDIAReferenceVolcanoProduct = function(...) list(data = product))
    manifest <- list(contrasts = data.frame(contrasts = "groupKO-groupWT", friendly_names = "KO_vs_WT",
        full_format = "KO_vs_WT=groupKO-groupWT"), da_significance_method = "bh")
    plot <- suppressMessages(generateProtDAVolcanoStatic(manifest, "KO_vs_WT", show_labels = FALSE))
    expect_identical(plot$labels$title, "Volcano Plot: KO compared with WT")
})
