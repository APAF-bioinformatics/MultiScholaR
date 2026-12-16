# KIT-436 stage B: pairing, calls, the 3 by 3 classification, the summary statistics, the colour limit, the within-cell order and
# the refusals of the co-/anti-regulation view, as plain functions on the layers' DA tables. Synthetic fixture:
# helper-kit436-coregulation.R. Every block opens with an `exists()` expectation on the new function it calls.

k436Result <- function(...) integrationCoregulation(k436CoregulationLayers(), ...)

k436ClassOf <- function(pairing, layer, ids) {
    key <- paste(pairing$features$layer, pairing$features$feature_id)
    pairing$features$class[match(paste(layer, ids), key)]
}

test_that("KIT-436 B (criterion 9): every class and level of the pairing, on the shared fixture, whatever the row order", {
    expect_true(exists("integrationCoregulationPairing", mode = "function"))
    layers <- k436CoregulationLayers()
    pairing <- integrationCoregulationPairing(layers$rna$features, layers$protein$features, "SymbolX")
    expected_protein <- c(
        stats::setNames(rep("paired", 34L), k436ProteinId(1:34)),
        stats::setNames(rep("several_genes", 4L), c("QA1;QA2", "QB1", "QC1;QC2", "QG1;QG2")),
        QE1 = "name_ambiguous",
        stats::setNames(rep("several_protein_groups", 5L), c("QF1", "QF2", "QF3", "QF4", "QG3")),
        QH1 = "rna_name_not_unique", QI1 = "no_key", QI2 = "protein_only_measured")
    expected_rna <- c(
        stats::setNames(rep("paired", 34L), k436RnaId(1:34)),
        stats::setNames(rep("several_genes", 6L), c("rnaSGA", "rnaSGB", "rnaRX1", "rnaRX2", "rnaAMB", "rnaSGD")),
        stats::setNames(rep("name_ambiguous", 2L), c("rnaALTA", "rnaALTB")),
        stats::setNames(rep("several_protein_groups", 3L), c("rnaSH1", "rnaSH2", "rnaSGC")),
        stats::setNames(rep("rna_name_not_unique", 2L), c("rnaDUP1", "rnaDUP2")),
        stats::setNames(rep("rna_only_measured", 2L), c("rnaLONE", "rnaOTHERG")))
    expect_identical(k436ClassOf(pairing, "protein", names(expected_protein)), unname(expected_protein))
    expect_identical(k436ClassOf(pairing, "rna", names(expected_rna)), unname(expected_rna))
    # every feature has exactly one class: the lists are complete
    expect_identical(sort(names(expected_protein)), sort(layers$protein$features$feature_id))
    expect_identical(sort(names(expected_rna)), sort(layers$rna$features$feature_id))
    # the key level of every pair: the reference accession, the identifier, the primary name, the other names
    pairs <- pairing$pairs
    level_of <- function(i) pairs$level[match(k436ProteinId(i), pairs$protein_id)]
    expect_identical(level_of(1:2), rep("reference", 2L))
    expect_identical(level_of(3:4), rep("identifier", 2L))
    expect_identical(level_of(5:30), rep("gene_name", 26L))
    expect_identical(level_of(31:32), rep("other_name", 2L))
    expect_identical(level_of(33:34), rep("gene_name", 2L))
    expect_identical(pairs$rna_id[match(k436ProteinId(1:34), pairs$protein_id)], k436RnaId(1:34))
    # a gene that two groups reach is not paired; the class of each feature of the cases of the criterion
    expect_false(any(c("QF1", "QF2", "QF3", "QF4", "QG3", "QA1;QA2", "QC1;QC2") %in% pairs$protein_id))
    # the synonym of the one-gene protein is never tried: OTHERG stays a gene of RNA only
    expect_identical(pairs$rna_id[pairs$protein_id == "QD1"], "rnaSYNP1")
    # no pair id repeated, the order is the gene key's
    expect_false(anyDuplicated(pairs$pair_id) > 0L)
    expect_identical(pairs$pair_id, sprintf("pair_%04d", seq_len(nrow(pairs))))
    # the RNA name column is read from the manifest, not called GeneName: a table without it falls back to display_name
    expect_false("GeneName" %in% names(layers$rna$features))
    # shuffled rows give the same classes and pairs
    shuffled <- k436CoregulationLayers(shuffle = TRUE)
    again <- integrationCoregulationPairing(shuffled$rna$features, shuffled$protein$features, "SymbolX")
    keep <- c("layer", "feature_id", "class", "level", "pair_id")
    sorted <- function(x) {
        x <- x[order(x$layer, x$feature_id, method = "radix"), keep]
        rownames(x) <- NULL
        x
    }
    expect_identical(sorted(again$features), sorted(pairing$features))
    expect_identical(again$pairs, pairing$pairs)
})

test_that("KIT-436 B (criteria 10, 11): no feature in two pairs and the class counts add up, on generated many-to-many names", {
    expect_true(exists("integrationCoregulationPairing", mode = "function"))
    for (seed in 1:20) {
        withr::with_seed(seed, {
            pool <- c(sample(LETTERS, 12L), "dup", "Dup")
            rna <- data.frame(feature_id = paste0("r", 1:40), display_name = sample(pool, 40L, replace = TRUE), stringsAsFactors = FALSE)
            groups <- vapply(1:40, function(i) paste(sample(pool, sample(1:3, 1L)), collapse = ";"), "")
            protein <- data.frame(feature_id = vapply(1:40, function(i) paste(paste0("Q", i, c("a", "b")[seq_len(sample(1:2, 1L))]),
                collapse = ";"), ""), display_name = "x", gene_names = sub(";.*$", "", groups), group_gene_names = groups, stringsAsFactors = FALSE)
        })
        # the names of a group's members need one per member: pad with the first
        members <- lengths(strsplit(protein$feature_id, ";", fixed = TRUE))
        protein$group_gene_names <- vapply(seq_len(40L), function(i) paste(rep_len(strsplit(protein$group_gene_names[[i]], ";")[[1L]],
            members[[i]]), collapse = ";"), "")
        pairing <- integrationCoregulationPairing(rna, protein)
        expect_false(anyDuplicated(pairing$pairs$rna_id) > 0L, info = seed)
        expect_false(anyDuplicated(pairing$pairs$protein_id) > 0L, info = seed)
        by_layer <- split(pairing$features$class, pairing$features$layer)
        expect_identical(length(by_layer$rna), nrow(rna), info = seed)
        expect_identical(length(by_layer$protein), nrow(protein), info = seed)
        expect_true(all(unlist(by_layer) %in% c("paired", "several_genes", "name_ambiguous", "several_protein_groups",
            "rna_name_not_unique", "no_key", "protein_only_measured", "rna_only_measured")), info = seed)
        # a feature of a pair is class paired, and every paired feature is in exactly one pair
        expect_identical(sort(pairing$features$feature_id[pairing$features$class == "paired" & pairing$features$layer == "rna"]),
            sort(pairing$pairs$rna_id), info = seed)
        expect_identical(sort(pairing$features$feature_id[pairing$features$class == "paired" & pairing$features$layer == "protein"]),
            sort(pairing$pairs$protein_id), info = seed)
    }
})

test_that("KIT-436 B (criterion 11): the accounting identity per layer on the fixture", {
    expect_true(exists("integrationCoregulation", mode = "function"))
    layers <- k436CoregulationLayers()
    result <- integrationCoregulation(layers)
    classes <- result$counts$classes
    for (layer in c("rna", "protein")) {
        expect_identical(sum(classes$n[classes$layer == layer]), nrow(layers[[layer]]$features), info = layer)
    }
    expect_identical(classes$n[classes$layer == "protein" & classes$class == "paired"], 34L)
    expect_identical(classes$n[classes$layer == "rna" & classes$class == "rna_only_measured"], 2L)
    expect_identical(classes$n[classes$layer == "protein" & classes$class == "protein_only_measured"], 1L)
    # the features table holds every feature once
    expect_identical(nrow(result$features), nrow(layers$rna$features) + nrow(layers$protein$features))
})

test_that("KIT-436 B (criterion 12): comparison matching; a reversed comparison is refused, not flipped", {
    expect_true(exists("integrationCoregulationComparisons", mode = "function"))
    layers <- k436CoregulationLayers()
    found <- integrationCoregulationComparisons(layers)
    expect_identical(nrow(found), 1L)
    expect_identical(found$name, "B_vs_A")
    # the same groups the other way round: refused, naming both
    reversed <- layers
    reversed$protein$block$comparisons[[1L]]$weights <- list(A = 1, B = -1)
    reversed$protein$block$comparisons[[1L]]$name <- "A_vs_B"
    expect_identical(nrow(integrationCoregulationComparisons(reversed)), 0L)
    error <- expect_error(integrationCoregulation(reversed), class = "integration_coregulation_no_comparison")
    expect_match(conditionMessage(error), "the other way round", fixed = TRUE)
    expect_match(conditionMessage(error), "B_vs_A", fixed = TRUE)
    expect_match(conditionMessage(error), "A_vs_B", fixed = TRUE)
    expect_s3_class(error, "integration_refused")
    # different groups: both omics' comparisons listed
    other <- layers
    other$protein$block$comparisons[[1L]]$weights <- list(A = -1, C = 1)
    other$protein$block$comparisons[[1L]]$name <- "C_vs_A"
    error <- expect_error(integrationCoregulation(other), class = "integration_coregulation_no_comparison")
    expect_match(conditionMessage(error), "RNA: B_vs_A. Protein: C_vs_A", fixed = TRUE)
    expect_false(grepl("other way round", conditionMessage(error), fixed = TRUE))
    # a three-group contrast with equal coefficients matches
    three <- layers
    for (key in c("rna", "protein")) three[[key]]$block$comparisons[[1L]]$weights <- list(A = -0.5, B = -0.5, C = 1)
    expect_identical(nrow(integrationCoregulationComparisons(three)), 1L)
    # a comparison named by the caller
    expect_identical(integrationCoregulation(layers, comparison = "B_vs_A")$settings$comparison$name, "B_vs_A")
    expect_error(integrationCoregulation(layers, comparison = "nothing"), class = "integration_coregulation_no_comparison")
})

test_that("KIT-436 B (criterion 13): the call is a strict adjusted p-value below alpha; a missing one is not tested; the notices", {
    expect_true(exists("integrationCoregulation", mode = "function"))
    layers <- k436CoregulationLayers()
    base <- integrationCoregulation(layers)
    expect_equal(base$settings$alpha, 0.05)
    expect_identical(base$settings$alpha_source, "default")
    # strict: an adjusted p-value equal to alpha is not called (gene 20: protein higher, RNA no evidence)
    edge <- layers
    edge$protein$da$p_adjusted_bh[edge$protein$da$feature_id == k436ProteinId(20L)] <- 0.05
    result <- integrationCoregulation(edge)
    row <- result$pairs[result$pairs$protein_id == k436ProteinId(20L), ]
    expect_false(row$protein_called)
    expect_identical(row$cell, "rna_none_protein_none")
    expect_identical(unname(result$counts$cells[["rna_none_protein_up"]]), unname(base$counts$cells[["rna_none_protein_up"]]) - 1L)
    # a missing adjusted p-value (gene 34): not tested in that layer, not a tested pair, not in any cell or statistic
    gene34 <- base$pairs[base$pairs$protein_id == k436ProteinId(34L), ]
    expect_false(gene34$protein_tested)
    expect_true(gene34$rna_tested)
    expect_false(gene34$tested)
    expect_true(is.na(gene34$cell))
    expect_identical(unname(base$counts$not_tested[["protein"]]), 1L)
    expect_identical(unname(base$counts$not_tested[["rna"]]), 0L)
    expect_identical(sum(base$counts$cells), 33L)
    expect_identical(base$summary$n, 33L)
    # a layer decided by Storey's q-value in its DA is still called on the BH column; the notice says so
    storey <- layers
    storey$protein$block$model$significance_method <- "storey"
    result <- integrationCoregulation(storey)
    expect_true("storey" %in% vapply(result$notices, function(x) x$id, ""))
    expect_identical(result$counts$cells, base$counts$cells)
    # different thresholds of the two DAs: alpha is 0.05 and the notice names the DA's own
    thresholds <- layers
    thresholds$protein$block$model$threshold <- 0.1
    result <- integrationCoregulation(thresholds)
    expect_equal(result$settings$alpha, 0.05)
    expect_true("alpha" %in% vapply(result$notices, function(x) x$id, ""))
    # equal thresholds other than 0.05 are the default
    both <- layers
    both$rna$block$model$threshold <- 0.01
    both$protein$block$model$threshold <- 0.01
    expect_equal(integrationCoregulation(both)$settings$alpha, 0.01)
    # a user's alpha is used and recorded
    user <- integrationCoregulation(layers, alpha = 0.6)
    expect_equal(user$settings$alpha, 0.6)
    expect_identical(user$settings$alpha_source, "user")
    expect_true(all(user$pairs$rna_called[user$pairs$rna_tested]))
    # tau comes from the block's treat_lfc; a different tau between the layers is a notice
    tau <- layers
    tau$protein$block$model$treat_lfc <- 0.5
    result <- integrationCoregulation(tau)
    expect_equal(result$settings$layers$protein$tau, 0.5)
    expect_equal(result$settings$layers$rna$tau, 0)
    expect_true("tau" %in% vapply(result$notices, function(x) x$id, ""))
    # a baseline has the test notice (edgeR against limma) and no other
    expect_identical(vapply(base$notices, function(x) x$id, ""), "test")
})

test_that("KIT-436 B (criterion 14): the nine cells follow D5, and the opposite-direction cells are where they should be", {
    expect_true(exists("integrationCoregulationCells", mode = "function"))
    cells <- integrationCoregulationCells()
    expect_identical(nrow(cells), 9L)
    at <- function(cell) unlist(cells[cells$cell == cell, c("row", "column")])
    expect_identical(at("rna_up_protein_up"), c(row = 1L, column = 3L))
    expect_identical(at("rna_down_protein_down"), c(row = 3L, column = 1L))
    expect_identical(at("rna_down_protein_up"), c(row = 1L, column = 1L))
    expect_identical(at("rna_up_protein_down"), c(row = 3L, column = 3L))
    expect_identical(at("rna_none_protein_none"), c(row = 2L, column = 2L))
    expect_identical(at("rna_none_protein_up"), c(row = 1L, column = 2L))
    expect_identical(at("rna_none_protein_down"), c(row = 3L, column = 2L))
    expect_identical(at("rna_down_protein_none"), c(row = 2L, column = 1L))
    expect_identical(at("rna_up_protein_none"), c(row = 2L, column = 3L))
    result <- k436Result()
    counts <- result$counts$cells
    expected <- c(rna_down_protein_up = 1L, rna_none_protein_up = 2L, rna_up_protein_up = 8L, rna_down_protein_none = 2L,
        rna_none_protein_none = 11L, rna_up_protein_none = 3L, rna_down_protein_down = 2L, rna_none_protein_down = 1L,
        rna_up_protein_down = 3L)
    expect_identical(counts[cells$cell], expected[cells$cell])
    # RNA higher and protein lower is n_ud, RNA lower and protein higher is n_du
    expect_identical(unname(counts[["rna_up_protein_down"]]), result$summary$agreement$n_ud)
    expect_identical(unname(counts[["rna_down_protein_up"]]), result$summary$agreement$n_du)
    expect_identical(unname(counts[["rna_up_protein_up"]]), result$summary$agreement$n_uu)
    expect_identical(unname(counts[["rna_down_protein_down"]]), result$summary$agreement$n_dd)
    # every pair's cell is its two states' (all nine combinations are on the fixture)
    pairs <- result$pairs[result$pairs$tested, ]
    expect_identical(pairs$cell, sprintf("rna_%s_protein_%s", pairs$rna_state, pairs$protein_state))
    expect_setequal(pairs$cell, cells$cell)
    # a called layer's direction is the sign of its fold change
    expect_true(all(pairs$rna_log2fc[pairs$rna_state == "up"] > 0))
    expect_true(all(pairs$protein_log2fc[pairs$protein_state == "down"] < 0))
})

test_that("KIT-436 B (criterion 15): the agreement oracles by hand, the not-defined and counts-only cases, the correlations", {
    expect_true(exists("integrationCoregulationAgreement", mode = "function"))
    one <- integrationCoregulationAgreement(6L, 5L, 2L, 1L)
    expect_identical(one$n, 14L)
    expect_equal(one$c_obs, 11 / 14, tolerance = 1e-12)
    expect_equal(one$p_r, 8 / 14, tolerance = 1e-12)
    expect_equal(one$p_p, 7 / 14, tolerance = 1e-12)
    expect_equal(one$c_exp, 1 / 2, tolerance = 1e-12)
    expect_equal(one$kappa, 4 / 7, tolerance = 1e-12)
    two <- integrationCoregulationAgreement(8L, 2L, 3L, 1L)
    expect_equal(two$c_obs, 5 / 7, tolerance = 1e-12)
    expect_equal(two$p_r, 11 / 14, tolerance = 1e-12)
    expect_equal(two$p_p, 9 / 14, tolerance = 1e-12)
    expect_equal(two$c_exp, 57 / 98, tolerance = 1e-12)
    expect_equal(two$kappa, 13 / 41, tolerance = 1e-12)
    # C_exp = 1: kappa is not defined
    flat <- integrationCoregulationAgreement(10L, 0L, 0L, 0L)
    expect_equal(flat$c_exp, 1)
    expect_true(is.na(flat$kappa))
    expect_identical(flat$status, "kappa_not_defined")
    # fewer than 10 genes: the counts only
    few <- integrationCoregulationAgreement(3L, 3L, 1L, 1L)
    expect_identical(few$status, "counts_only")
    expect_true(is.na(few$c_exp) && is.na(few$kappa) && is.na(few$c_obs))
    expect_identical(few$n_uu, 3L)
    # the fixture's cells are oracle 2
    layers <- k436CoregulationLayers()
    result <- integrationCoregulation(layers)
    agreement <- result$summary$agreement
    expect_equal(c(agreement$n_uu, agreement$n_dd, agreement$n_ud, agreement$n_du), c(8, 2, 3, 1))
    expect_equal(agreement$c_obs, 5 / 7, tolerance = 1e-12)
    expect_equal(agreement$c_exp, 57 / 98, tolerance = 1e-12)
    expect_equal(agreement$kappa, 13 / 41, tolerance = 1e-12)
    # the correlations are stats::cor over the tested pairs' values; an untested pair is not used
    tested <- result$pairs[result$pairs$tested, ]
    expect_identical(result$summary$n, nrow(tested))
    expect_equal(result$summary$pearson, stats::cor(tested$rna_log2fc, tested$protein_log2fc), tolerance = 1e-12)
    expect_equal(result$summary$spearman, stats::cor(tested$rna_log2fc, tested$protein_log2fc, method = "spearman"), tolerance = 1e-12)
    all_pairs <- result$pairs
    expect_false(isTRUE(all.equal(result$summary$pearson, stats::cor(all_pairs$rna_log2fc, all_pairs$protein_log2fc), tolerance = 0)))
    # the agreement of the signs of the estimates over every tested pair with a non-zero value in both layers
    sr <- tested$rna_log2fc > 0
    sp <- tested$protein_log2fc > 0
    sign <- result$summary$sign_agreement
    expect_identical(sign$n, nrow(tested))
    expect_equal(sign$c_obs, mean(sr == sp), tolerance = 1e-12)
    # the sentences carry the numbers
    sentences <- integrationCoregulationSentences(result)
    expect_match(sentences[["caption"]], "Higher means higher in B than in A.", fixed = TRUE)
    expect_match(sentences[["agreement"]], "0.317", fixed = TRUE)
    expect_match(sentences[["agreement_counts"]], "Genes called in both layers: 14.", fixed = TRUE)
})

test_that("KIT-436 B (criterion 16): the colour limit is the pooled 98th percentile rounded up to 0.5, at least 1, unchanged by a filter", {
    expect_true(exists("integrationCoregulationColourLimit", mode = "function"))
    exact <- c(rep(0.1, 98L), 1.5, 3, 3)
    expect_equal(integrationCoregulationColourLimit(exact), 1.5)
    expect_equal(integrationCoregulationColourLimit(c(rep(0.1, 98L), 1.51, 3, 3)), 2)
    expect_equal(integrationCoregulationColourLimit(c(-exact)), 1.5)
    expect_equal(integrationCoregulationColourLimit(rep(0.2, 20L)), 1)
    layers <- k436CoregulationLayers()
    result <- integrationCoregulation(layers)
    tested <- result$pairs[result$pairs$tested, ]
    pooled <- abs(c(tested$rna_log2fc, tested$protein_log2fc))
    expect_equal(result$settings$colour_limit, max(1, ceiling(unname(stats::quantile(pooled, 0.98, type = 7)) / 0.5) * 0.5))
    expect_identical(result$settings$colour_limit_source, "default")
    # a filter does not change it; a user's limit is used and recorded; clamped values are counted
    filtered <- integrationCoregulation(layers, model = k436CoregulationModel(layers), factor = "Factor1", top_n = 5L)
    expect_equal(filtered$settings$colour_limit, result$settings$colour_limit)
    user <- integrationCoregulation(layers, colour_limit = 1)
    expect_equal(user$settings$colour_limit, 1)
    expect_identical(user$settings$colour_limit_source, "user")
    expect_identical(unname(user$counts$clamped[["rna"]]), sum(abs(tested$rna_log2fc) > 1))
    expect_identical(unname(user$counts$clamped[["protein"]]), sum(abs(tested$protein_log2fc) > 1))
    expect_identical(sum(user$pairs$rna_clamped), sum(abs(tested$rna_log2fc) > 1))
})

test_that("KIT-436 B (D9): the order within a cell is by effect size, ties by gene key", {
    expect_true(exists("integrationCoregulationRank", mode = "function"))
    result <- k436Result()
    both <- result$pairs[result$pairs$cell == "rna_up_protein_up" & result$pairs$tested, ]
    ordered <- both[order(both$rank), ]
    expect_identical(ordered$rank, seq_len(nrow(ordered)))
    score <- pmin(abs(ordered$rna_log2fc), abs(ordered$protein_log2fc))
    expect_false(is.unsorted(rev(score)))
    one_layer <- result$pairs[result$pairs$cell == "rna_up_protein_none" & result$pairs$tested, ]
    one_layer <- one_layer[order(one_layer$rank), ]
    expect_false(is.unsorted(rev(abs(one_layer$rna_log2fc))))
    centre <- result$pairs[result$pairs$cell == "rna_none_protein_none" & result$pairs$tested, ]
    centre <- centre[order(centre$rank), ]
    expect_false(is.unsorted(rev(pmax(abs(centre$rna_log2fc), abs(centre$protein_log2fc)))))
    # ties by gene key: two equal scores
    tied <- data.frame(rna_state = "up", protein_state = "up", rna_log2fc = c(1, 1), protein_log2fc = c(1, 1), gene_key = c("B", "A"),
        cell = "rna_up_protein_up", stringsAsFactors = FALSE)
    expect_identical(integrationCoregulationRank(tied), c(2L, 1L))
})

test_that("KIT-436 B (criterion 17): the factor filter keeps pairs with either feature among the top N by absolute weight", {
    expect_true(exists("integrationCoregulation", mode = "function"))
    layers <- k436CoregulationLayers()
    model <- k436CoregulationModel(layers)
    result <- integrationCoregulation(layers, model = model, factor = "Factor1", top_n = 5L)
    expect_true(result$settings$filter$available)
    expect_true(result$settings$filter$active)
    kept <- result$pairs[result$pairs$kept, ]
    expect_setequal(kept$rna_id, k436RnaId(c(1:5, 11:15)))
    expect_identical(nrow(kept), 10L)
    expect_identical(result$counts$subset$pairs, 10L)
    expect_equal(kept$rna_weight[match(k436RnaId(2L), kept$rna_id)], -9)
    expect_equal(kept$protein_weight[match(k436ProteinId(11L), kept$protein_id)], 10)
    # the weight-sign line, by hand: genes 1, 3, 5 and 11 to 15 have weights of the same sign, 2 and 4 not
    expect_identical(result$summary$subset$weight_sign$n, 10L)
    expect_identical(result$summary$subset$weight_sign$same, 8L)
    # the statistics are those of the kept tested pairs
    expect_identical(result$summary$subset$n, 10L)
    expect_equal(result$summary$subset$pearson, stats::cor(kept$rna_log2fc, kept$protein_log2fc), tolerance = 1e-12)
    # without a model the filter is unavailable, not an error
    plain <- integrationCoregulation(layers, factor = "Factor1")
    expect_false(plain$settings$filter$available)
    expect_false(plain$settings$filter$active)
    expect_match(plain$settings$filter$reason, "No model has been trained", fixed = TRUE)
    expect_true(all(plain$pairs$kept))
    expect_null(plain$summary$subset)
})

test_that("KIT-436 B (H-02): the filter needs a model trained on the current import that holds both data sets and the factor", {
    layers <- k436CoregulationLayers()
    stale <- integrationCoregulation(layers, model = k436CoregulationModel(layers, current = FALSE), factor = "Factor1", top_n = 5L)
    expect_false(stale$settings$filter$available)
    expect_false(stale$settings$filter$active)
    expect_match(stale$settings$filter$reason, "not trained on the current import", fixed = TRUE)
    expect_true(all(stale$pairs$kept))
    one <- integrationCoregulation(layers, model = k436CoregulationModel(layers, views = "proteomics"), factor = "Factor1", top_n = 5L)
    expect_false(one$settings$filter$available)
    expect_false(one$settings$filter$active)
    expect_match(one$settings$filter$reason, "transcriptomics", fixed = TRUE)
    expect_null(one$summary$subset)
    other <- integrationCoregulation(layers, model = k436CoregulationModel(layers), factor = "Factor9", top_n = 5L)
    expect_false(other$settings$filter$available)
    expect_match(other$settings$filter$reason, "Factor9", fixed = TRUE)
    expect_true(all(other$pairs$kept))
    # a model with no factor asked for is available but not active
    idle <- integrationCoregulation(layers, model = k436CoregulationModel(layers))
    expect_true(idle$settings$filter$available)
    expect_false(idle$settings$filter$active)
    # the adapter reads each data set's weights with the model product's own reader
    seen <- character()
    testthat::local_mocked_bindings(integrationModelViewTable = function(manager, value, kind, view) {
        seen <<- c(seen, paste(kind, view))
        k436CoregulationModel(layers)$weights[[view]]
    })
    product <- list(weights = list(transcriptomics = "reference", proteomics = "reference"))
    adapted <- integrationCoregulationModel(NULL, product, current = TRUE)
    expect_identical(seen, c("weights transcriptomics", "weights proteomics"))
    expect_true(adapted$current)
    expect_null(integrationCoregulationModel(NULL, NULL, current = TRUE))
    expect_false(integrationCoregulationModel(NULL, product)$current)
    again <- integrationCoregulation(layers, model = adapted, factor = "Factor1", top_n = 5L)
    expect_identical(again$settings$filter$active, TRUE)
    expect_identical(again$counts$subset$pairs, 10L)
})

test_that("KIT-436 B (H-03): the features measured in one layer only are counted up, down, no evidence and not tested", {
    layers <- k436CoregulationLayers()
    plain <- integrationCoregulation(layers)
    # the fixture's one-layer features: rnaLONE and rnaOTHERG in RNA, QI2 in protein, all with the default fold change 0.3, padj 0.02
    expect_identical(plain$counts$one_layer$rna, c(n = 2L, up = 2L, down = 0L, none = 0L, not_tested = 0L))
    expect_identical(plain$counts$one_layer$protein, c(n = 1L, up = 1L, down = 0L, none = 0L, not_tested = 0L))
    changed <- layers
    at <- function(layer, id) match(id, changed[[layer]]$da$feature_id)
    changed$rna$da$p_adjusted_bh[at("rna", "rnaLONE")] <- 0.5
    changed$rna$da$log2fc[at("rna", "rnaOTHERG")] <- -1
    changed$protein$da$p_adjusted_bh[at("protein", "QI2")] <- NA_real_
    result <- integrationCoregulation(changed)
    expect_identical(result$counts$one_layer$rna, c(n = 2L, up = 0L, down = 1L, none = 1L, not_tested = 0L))
    expect_identical(result$counts$one_layer$protein, c(n = 1L, up = 0L, down = 0L, none = 0L, not_tested = 1L))
    # the same alpha and rule as the grid: a stricter threshold calls nobody
    strict <- integrationCoregulation(layers, alpha = 0.01)
    expect_identical(strict$counts$one_layer$rna, c(n = 2L, up = 0L, down = 0L, none = 2L, not_tested = 0L))
    # the per-feature values are in `features`
    row <- result$features[result$features$layer == "rna" & result$features$feature_id == "rnaOTHERG", ]
    expect_identical(row$direction, "down")
    expect_true(row$called)
    expect_equal(row$log2fc, -1)
    expect_false(result$features$tested[result$features$layer == "protein" & result$features$feature_id == "QI2"])
})

test_that("KIT-436 B (M-05): the subset label, the weight-sign line and the filter's limit are sentences of the result", {
    layers <- k436CoregulationLayers()
    result <- integrationCoregulation(layers, model = k436CoregulationModel(layers), factor = "Factor1", top_n = 5L)
    sentences <- integrationCoregulationSentences(result)
    expect_match(sentences[["subset"]], "top 5 features by absolute weight on Factor1", fixed = TRUE)
    expect_match(sentences[["weight_sign"]], "Of 10 genes in the subset with both features in the model, 8 have weights of the same sign.", fixed = TRUE)
    expect_match(sentences[["filter_limit"]], "not a statement about the whole data", fixed = TRUE)
    expect_false("subset" %in% names(integrationCoregulationSentences(integrationCoregulation(layers))))
    # the sign-agreement line has its own few-genes sentence
    texts <- integrationCoregulationTexts()
    expect_true(all(c("cor_filter_subset", "cor_summary_weight_sign", "cor_caveat_filter_selection", "cor_summary_sign_few",
        "cor_refusal_unknown_comparison", "cor_refusal_no_da_unavailable") %in% names(texts)))
})

test_that("KIT-436 B (M-03, L-06, L-10): the no-DA refusal names the recorded status and reason; an unknown comparison and bad settings are refused", {
    layers <- k436CoregulationLayers()
    refused <- function(...) conditionMessage(expect_error(integrationCoregulation(...), class = "integration_refused"))
    stale <- layers
    stale$protein$block <- list(status = "stale", reason = "the differential analysis was run on another table")
    message <- refused(stale)
    expect_match(message, "recorded status: stale", fixed = TRUE)
    expect_match(message, "run on another table", fixed = TRUE)
    unavailable <- layers
    unavailable$rna$block <- list(status = "unavailable", reason = "the comparison B_vs_A holds a feature that is not in the data set")
    unavailable$rna$da <- NULL
    message <- refused(unavailable)
    expect_match(message, "could not carry its differential analysis: the comparison B_vs_A holds a feature", fixed = TRUE)
    expect_false(grepl("Run the differential analysis", message, fixed = TRUE))
    nothing <- layers
    nothing$protein$block <- NULL
    nothing$protein$da <- NULL
    expect_match(refused(nothing), "not recorded", fixed = TRUE)
    expect_match(refused(layers, comparison = "no_such"), "no_such is not a comparison both omics share", fixed = TRUE)
    expect_error(integrationCoregulation(layers, alpha = 0), class = "integration_coregulation_settings")
    expect_error(integrationCoregulation(layers, alpha = 1.5), class = "integration_coregulation_settings")
    expect_error(integrationCoregulation(layers, colour_limit = 0), class = "integration_coregulation_settings")
    expect_error(integrationCoregulation(layers, colour_limit = NA_real_), class = "integration_coregulation_settings")
})

test_that("KIT-436 B (criterion 18): each refusal of D12, with its sentence; a DA without p-values is not 'too few pairs'", {
    expect_true(exists("integrationCoregulation", mode = "function"))
    layers <- k436CoregulationLayers()
    refused <- function(layers, class) {
        error <- expect_error(integrationCoregulation(layers), class = class)
        expect_s3_class(error, "integration_refused")
        conditionMessage(error)
    }
    expect_match(refused(list(rna = layers$rna), "integration_coregulation_views"), "both a proteomics and a transcriptomics", fixed = TRUE)
    stale <- layers
    stale$protein$block$status <- "stale"
    message <- refused(stale, "integration_coregulation_no_da")
    expect_match(message, "proteomics", fixed = TRUE)
    expect_match(message, "trained again", fixed = TRUE)
    nothing <- layers
    nothing$rna$da <- NULL
    expect_match(refused(nothing, "integration_coregulation_no_da"), "transcriptomics", fixed = TRUE)
    # fold changes without p-values: its own sentence naming the layer
    untested <- layers
    untested$protein$da$p_adjusted_bh <- NA_real_
    untested$protein$da$p_value <- NA_real_
    expect_match(refused(untested, "integration_coregulation_not_tested"), "protein differential analysis tested no feature", fixed = TRUE)
    # fewer than 10 tested pairs: every protein but five of the pairs untested
    few <- layers
    keep <- k436ProteinId(1:5)
    few$protein$da$p_adjusted_bh[!few$protein$da$feature_id %in% keep] <- NA_real_
    expect_match(refused(few, "integration_coregulation_too_few_pairs"), "Only 5 genes are paired and tested in both layers", fixed = TRUE)
})

test_that("KIT-436 B: the layers read from the import give the plain layers' result; the strings are in the table, marked DRAFT in the ticket", {
    expect_true(exists("integrationCoregulationLayers", mode = "function"))
    layers <- k436CoregulationLayers()
    imported <- k436CoregulationImport(withr::local_tempdir(), layers)
    read <- integrationCoregulationLayers(imported$manager)
    expect_identical(read$rna$name_column, "SymbolX")
    expect_null(read$protein$name_column)
    for (key in c("rna", "protein")) {
        expect_equal(as.list(read[[key]]$features), as.list(layers[[key]]$features), info = key)
        expect_equal(as.list(read[[key]]$da[names(layers[[key]]$da)]), as.list(layers[[key]]$da), info = key)
        expect_identical(read[[key]]$block$status, "current")
    }
    direct <- integrationCoregulation(layers)
    through <- integrationCoregulation(read)
    expect_equal(through$pairs, direct$pairs)
    expect_equal(through$counts, direct$counts)
    expect_equal(through$summary, direct$summary)
    expect_equal(through$features, direct$features)
    expect_equal(through$settings$comparison, direct$settings$comparison)
    expect_equal(through$settings$colour_limit, direct$settings$colour_limit)
    # the shared strings are in the GUI's table
    texts <- integrationGuiTexts()
    expect_true(all(names(integrationCoregulationTexts()) %in% names(texts)))
    expect_false(anyDuplicated(names(texts)) > 0L)
    cells <- integrationCoregulationCells()$cell
    expect_true(all(paste0("cor_cell_", cells) %in% names(texts)))
})

test_that("KIT-436 B (fold-in): a pairing built once and passed in gives the identical result; a pairing from other inputs is refused", {
    expect_true(exists("integrationCoregulationPairingOf", mode = "function"))
    expect_true("pairing" %in% names(formals(integrationCoregulation)))
    layers <- k436CoregulationLayers()
    pairing <- integrationCoregulationPairingOf(layers)
    expect_identical(integrationCoregulation(layers, pairing = pairing), integrationCoregulation(layers))
    expect_identical(integrationCoregulation(layers, pairing = pairing, alpha = 0.01), integrationCoregulation(layers, alpha = 0.01))
    model <- k436CoregulationModel(layers)
    expect_identical(integrationCoregulation(layers, model = model, factor = "Factor1", top_n = 5L, pairing = pairing),
        integrationCoregulation(layers, model = model, factor = "Factor1", top_n = 5L))
    # other feature sets: a feature removed from the protein table
    fewer <- layers
    fewer$protein$features <- fewer$protein$features[-nrow(fewer$protein$features), , drop = FALSE]
    fewer$protein$da <- fewer$protein$da[fewer$protein$da$feature_id %in% fewer$protein$features$feature_id, , drop = FALSE]
    error <- expect_error(integrationCoregulation(fewer, pairing = pairing), class = "integration_coregulation_pairing")
    expect_s3_class(error, "integration_refused")
    # another identifier version: a changed gene name in the RNA table; another name column
    renamed <- layers
    renamed$rna$features$SymbolX[[5L]] <- "OTHERNAME"
    expect_error(integrationCoregulation(renamed, pairing = pairing), class = "integration_coregulation_pairing")
    other_column <- layers
    other_column$rna$name_column <- NULL
    expect_error(integrationCoregulation(other_column, pairing = pairing), class = "integration_coregulation_pairing")
    # not a pairing at all
    expect_error(integrationCoregulation(layers, pairing = "x"), class = "integration_coregulation_pairing")
    # the same inputs rebuilt give the same signature
    expect_identical(integrationCoregulationPairingOf(layers)$signature, pairing$signature)
})
