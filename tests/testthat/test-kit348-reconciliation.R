# KIT-348/KIT-349 reconciliation (owner 2026-12-14; VAL-910 to VAL-915). Each test names the decision it falls on.

reconTexts <- function() integrationGuiTexts()

test_that("recon silent merge: samples_lacking and share_lacking_percent appear on every association path", {
    texts <- reconTexts()
    base <- data.frame(factor = "Factor1", samples = 6L, groups = 2L, r2_percent = 60, r2_adjusted_percent = 50, f_statistic = 5,
        df_group = 1L, df_residual = 4L, epsilon_squared_percent = 55, rank_share_max_percent = 77, h_statistic = 3.5,
        p_value = 0.03, p_adjusted = 0.03, adjusted_over = 1L, status = "tested", permutations = 20, p_floor = 0.1, p_exact = TRUE,
        samples_lacking = 2L, share_lacking_percent = 40, stringsAsFactors = FALSE)
    for (test in c("permutation", "anova", "kruskal_wallis")) {
        table <- integrationResultsAssociationTable(list(association = base, parameters = list(association_test = test)), texts)
        expect_true(all(unname(texts[c("col_samples_lacking", "col_share_lacking")]) %in% names(table)), info = test)
        expect_identical(table[[texts[["col_samples_lacking"]]]], 2L, info = test)
        expect_identical(table[[texts[["col_share_lacking"]]]], "40", info = test)
    }
})

test_that("recon VAL-910: one effect size, R-squared on the values, under every test, with the adjusted value beside it", {
    values <- data.frame(biological_sample = sprintf("S%02d", 1:9), group = rep(c("A", "B", "C"), each = 3L),
        Factor1 = c(1, 2, 1.5, 3, 3.5, 2.8, 5, 6, 5.5), stringsAsFactors = FALSE)
    anova <- integrationFactorAssociation(values, "Factor1", test = "anova")
    kruskal <- integrationFactorAssociation(values, "Factor1", test = "kruskal_wallis")
    permutation <- integrationFactorAssociation(values, "Factor1", test = "permutation")
    r2 <- summary(stats::lm(values$Factor1 ~ factor(values$group)))$r.squared
    for (row in list(anova, kruskal, permutation)) {
        expect_equal(row$r2_percent, 100 * r2, tolerance = 1e-10)
        expect_equal(row$r2_adjusted_percent, 100 * summary(stats::lm(values$Factor1 ~ factor(values$group)))$adj.r.squared, tolerance = 1e-10)
    }
    # The rank-based share is Kruskal-Wallis's own and keeps its value, H / (n - 1); it is not the R-squared.
    expect_equal(kruskal$epsilon_squared_percent, 100 * unname(stats::kruskal.test(values$Factor1, factor(values$group))$statistic) / 8,
        tolerance = 1e-12)
    expect_false(isTRUE(all.equal(kruskal$epsilon_squared_percent, kruskal$r2_percent)))
    expect_true(is.na(anova$epsilon_squared_percent) && is.na(permutation$epsilon_squared_percent))
    # Small-n inflation: with no group difference R-squared averages (k - 1) / (n - 1), which the adjusted value maps to zero.
    expect_equal(integrationAdjustedR2Percent(0.2, 6L, 2L), 0, tolerance = 1e-12)
    expect_equal(integrationAdjustedR2Percent(0.4, 6L, 3L), 100 * (1 - 0.6 * 5 / 3), tolerance = 1e-12)
    # A cannot-test row has the same columns (the tables bind rows).
    one <- integrationFactorAssociation(data.frame(biological_sample = "S1", group = "A", Factor1 = 1), "Factor1", test = "kruskal_wallis")
    expect_identical(names(one), names(kruskal))
})

test_that("recon VAL-910: the largest rank-based share of a design is that of the completely separated arrangement", {
    expect_equal(integrationRankShareMax(c(3, 3)), 100 * 3 * 3 * 3 / (36 - 1), tolerance = 1e-12)
    expect_equal(integrationRankShareMax(c(2, 10)), 100 * 3 * 2 * 10 / (144 - 1), tolerance = 1e-12)
    # Three unequal groups: the best order of the blocks, against Kruskal-Wallis itself on every separated arrangement.
    sizes <- c(2, 3, 5)
    shares <- vapply(list(c(1, 2, 3), c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1)), function(order) {
        group <- rep(seq_along(sizes)[order], times = sizes[order])
        100 * unname(stats::kruskal.test(seq_along(group), factor(group))$statistic) / (length(group) - 1)
    }, numeric(1))
    expect_equal(integrationRankShareMax(sizes), max(shares), tolerance = 1e-10)
    # The two-group design with a small minority can never reach 50% (about 21% of the samples).
    expect_lt(integrationRankShareMax(c(2, 10)), 50)
    # The row carries it.
    values <- data.frame(biological_sample = sprintf("S%02d", 1:12), group = rep(c("A", "B"), c(2L, 10L)), Factor1 = c(10, 11, 1:10),
        stringsAsFactors = FALSE)
    row <- integrationFactorAssociation(values, "Factor1", test = "kruskal_wallis")
    expect_equal(row$rank_share_max_percent, integrationRankShareMax(c(2, 10)))
    expect_lte(row$epsilon_squared_percent, row$rank_share_max_percent + 1e-9)
})

test_that("recon VAL-910 and VAL-912: the advisory gates on R-squared on the values, never on the rank-based share, in new words", {
    texts <- reconTexts()
    message <- paste("WARNING: Factor(s) 1, 2 are strongly correlated with the average expression of features. In view rna:",
        "Factor 1 (r 0.78), Factor 2 (r 0.80).")
    association <- data.frame(factor = c("Factor1", "Factor2"), r2_percent = c(88, 10), r2_adjusted_percent = c(80, -4),
        epsilon_squared_percent = c(10, 99), p_adjusted = NA_real_, stringsAsFactors = FALSE)
    out <- integrationModelAdvisories(list(messages = message), texts, association)
    expect_identical(vapply(out, `[[`, "", "kind"), c("overall_level", "overall_level_group"))
    expect_match(out[[1L]]$sentence, "Factor2", fixed = TRUE)
    expect_match(out[[2L]]$sentence, "Factor1", fixed = TRUE)
    expect_match(out[[2L]]$sentence, "88% of its variation lies between the groups (80% adjusted", fixed = TRUE)
    expect_match(out[[2L]]$sentence, "most of this factor's variation lies between the groups", fixed = TRUE)
    # A record whose Kruskal-Wallis row has no R-squared (saved before this version) is not gated on the rank-based share.
    old <- data.frame(factor = "Factor1", r2_percent = NA_real_, epsilon_squared_percent = 99, p_adjusted = NA_real_, stringsAsFactors = FALSE)
    expect_identical(vapply(integrationModelAdvisories(list(messages = message), texts, old), `[[`, "", "kind"), "overall_level")
})

test_that("recon VAL-912: 'associated with the groups' and 'epsilon-squared' appear in no integration text", {
    texts <- reconTexts()
    expect_false(any(grepl("associated with the groups", texts, fixed = TRUE)))
    expect_false(any(grepl("epsilon", texts, ignore.case = TRUE)))
    expect_match(texts[["col_epsilon2"]], "Rank-based share", fixed = TRUE)
    expect_match(texts[["association_intro_kruskal_wallis"]], "do not read it against 50%", fixed = TRUE)
})

test_that("recon VAL-913: a batch is the leave-out unit only when no batch holds more than a quarter of the samples", {
    expect_identical(INTEGRATION_SUPPORT_MAX_BATCH_SHARE, 0.25)
    samples <- sprintf("S%02d", 1:12)
    groups <- rep(c("A", "B"), each = 6L)
    # Three equal batches (33%) no longer qualify; four equal batches (25%) do.
    three <- integrationLeaveOutUnits(samples, stats::setNames(rep(1:3, each = 4L), samples), groups)
    expect_identical(three$unit, "sample")
    expect_match(three$batch_problem, "more than a quarter of the samples (at least four batches are needed)", fixed = TRUE)
    four <- integrationLeaveOutUnits(samples, stats::setNames(rep(1:4, each = 3L), samples), rep(c("A", "B", "A", "B"), each = 3L))
    expect_identical(four$unit, "batch")
    expect_match(reconTexts()[["help_support_check"]], "a quarter of the samples", fixed = TRUE)
    expect_match(reconTexts()[["support_batch_not_used"]], "cannot tell a pattern of the study from a pattern of one batch", fixed = TRUE)
})

test_that("recon VAL-914: the protein-against-RNA text names both groups and the direction", {
    texts <- reconTexts()
    concordance <- list(n = 120L, groups = c("Aa", "Zz"), pearson = 0.5, spearman = 0.4, same_sign = 0.7, low = FALSE)
    line <- integrationConcordanceText(concordance, texts)[[1L]]
    expect_match(line, "average in Zz minus the average in Aa", fixed = TRUE)
    expect_match(line, "positive means higher in the first named group", fixed = TRUE)
    expect_match(line, "alphabetical order, whatever order you declared", fixed = TRUE)
})

test_that("recon: the association intros are sprintf formats with the adjustment's name as their one argument", {
    texts <- reconTexts()
    for (key in c("association_intro", "association_intro_permutation", "association_intro_kruskal_wallis")) {
        expect_no_error(sprintf(texts[[key]], "Benjamini-Hochberg"))
        expect_match(sprintf(texts[[key]], "Benjamini-Hochberg"), "Benjamini-Hochberg", fixed = TRUE)
    }
})
