# KIT-443 PRE-2 (VAL-1076): pairing as a factor is tested by re-pairing within medium. Every arrangement of one medium's
# samples to the batches that keeps each sample in its medium is enumerated (6 + 6 samples: 6! = 720), the exact permutation
# p is taken per factor, the p-values are adjusted over the factors, and the pairing factor is the one with the smallest
# adjusted p, named only if that p is at most 0.05. A second table beside the medium table, which is unchanged.
# Declared before the run: the oracles below are computed by hand (see each test); nothing is read from a stored value.

k443Medium <- function(m) rep(c("RPMI", "Sera"), each = m)
k443Batch <- function(m) rep(sprintf("P%d", seq_len(m)), 2L)

test_that("KIT-443 PRE-2: a hand-computed 3-pair design gives R-squared 1 and p = 1/6 when the pairs line up", {
    # Values 1,2,3 in each medium, pair i holding the same value in both: pair means 1, 2, 3; total SS = 4, between = 4.
    # Of the 3! = 6 re-pairings of the second medium only the identity reaches R-squared 1: p = 1/6.
    y <- c(1, 2, 3, 1, 2, 3)
    perm <- integrationWithinMediumPermutation(y, k443Batch(3L), k443Medium(3L))
    expect_equal(perm$r2, 1)
    expect_equal(perm$p, 1 / 6)
    expect_identical(perm$arrangements, 6L)
    expect_equal(perm$floor, 1 / 6)
    expect_true(perm$exact)
    # VAL-1085: the media have the same mean (2), so the share within media is the total share; adjusted on the two-way
    # residual df (m - 1)(M - 1) = 2 against n - M = 4: 1 - (1 - 1) * 4 / 2 = 1.
    expect_equal(perm$within_share, 1)
    expect_equal(perm$within_adjusted, 1)
})

test_that("KIT-443 PRE-2: hand-computed R-squared of the six re-pairings, observed (1,3,2) has p = 3/6", {
    # Second medium re-paired as (1,2,3) .. R2 1; (1,3,2) .75; (2,1,3) .75; (2,3,1) .25; (3,1,2) .25; (3,2,1) 0.
    y <- c(1, 2, 3, 1, 3, 2)
    perm <- integrationWithinMediumPermutation(y, k443Batch(3L), k443Medium(3L))
    expect_equal(perm$r2, 0.75)
    expect_equal(perm$p, 3 / 6)
    # Both media have mean 2: the within-media share is 0.75; adjusted 1 - (1 - 0.75) * (6 - 2) / ((3 - 1) * (2 - 1)) = 0.5.
    expect_equal(perm$within_share, 0.75)
    expect_equal(perm$within_adjusted, 0.5)
    # Reversed second medium: every pair sums to 4, the pair means are equal, R-squared 0, every arrangement has R2 >= 0.
    anti <- integrationWithinMediumPermutation(c(1, 2, 3, 3, 2, 1), k443Batch(3L), k443Medium(3L))
    expect_equal(anti$r2, 0)
    expect_equal(anti$p, 1)
})

test_that("KIT-443 PRE-2: the sepsis layout (6 + 6) has 720 arrangements and a strictly paired y gives p = 1/720", {
    y <- c(1:6, 1:6)
    perm <- integrationWithinMediumPermutation(y, k443Batch(6L), k443Medium(6L))
    expect_identical(perm$arrangements, 720L)
    expect_equal(perm$p, 1 / 720)
    expect_equal(perm$floor, 1 / 720)
    expect_equal(perm$r2, 1)
    # The unrestricted test of the medium table does not count 720 arrangements on the same samples.
    unrestricted <- integrationGroupPermutation(y, factor(k443Batch(6L)))
    expect_false(identical(as.numeric(unrestricted$arrangements), 720))
    # Constant within each medium: R-squared 0 and p = 1.
    flat <- integrationWithinMediumPermutation(rep(c(1, 5), each = 6L), k443Batch(6L), k443Medium(6L))
    expect_equal(flat$r2, 0)
    expect_equal(flat$p, 1)
    # VAL-1085: perfect pairing plus a medium shift of 10 (the audit's case). Between-pair SS = 35, total SS = 335, between-media
    # SS = 6 * (5^2 + 5^2) = 300: 10.4% of all variation, and 35 / (335 - 300) = 100% of the variation within media. The p is 1/720.
    shifted <- integrationWithinMediumPermutation(c(1:6, 11:16), k443Batch(6L), k443Medium(6L))
    expect_equal(shifted$r2, 35 / 335)
    expect_equal(shifted$within_share, 1)
    expect_equal(shifted$within_adjusted, 1)
    expect_equal(shifted$p, 1 / 720)
    # A medium effect and no pairing effect: the two shares differ, the within-media one is the lower share's own.
    pure_medium <- integrationWithinMediumPermutation(c(1, 2, 3, 4, 5, 6, 11, 12, 13, 14, 15, 16)[c(1:6, 6:1 + 6L)], k443Batch(6L), k443Medium(6L))
    expect_equal(pure_medium$within_share, 0)
})

test_that("KIT-443 PRE-2: the exact p equals a brute-force count over every re-pairing (4 pairs, 3 media)", {
    y <- withr::with_seed(443L, stats::rnorm(12L))
    batch <- rep(sprintf("P%d", 1:4), 3L)
    medium <- rep(c("a", "b", "c"), each = 4L)
    perm <- integrationWithinMediumPermutation(y, batch, medium)
    r2 <- function(values, pair) summary(stats::lm(values ~ factor(pair)))$r.squared
    ordering <- as.matrix(expand.grid(rep(list(seq_len(4L)), 4L)))
    ordering <- ordering[apply(ordering, 1L, function(r) !anyDuplicated(r)), , drop = FALSE]
    expect_identical(nrow(ordering), 24L)
    all <- expand.grid(second = seq_len(24L), third = seq_len(24L))
    values <- vapply(seq_len(nrow(all)), function(i) {
        r2(c(y[1:4], y[5:8][ordering[all$second[[i]], ]], y[9:12][ordering[all$third[[i]], ]]), batch)
    }, numeric(1))
    observed <- r2(y, batch)
    expect_equal(perm$r2, observed)
    expect_identical(perm$arrangements, 576L)
    expect_equal(perm$p, mean(values >= observed - 1e-12))
})

test_that("KIT-443 PRE-2: a design that does not admit within-medium re-pairing, or is over the cap, is refused with a classed error", {
    y <- c(1:5, 1:6)
    expect_error(integrationWithinMediumPermutation(y, c(sprintf("P%d", 1:5), sprintf("P%d", 1:6)), c(rep("RPMI", 5L), rep("Sera", 6L))),
        class = "integration_pairing_refused")
    expect_error(integrationWithinMediumPermutation(1:6, sprintf("P%d", 1:6), rep("RPMI", 6L)), class = "integration_pairing_refused")
    expect_error(integrationWithinMediumPermutation(c(1:5, NA, 1:6), k443Batch(6L), k443Medium(6L)), class = "integration_pairing_refused")
    # 9 pairs: 9! = 362,880 arrangements, over the 100,000 the test enumerates.
    expect_error(integrationWithinMediumPermutation(seq_len(18L), k443Batch(9L), k443Medium(9L)), "enumerates", class = "integration_pairing_refused")
    expect_identical(INTEGRATION_PAIRING_ARRANGEMENTS_MAX, 100000)
})

k443Values <- function() {
    sample <- sprintf("%s_%d", rep(c("RPMI", "Sera"), each = 6L), rep(1:6, 2L))
    data.frame(biological_sample = sample, group = rep(c("RPMI", "Sera"), each = 6L),
        Factor1 = c(1:6, 1:6) + rep(c(0, 10), each = 6L), Factor2 = c(1:6, 6:1), Factor3 = c(2, 5, 1, 6, 3, 4, 5, 2, 6, 1, 4, 3),
        stringsAsFactors = FALSE)
}
k443Declared <- function(values) stats::setNames(rep(sprintf("P%d", 1:6), 2L), values$biological_sample)

test_that("KIT-443 PRE-2: the pairing table adjusts over the factors and names the smallest adjusted p only if it is at most 0.05", {
    values <- k443Values()
    table <- integrationPairingAssociation(values, c("Factor1", "Factor2", "Factor3"), k443Declared(values))
    expect_identical(table$factor, c("Factor1", "Factor2", "Factor3"))
    expect_identical(table$status, rep("tested", 3L))
    expect_equal(table$p_value[[1L]], 1 / 720)
    expect_equal(table$p_value[[2L]], 1)
    expect_equal(table$p_adjusted, stats::p.adjust(table$p_value, method = "BH"))
    expect_identical(table$adjusted_over, rep(3L, 3L))
    expect_identical(table$permutations, rep(720, 3L))
    expect_true(all(table$p_exact))
    expect_identical(table$named, c(TRUE, FALSE, FALSE))
    expect_identical(table$batches, rep(6L, 3L))
    expect_identical(table$test, rep("within_medium_repairing", 3L))
    # VAL-1085: R-squared of the total variation, the within-media share and its two-way adjustment; no one-way adjusted column.
    expect_false("r2_adjusted_percent" %in% names(table))
    expect_equal(table$r2_percent[[1L]], 100 * 35 / 335)
    expect_equal(table$within_share_percent[[1L]], 100)
    expect_equal(table$within_share_adjusted_percent[[1L]], 100)
    # Adjusted over every factor, then the factors shown.
    one <- integrationPairingAssociation(values, c("Factor1", "Factor2", "Factor3"), k443Declared(values), shown = "Factor3")
    expect_identical(one$factor, "Factor3")
    expect_equal(one$p_adjusted, table$p_adjusted[[3L]])
    # No factor reaches 0.05: none is named.
    none <- integrationPairingAssociation(values, c("Factor2"), k443Declared(values))
    expect_false(any(none$named))
    # The claim limit: no p-values given, none named.
    limited <- integrationPairingAssociation(values, c("Factor1", "Factor2"), k443Declared(values), tested = FALSE)
    expect_identical(limited$status, rep("not_tested", 2L))
    expect_true(all(is.na(limited$p_value)))
    expect_false(any(limited$named))
    reasoned <- integrationPairingAssociation(values, "Factor1", k443Declared(values), tested = FALSE, untested_reason = "removed")
    expect_identical(reasoned$reason, "removed")
    expect_identical(reasoned$status, "not_tested")
})

test_that("KIT-443 PRE-2 (K443P2-02): a batch declared in some data sets but not the same way in all gives cannot_test with a reason", {
    values <- k443Values()
    table <- integrationPairingAssociation(values, c("Factor1", "Factor2"), NULL)
    expect_identical(table$status, rep("cannot_test", 2L))
    expect_match(table$reason[[1L]], "has only one value", fixed = TRUE)
    expect_false(grepl("DRAFT", table$reason[[1L]], fixed = TRUE))
    expect_false(any(table$named))
})

test_that("KIT-443 PRE-2: a design with no one-per-medium-per-batch layout gives cannot_test with the reason, never a fallback", {
    values <- k443Values()[-12L, ]
    table <- integrationPairingAssociation(values, c("Factor1", "Factor2"), k443Declared(k443Values())[values$biological_sample])
    expect_identical(table$status, rep("cannot_test", 2L))
    expect_true(all(is.na(table$p_value)))
    expect_match(table$reason[[1L]], "exactly one sample of each group in each batch", fixed = TRUE)
    expect_false(any(table$named))
})

test_that("KIT-443 PRE-2: the medium table is unchanged: its columns and its unrestricted permutation p", {
    values <- k443Values()
    before <- values
    medium <- integrationFactorAssociation(values, c("Factor1", "Factor2", "Factor3"))
    integrationPairingAssociation(values, c("Factor1", "Factor2", "Factor3"), k443Declared(values))
    expect_identical(values, before)
    expect_identical(names(medium), c("factor", "samples", "groups", "test", "r2_percent", "r2_adjusted_percent", "f_statistic",
        "df_group", "df_residual", "epsilon_squared_percent", "rank_share_max_percent", "h_statistic", "p_value", "p_adjusted",
        "adjusted_over", "status", "permutations", "p_floor", "p_exact"))
    group <- factor(values$group)
    for (name in c("Factor1", "Factor2", "Factor3")) {
        expected <- integrationGroupPermutation(values[[name]], group)
        row <- medium[medium$factor == name, ]
        expect_equal(row$p_value, expected$p)
        expect_equal(row$permutations, expected$arrangements)
        expect_equal(row$r2_percent, 100 * expected$r2)
    }
    expect_equal(medium$permutations, rep(choose(12L, 6L), 3L))
    expect_equal(medium$p_adjusted, stats::p.adjust(medium$p_value, method = "BH"))
})

test_that("KIT-443 PRE-2: the displayed pairing table and its strings are not marked DRAFT (UX G3-34); no table when no batch is declared", {
    values <- k443Values()
    pairing <- integrationPairingAssociation(values, c("Factor1", "Factor2"), k443Declared(values))
    texts <- integrationGuiTexts()
    for (key in c("pairing_heading", "pairing_intro", "pairing_batch_not_alike", "pairing_removed_before_training",
        "col_pair_within", "col_pair_within_adjusted")) {
        expect_false(grepl("DRAFT|medium|media", texts[[key]]), info = key)
    }
    shown <- integrationResultsPairingTable(list(pairing_association = pairing), texts)
    expect_identical(names(shown)[3:6], unname(texts[c("col_batches_n", "col_pair_r2", "col_pair_within", "col_pair_within_adjusted")]))
    expect_identical(shown[[texts[["col_pair_within"]]]], c("100.0", "0.0"))
    lacking <- cbind(pairing, samples_lacking = c(1L, 1L), share_lacking_percent = c(12.5, 40))
    with_lacking <- integrationResultsPairingTable(list(pairing_association = lacking), texts)
    expect_identical(with_lacking[[texts[["col_samples_lacking"]]]], c(1L, 1L))
    expect_identical(with_lacking[[texts[["col_share_lacking"]]]], c("12", "40"))
    expect_identical(shown[[texts[["col_pairing_named"]]]], c(texts[["cell_pairing_named"]], ""))
    expect_identical(shown[[texts[["col_permutations"]]]], c("720", "720"))
    expect_null(integrationResultsPairingTable(list(pairing_association = NULL), texts))
})

test_that("KIT-443 PRE-2: the declared batch comes from integrationDeclaredBatch for the model's samples; none declared, no table", {
    make <- function(root, omic, batch) {
        biological <- sprintf("%s_%d", rep(c("RPMI", "Sera"), each = 6L), rep(1:6, 2L))
        values <- matrix(withr::with_seed(443L, stats::rnorm(5L * 12L)), 5L, 12L, dimnames = list(sprintf("F%d", 1:5), biological))
        runs <- sprintf("r%02d", 1:12)
        colnames(values) <- runs
        matrix <- data.frame(feature_id = rownames(values), values, check.names = FALSE, stringsAsFactors = FALSE)
        features <- data.frame(feature_id = rownames(values), display_name = tolower(rownames(values)), stringsAsFactors = FALSE)
        samples <- data.frame(Run = runs, group = sub("_.*$", "", biological), replicates = 1L, tech_rep_group = biological,
            stringsAsFactors = FALSE)
        if (!is.null(batch)) samples$batch <- batch
        manifest <- list(omic_type = omic, workflow = "TEST", matrix_role = "normalised", scale = "log2", correction = NULL,
            source_state = list(name = "kit443-test"), sample_id_column = "Run", group_column = "group",
            technical_replicate_column = "tech_rep_group", biological_sample_column = "tech_rep_group")
        dir <- file.path(root, "integration", omic)
        writeIntegrationInput(dir, manifest, samples, stats::setNames(list(matrix), omic), stats::setNames(list(features), omic))
        list(dir = dir, biological = biological)
    }
    root <- withr::local_tempdir()
    declared <- make(root, "proteomics", rep(sprintf("P%d", 1:6), 2L))
    rna <- make(root, "transcriptomics", rep(sprintf("P%d", 1:6), 2L))
    object <- integrationViewsFromInputs(c(declared$dir, rna$dir))$object
    samples <- rev(declared$biological)
    found <- integrationResultsPairingBatch(object, list(), samples, c("proteomics", "transcriptomics"))
    batch <- found$batch
    expect_true(found$declared_somewhere)
    expect_identical(names(batch), samples)
    expect_identical(unname(batch), rev(rep(sprintf("P%d", 1:6), 2L)))
    # K443P2-02: declared in both data sets but not the same way (one sample with two labels): no batch, but declared somewhere.
    root3 <- withr::local_tempdir()
    first <- make(root3, "proteomics", rep(sprintf("P%d", 1:6), 2L))
    other <- make(root3, "transcriptomics", rep(sprintf("Q%d", 1:6), 2L))
    clash <- integrationResultsPairingBatch(integrationViewsFromInputs(c(first$dir, other$dir))$object, list(), first$biological,
        c("proteomics", "transcriptomics"))
    expect_null(clash$batch)
    expect_true(clash$declared_somewhere)
    root2 <- withr::local_tempdir()
    plain <- make(root2, "proteomics", NULL)
    plain_rna <- make(root2, "transcriptomics", NULL)
    none <- integrationResultsPairingBatch(integrationViewsFromInputs(c(plain$dir, plain_rna$dir))$object, list(), plain$biological,
        c("proteomics", "transcriptomics"))
    expect_null(none$batch)
    expect_false(none$declared_somewhere)
    # C1: the GUI's default all-empty batch column (missing values, or blanks) is not a declared batch.
    for (empty in list(rep(NA_character_, 12L), rep("  ", 12L), rep("", 12L))) {
        root4 <- withr::local_tempdir()
        blank <- make(root4, "proteomics", empty)
        blank_rna <- make(root4, "transcriptomics", empty)
        found_blank <- integrationResultsPairingBatch(integrationViewsFromInputs(c(blank$dir, blank_rna$dir))$object, list(), blank$biological,
            c("proteomics", "transcriptomics"))
        expect_null(found_blank$batch)
        expect_false(found_blank$declared_somewhere)
    }
})

test_that("KIT-443 PRE-2 (C3, VAL-1085): when BH ties the adjusted p-values the factor with the larger share within media is named", {
    # A and B both have the exact p 1/720 (their pairs line up), so BH gives them the same adjusted p. A: 10.4% of all variation,
    # 100% within media; B: 99.3% of all variation, 99.5% within media. Breaking ties on the share of all variation (the earlier rule)
    # would name B; VAL-1085 names A.
    values <- data.frame(biological_sample = sprintf("%s_%d", rep(c("RPMI", "Sera"), each = 6L), rep(1:6, 2L)),
        group = rep(c("RPMI", "Sera"), each = 6L), FactorB = c(1, 2, 3, 4, 5, 6, 1.5, 2, 3, 4, 5, 6.5), FactorA = c(1:6, 11:16),
        stringsAsFactors = FALSE)
    table <- integrationPairingAssociation(values, c("FactorB", "FactorA"), k443Declared(values))
    expect_equal(table$p_value, c(1 / 720, 1 / 720))
    expect_equal(table$p_adjusted[[1L]], table$p_adjusted[[2L]])
    expect_gt(table$r2_percent[[1L]], table$r2_percent[[2L]])
    expect_gt(table$within_share_percent[[2L]], table$within_share_percent[[1L]])
    expect_identical(table$named, c(FALSE, TRUE))
})
