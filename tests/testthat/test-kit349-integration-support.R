# KIT-349: integration module method changes from the sepsis deep dive (VAL-850 to VAL-856), one falsifying check each.
#   S1/S2 which factors the data support (leave-one-out refits, weights matched, status);
#   S3    R-squared with an exact permutation p, its arrangements and floor;
#   S4    the RNA minimum-expression rule before the variance selection;
#   S5    each data set's share of the model, said in words;
#   S6    the optional removal of the group means (and the declared batch) before training, MOFA2 lane for the planted factor;
#   S9    the protein-against-RNA concordance table.

k349Input <- function(root, omic, view, values, batch = NULL) {
    biological <- colnames(values)
    runs <- sprintf("%s%02d", substr(omic, 1L, 1L), seq_along(biological))
    colnames(values) <- runs
    matrix <- data.frame(feature_id = rownames(values), values, check.names = FALSE, stringsAsFactors = FALSE)
    features <- data.frame(feature_id = rownames(values), display_name = tolower(rownames(values)), stringsAsFactors = FALSE)
    samples <- data.frame(Run = runs, group = sub("_.*$", "", biological), replicates = 1L, tech_rep_group = biological,
        stringsAsFactors = FALSE)
    if (!is.null(batch)) samples$batch <- batch
    manifest <- list(omic_type = omic, workflow = "TEST", matrix_role = "normalised", scale = "log2", correction = NULL,
        source_state = list(name = "kit349-test"), sample_id_column = "Run", group_column = "group",
        technical_replicate_column = "tech_rep_group", biological_sample_column = "tech_rep_group")
    dir <- file.path(root, "integration", omic)
    writeIntegrationInput(dir, manifest, samples, stats::setNames(list(matrix), view), stats::setNames(list(features), view))
    dir
}

# Two groups of six; 20 transcriptomics genes at about log2 CPM 0.5 (below the rule's 2) and 80 at about 6; a protein set.
k349Fixture <- function(batch = NULL, .local_envir = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = .local_envir)
    biological <- sprintf("%s_%d", rep(c("A", "B"), each = 6L), rep(seq_len(6L), 2L))
    rna <- withr::with_seed(349L, matrix(stats::rnorm(100L * 12L, rep(c(0.5, 6), c(20L, 80L)), 1), 100L, 12L,
        dimnames = list(sprintf("G%03d", 1:100), biological)))
    rna[, 7:12] <- rna[, 7:12] + 0.8
    protein <- withr::with_seed(350L, matrix(stats::rnorm(60L * 12L, 20, 1), 60L, 12L,
        dimnames = list(sprintf("P%03d", 1:60), biological)))
    list(dirs = c(k349Input(root, "transcriptomics", "transcriptomics", rna, batch), k349Input(root, "proteomics", "proteomics", protein, batch)),
        rna = rna)
}

test_that("KIT-349 (S4): genes below the minimum expression are left out before the selection, in both alignments", {
    fixture <- k349Fixture()
    object <- integrationViewsFromInputs(fixture$dirs)$object
    default <- integrationResolveMofaParameters(object)
    expect_identical(default$min_expression, "rna_log2cpm")
    expect_identical(default$remove_before_training, "none")
    expect_identical(INTEGRATION_RNA_MIN_LOG2CPM, 2)
    aligned <- integrationAlignViews(object, default)
    summary <- aligned$view_summary
    low <- sum(rowSums(fixture$rna >= 2) < 6L)
    expect_gte(low, 18L)
    expect_identical(summary$low_expression_dropped[summary$view == "transcriptomics"], as.integer(low))
    expect_identical(summary$low_expression_dropped[summary$view == "proteomics"], 0L)
    expect_identical(summary$features_model[summary$view == "transcriptomics"], as.integer(100L - low))
    expect_identical(integrationAlignViewsPartitioned(object, default, integrationObjectViewPages(object)), aligned)
    # The rule of earlier versions keeps them.
    none <- integrationAlignViews(object, integrationResolveMofaParameters(object, list(min_expression = "none")))
    expect_identical(none$view_summary$features_model[none$view_summary$view == "transcriptomics"], 100L)
    expect_identical(integrationMinExpressionSamples(rep(c("a", "b"), each = 6L)), 6L)
    expect_identical(integrationMinExpressionSamples(rep(c("a", "b"), each = 12L)), 12L)
})

test_that("KIT-349 (S6): the group means and the declared batch can be removed before training, and only when asked", {
    batch <- rep(1:6, 2L)
    fixture <- k349Fixture(batch = batch)
    object <- integrationViewsFromInputs(fixture$dirs)$object
    declared <- integrationDeclaredBatch(object, object@design_matrix, sort(unique(object@design_matrix$biological_sample), method = "radix"))
    expect_identical(unname(declared), as.character(batch))
    for (what in c("group_means", "group_means_and_batch")) {
        parameters <- integrationResolveMofaParameters(object, list(remove_before_training = what, min_expression = "none"))
        aligned <- integrationAlignViews(object, parameters)
        m <- aligned$views$proteomics
        a <- grepl("^A_", colnames(m))
        expect_lt(max(abs(rowMeans(m[, a, drop = FALSE]))), 1e-8)
        expect_lt(max(abs(rowMeans(m[, !a, drop = FALSE]))), 1e-8)
        expect_identical(integrationAlignViewsPartitioned(object, parameters, integrationObjectViewPages(object)), aligned)
    }
    both <- integrationAlignViews(object, integrationResolveMofaParameters(object, list(remove_before_training = "group_means_and_batch",
        min_expression = "none")))$views$proteomics
    expect_lt(max(abs(rowMeans(both[, c(1L, 7L)]))), 1e-8)
    # Off by default: the group difference is still in the values.
    plain <- integrationAlignViews(object, integrationResolveMofaParameters(object, list(min_expression = "none")))$views$transcriptomics
    expect_gt(max(abs(rowMeans(plain[, 7:12, drop = FALSE]))), 0.1)
    # No declared batch: the batch cannot be removed, and the refusal says why.
    plainFixture <- k349Fixture()
    plainObject <- integrationViewsFromInputs(plainFixture$dirs)$object
    expect_null(integrationDeclaredBatch(plainObject, plainObject@design_matrix, unique(plainObject@design_matrix$biological_sample)))
    expect_error(integrationAlignViews(plainObject, integrationResolveMofaParameters(plainObject,
        list(remove_before_training = "group_means_and_batch"))), class = "integration_parameters_invalid")
})

test_that("KIT-349 (S6): a within-group factor shared by two data sets is recovered with the option and not without it (MOFA2)", {
    skip_if_not(isTRUE(integrationMofaCapability()$available), "MOFA2 and mofapy2 are not available")
    n <- 20L
    group <- rep(c(0, 1), each = n / 2L)
    planted <- withr::with_seed(3491L, as.numeric(scale(stats::rnorm(n))))
    planted <- planted - ave(planted, group)
    views <- withr::with_seed(3492L, lapply(c(a = 1, b = 2), function(i) {
        w <- stats::rnorm(60L)
        x <- 3 * outer(stats::rnorm(60L), group - 0.5) + 1.5 * outer(w, planted) + matrix(stats::rnorm(60L * n, sd = 0.5), 60L, n)
        dimnames(x) <- list(sprintf("v%s_f%02d", i, 1:60), sprintf("S%02d", seq_len(n)))
        x
    }))
    fit <- function(v) integrationTrainMofa(v, list(scale_views = TRUE, center_groups = TRUE, num_factors = 3L,
        convergence_mode = "fast", maxiter = 2000L, seed = 349L, precision = "double"))
    without <- fit(views)
    expect_gt(abs(stats::cor(without$factors[, 1L], group)), 0.9)
    expect_lt(abs(stats::cor(without$factors[, 1L], planted)), 0.5)
    removed <- fit(lapply(views, function(x) integrationRemoveEffects(x, data.frame(group = factor(group), row.names = colnames(x)))))
    expect_gt(abs(stats::cor(removed$factors[, 1L], planted)), 0.9)
    expect_lt(abs(stats::cor(removed$factors[, 1L], group)), 0.3)
})

test_that("KIT-349 (S1, S2): a factor held by one sample is marked unsupported, a factor of the groups is supported", {
    n <- 12L
    samples <- sprintf("S%02d", seq_len(n))
    group <- rep(c(-1, 1), each = n / 2L)
    spike <- c(rep(0, 4L), 6, rep(0, n - 5L))
    x <- withr::with_seed(3493L, 3 * outer(stats::rnorm(40L), group) + outer(stats::rnorm(40L), spike) +
        matrix(stats::rnorm(40L * n, sd = 0.3), 40L, n))
    dimnames(x) <- list(sprintf("v:f%02d", 1:40), samples)
    calls <- 0L
    trainer <- function(views, options) {
        calls <<- calls + 1L
        m <- views[[1L]]
        s <- svd(t(m - rowMeans(m)), nu = 2L, nv = 2L)
        weights <- s$v
        dimnames(weights) <- list(rownames(m), c("Factor1", "Factor2"))
        factors <- s$u %*% diag(s$d[1:2])
        dimnames(factors) <- list(colnames(m), c("Factor1", "Factor2"))
        list(factors = factors, weights = list(v = weights))
    }
    aligned <- list(views = list(v = x), batch = NULL)
    fit <- trainer(aligned$views, list())
    calls <- 0L
    # The stand-in honours the refit's samples, so every refit succeeds (a real MOFA2 check is in the lane).
    support <- integrationSupport(aligned, fit, trainer, list(seed = 1L), "none")
    expect_identical(calls, n)
    expect_identical(support$unit, "sample")
    expect_identical(support$refits, n)
    expect_identical(support$table$status, c("supported", "not_supported"))
    expect_match(support$table$reason[[2L]], "single_sample")
    expect_identical(support$failed, 0L)
    expect_match(integrationSupportText(list(support = support)), "than 99% of factors do in normally distributed data of the same size", fixed = TRUE)
    expect_gt(support$table$largest_sample_share[[2L]], support$table$largest_sample_limit[[2L]])
    expect_lt(support$table$largest_sample_share[[1L]], support$table$largest_sample_limit[[1L]])
    expect_equal(support$table$largest_sample_limit[[1L]], integrationSampleShareLimit(n))
    expect_identical(support$rule$null_seed, INTEGRATION_SUPPORT_NULL_SEED)
    expect_identical(support$rule$null_draws, INTEGRATION_SUPPORT_NULL_DRAWS)
    expect_named(support$rule$sample_share_limits, as.character(n))
    expect_identical(support$table$largest_sample[[2L]], "S05")
    expect_gte(support$table$median_correlation[[1L]], INTEGRATION_SUPPORT_MIN_MEDIAN)
    expect_gte(support$table$lowest_correlation[[1L]], INTEGRATION_SUPPORT_MIN_LOWEST)
    # A declared batch is the unit left out only when it is safe (VAL-862); else the samples, and the reason is kept.
    groups <- rep(c("A", "B"), each = 6L)
    paired <- integrationLeaveOutUnits(samples, stats::setNames(rep(1:6, 2L), samples), groups)
    expect_identical(paired$unit, "batch")
    expect_length(paired$units, 6L)
    expect_identical(paired$batch_problem, "")
    two <- integrationLeaveOutUnits(samples, stats::setNames(rep(1:2, each = 6L), samples), groups)
    expect_identical(two$unit, "sample")
    expect_match(two$batch_problem, "only 2 batches (at least four are needed)", fixed = TRUE)
    one <- integrationLeaveOutUnits(samples, stats::setNames(rep(1L, 12L), samples), groups)
    expect_match(one$batch_problem, "only one batch (at least four are needed)", fixed = TRUE)
    following <- integrationLeaveOutUnits(samples, stats::setNames(rep(1:4, c(5, 1, 5, 1)), samples), groups)
    expect_identical(following$unit, "sample")
    expect_match(following$batch_problem, "more than a quarter of the samples (at least four batches are needed)", fixed = TRUE)
    losing <- integrationLeaveOutUnits(samples, stats::setNames(rep(1:6, c(3, 3, 2, 2, 1, 1)), samples), rep(c("A", "B"), c(10, 2)))
    expect_identical(losing$unit, "sample")
    expect_match(losing$batch_problem, "fewer than two samples")
    # A batch that holds a whole group (batch confounded with condition): leaving it out removes the group (R1).
    # (Four batches: at three, the share rule of VAL-913 would stop it first.)
    confounded <- integrationLeaveOutUnits(samples, stats::setNames(rep(1:4, each = 3L), samples), rep(c("A", "B", "C", "D"), each = 3L))
    expect_identical(confounded$unit, "sample")
    expect_match(confounded$batch_problem, "fewer than two samples")
    expect_identical(integrationLeaveOutUnits(samples, NULL)$batch_problem, "")
    # More than 24 units: ten folds that together leave out every sample once.
    many <- integrationLeaveOutUnits(sprintf("S%03d", 1:100), NULL)
    expect_length(many$units, INTEGRATION_SUPPORT_FOLDS)
    expect_identical(many$total, 100L)
    expect_identical(many$folds, INTEGRATION_SUPPORT_FOLDS)
    expect_setequal(unlist(many$units), sprintf("S%03d", 1:100))
    expect_identical(anyDuplicated(unlist(many$units)), 0L)
    expect_length(integrationLeaveOutUnits(sprintf("S%03d", 1:24), NULL)$units, 24L)
    # A trainer that gives no weights leaves the factors not assessed, and says how many refits failed.
    none <- integrationSupport(aligned, fit, function(views, options) list(factors = fit$factors), list(), "none")
    expect_true(all(none$table$status == "not_assessed"))
    expect_identical(none$failed, n)
    expect_true(all(none$table$reason == "refits_failed"))
    # Turned off: nothing is trained, every factor says why it is not assessed.
    calls <- 0L
    off <- integrationSupport(aligned, fit, trainer, list(seed = 1L), "none", enabled = FALSE)
    expect_identical(calls, 0L)
    expect_false(off$enabled)
    expect_identical(off$refits, 0L)
    expect_true(all(off$table$status == "not_assessed" & off$table$reason == "turned_off"))
    texts <- integrationGuiTexts()
    expect_identical(integrationSupportText(list(support = off), texts), texts[["support_not_assessed_turned_off"]])
    expect_match(texts[["support_not_assessed_turned_off"]], "turned off by the user", fixed = TRUE)
    expect_match(integrationResultsSupportTable(list(support = off), texts)[[6L]][[1L]], "turned off by the user", fixed = TRUE)
    # Fewer than four samples, and every refit failing, each give their own text.
    few <- integrationSupport(list(views = list(v = x[, 1:3]), batch = NULL), list(factors = fit$factors[1:3, ], weights = fit$weights),
        trainer, list(), "none")
    expect_identical(integrationSupportText(list(support = few), texts), texts[["support_not_assessed_too_few_samples"]])
    expect_identical(integrationSupportText(list(support = none), texts), texts[["support_not_assessed_refits_failed"]])
    expect_identical(integrationSupportText(list(support = NULL), texts), texts[["support_not_assessed"]])
})

test_that("KIT-349 (R2, VAL-863): the single-sample limit is the null 99th percentile of the largest share at the study's n", {
    # The auditor's reference values (centred normal values; 20,000 draws): 0.63 at 12, 0.48 at 20, 0.25 at 50, 0.14 at 100.
    cache <- new.env()
    for (case in list(c(12, 0.63), c(20, 0.48), c(50, 0.25), c(100, 0.14))) {
        limit <- integrationSampleShareLimit(case[[1L]], cache)
        expect_lt(abs(limit - case[[2L]]), 0.02, label = paste("limit at n", case[[1L]]))
        expect_identical(cache[[as.character(case[[1L]])]], limit)
    }
    # Fixed seed (repeatable), cached per n, and the random-number state untouched.
    before <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv())
    expect_identical(integrationSampleShareLimit(12), integrationSampleShareLimit(12))
    expect_identical(before, if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()))
    # F7: the generators are pinned, so another session `RNGkind` gives the same limit, and that kind comes back.
    reference <- integrationSampleShareLimit(12)
    withr::with_preserve_seed({
        RNGkind("Wichmann-Hill", "Box-Muller")
        expect_identical(integrationSampleShareLimit(12), reference)
        expect_identical(RNGkind(), c("Wichmann-Hill", "Box-Muller", "Rejection"))
        RNGkind("Mersenne-Twister", "Inversion")
    })
    # The share is the one the check reports: centred, largest square over the sum.
    expect_equal(integrationLargestShare(c(0, 0, 0, 6)), 0.75)
    expect_true(is.na(integrationLargestShare(c(1, 1, 1))))
})

test_that("KIT-349 (S3): R-squared with an exact permutation p, its arrangements and its floor", {
    group <- factor(rep(c("A", "B"), each = 6L))
    perfect <- integrationGroupPermutation(c(1:6, 11:16) + 0.1 * (1:12 %% 2), group)
    expect_identical(perfect$arrangements, 924L)
    expect_true(perfect$exact)
    expect_equal(perfect$floor, 2 / 924)
    expect_equal(perfect$p, 2 / 924)
    expect_gt(perfect$r2, 0.85)
    # The analysis of variance would report a far smaller number for the same values.
    anova_p <- stats::anova(stats::lm(c(1:6, 11:16) + 0.1 * (1:12 %% 2) ~ group))[["Pr(>F)"]][[1L]]
    expect_lt(anova_p, 1e-4)
    expect_gt(perfect$p, anova_p)
    # Three groups of 4, 4, 2: 10 over (4! 4! 2!) arrangements; equal-sized groups swap.
    three <- integrationGroupPermutation(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10), factor(rep(c("a", "b", "c"), c(4, 4, 2))))
    expect_identical(three$arrangements, 3150L)
    expect_equal(three$floor, 2 / 3150)
    # A non-extreme exact p against an independent enumeration (4 against 4, 70 arrangements).
    y4 <- c(1.0, 2.5, 3.1, 7.9, 4.2, 8.8, 9.1, 6.0)
    g4 <- factor(rep(c("a", "b"), each = 4L))
    r2_of <- function(a) {
        z <- ifelse(seq_along(y4) %in% a, "a", "b")
        1 - sum(stats::resid(stats::lm(y4 ~ z))^2) / sum((y4 - mean(y4))^2)
    }
    all_r2 <- apply(utils::combn(8L, 4L), 2L, r2_of)
    brute <- integrationGroupPermutation(y4, g4)
    expect_identical(brute$arrangements, 70L)
    expect_equal(brute$r2, r2_of(1:4))
    expect_equal(brute$p, mean(all_r2 >= r2_of(1:4) - 1e-12))
    expect_gt(brute$p, 0.05)
    # Too many arrangements: 10,000 seeded random ones, the floor 1 / 10,001, the random-number state untouched.
    big <- factor(rep(c("A", "B"), each = 20L))
    y <- withr::with_seed(3494L, stats::rnorm(40L)) + as.integer(big)
    before <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv())
    first <- integrationGroupPermutation(y, big)
    after <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv())
    expect_identical(before, after)
    expect_false(first$exact)
    expect_identical(first$arrangements, 10000L)
    expect_equal(first$floor, 1 / 10001)
    expect_identical(first, integrationGroupPermutation(y, big))
    expect_gte(first$p, first$floor)
    # The table: the default test is the permutation one, and the columns say what it rests on.
    values <- data.frame(biological_sample = sprintf("S%02d", 1:12), group = as.character(group),
        Factor1 = c(1:6, 11:16) + 0.1 * (1:12 %% 2), Factor2 = withr::with_seed(3495L, stats::rnorm(12L)), stringsAsFactors = FALSE)
    table <- integrationFactorAssociation(values, c("Factor1", "Factor2"))
    expect_identical(unique(table$test), "permutation")
    expect_equal(table$p_floor, rep(2 / 924, 2L))
    expect_identical(table$permutations, c(924, 924))
    expect_true(all(table$p_exact))
    expect_gte(min(table$p_value), 2 / 924)
    expect_identical(integrationResultsParameterSpec()$association_test$default, "permutation")
    anova <- integrationFactorAssociation(values, c("Factor1", "Factor2"), test = "anova")
    expect_lt(anova$p_value[[1L]], 1e-4)
    expect_true(all(is.na(anova$p_floor)))
})

test_that("KIT-349 (A1, A2): a data set summary saved before the new column still compares equal; the methods say the support check", {
    one <- data.frame(view = "p", features_model = 10L, stringsAsFactors = FALSE)
    table <- data.frame(a = 1)
    recorded <- list(factors = table, weights = table, variance_explained = table, variance_total = table, samples = table,
        view_summary = one)
    replayed <- utils::modifyList(recorded, list(view_summary = cbind(one, low_expression_dropped = 0L)))
    expect_true(integrationCompareModels(recorded, replayed)$equal)
    expect_false(integrationCompareModels(recorded, utils::modifyList(replayed, list(view_summary = data.frame(view = "p", features_model = 11L,
        low_expression_dropped = 0L, stringsAsFactors = FALSE))))$equal)
    texts <- integrationRecordTexts()
    expect_match(sprintf(texts[["methods_support"]], 12L, texts[["methods_support_sample"]], "0.80", "0.50"), "leaving out one sample", fixed = TRUE)
    expect_false(grepl("VAL-853", texts[["replay_min_expression_new_default"]], fixed = TRUE))
    expect_match(sprintf(texts[["methods_support"]], 12L, texts[["methods_support_sample"]], "0.80", "0.50"),
        "more of the factor than 99% of factors do in normally distributed data of the same size", fixed = TRUE)
    expect_match(texts[["methods_support_off"]], "turned off by the user", fixed = TRUE)
    expect_match(texts[["methods_min_expression"]], "set from the size of the smallest group", fixed = TRUE)
})

test_that("KIT-349 (S5): the share of each data set in the model is stated, with the cap", {
    value <- list(view_summary = data.frame(view = c("metabolomics_GCMS", "proteomics", "transcriptomics"),
        features_model = c(115L, 1000L, 1000L), stringsAsFactors = FALSE))
    balance <- integrationBalance(value, list(features_per_view = 1000L))
    expect_equal(balance$table$share_percent, 100 * c(115, 1000, 1000) / 2115)
    expect_match(balance$sentence, "metabolomics_GCMS 5%", fixed = TRUE)
    expect_match(balance$sentence, "at most 1000 features", fixed = TRUE)
    expect_match(balance$sentence, "not re-weighted", fixed = TRUE)
    # Without a feature selection there is no cap to quote.
    uncapped <- integrationBalance(value, list(features_per_view = 1000L, feature_selection = "none"))
    expect_false(grepl("at most", uncapped$sentence, fixed = TRUE))
    expect_match(uncapped$sentence, "All features are used", fixed = TRUE)
    # One group: the group means cannot be removed, said as a refusal.
    expect_error(integrationRemovalFactors(list(remove_before_training = "group_means"),
        list(kept = c("a", "b"), groups = list(a = "g", b = "g")), NULL), class = "integration_parameters_invalid")
})

test_that("KIT-349 (S9): protein and RNA fold changes are matched gene by gene, with a note when they disagree", {
    genes <- sprintf("g%02d", 1:30)
    lfc <- withr::with_seed(3496L, stats::rnorm(30L))
    build <- function(rna_lfc) {
        runs_p <- sprintf("p%02d", 1:6)
        runs_r <- sprintf("r%02d", 1:6)
        mk <- function(lfc, runs, ids) {
            m <- matrix(0, 30L, 6L, dimnames = list(ids, runs))
            m[, 4:6] <- lfc
            data.frame(feature_id = ids, m, check.names = FALSE)
        }
        object <- methods::new("IntegrationViewsData",
            views = list(proteomics = mk(lfc, runs_p, paste0("WP_", 1:30)), transcriptomics = mk(rna_lfc, runs_r, paste0("LT_", 1:30))),
            features = list(proteomics = data.frame(feature_id = paste0("WP_", 1:30), gene_names = genes, locus_tag = NA_character_,
                    stringsAsFactors = FALSE),
                transcriptomics = data.frame(feature_id = paste0("LT_", 1:30), GeneName = toupper(genes), display_name = genes,
                    stringsAsFactors = FALSE)),
            design_matrix = data.frame(), inputs = list(list(omic = "proteomics", views = "proteomics"),
                list(omic = "transcriptomics", views = "transcriptomics")))
        value <- list(view_summary = data.frame(view = c("proteomics", "transcriptomics")),
            samples = data.frame(biological_sample = sprintf("S%d", 1:6), group = rep(c("A", "B"), each = 3L),
                proteomics_runs = runs_p, transcriptomics_runs = runs_r, stringsAsFactors = FALSE))
        integrationConcordance(value, object)
    }
    agree <- build(lfc)
    expect_identical(agree$n, 30L)
    expect_equal(agree$pearson, 1)
    expect_false(agree$low)
    expect_identical(agree$groups, c("A", "B"))
    expect_equal(agree$table$lfc_protein, agree$table$lfc_rna)
    expect_length(integrationConcordanceText(agree), 1L)
    disagree <- build(-lfc)
    expect_true(disagree$low)
    expect_lt(disagree$pearson, INTEGRATION_CONCORDANCE_LOW)
    expect_length(integrationConcordanceText(disagree), 2L)
    expect_match(integrationConcordanceText(list(reason = "groups")), "exactly two groups")
})
