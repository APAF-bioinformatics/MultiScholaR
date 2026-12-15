# KIT-316 (VAL-559 item 3, VAL-562): the statistics of the diagnostics beside the RUV choice (R/func_ruv_diagnostics.R).
# Sequence A: T1 (scale), T2 (D1), T3 (D2), T4 (D3), T5 (D4), T6 (D5), rule L, and the function-level halves of T15
# (technical replicates) and T16 (size and deadline). Then T7 (D6 and D7) and T8 (D8). Predictions: docs/qa/workflow-execution/kit/kit-316/predictions.md.
# Every function called here is new, so on base (base + this file) each test fails because the function is absent,
# except the tests named "guard", which hold on both.

kit316Design <- function(group, batch = NULL) {
    design <- data.frame(Run = paste0("S", seq_along(group)), group = group, stringsAsFactors = FALSE)
    design$batch <- if (is.null(batch)) NA_character_ else batch
    design
}

# Simulator cell S8's layout: 4 + 2 against 2 + 4.
kit316S8 <- function() {
    list(group = rep(c("A", "B"), each = 6L), batch = c(rep("b1", 4L), rep("b2", 2L), rep("b1", 2L), rep("b2", 4L)))
}

kit316Names <- function(values) {
    dimnames(values) <- list(sprintf("F%04d", seq_len(nrow(values))), sprintf("s%02d", seq_len(ncol(values))))
    values
}

# Values = group means + loadings %*% t(w) + e. The patterns w are orthonormal and orthogonal to the groups; the rows of
# e are orthogonal to the groups and the patterns, its columns to the loadings. So, with the groups removed, pattern j
# is exactly w[, j] with singular value strengths[j], and feature i's share of pattern j is known.
kit316PatternFixture <- function(seed, group, patterns, strengths, features = 100L) {
    set.seed(seed)
    n <- length(group)
    x0 <- stats::model.matrix(~ group, data.frame(group = group))
    w <- qr.Q(qr(qr.resid(qr(x0), as.matrix(patterns))))
    k <- ncol(w)
    loadings <- qr.Q(qr(matrix(stats::rnorm(features * k), features, k))) %*% diag(strengths, k)
    e <- t(qr.resid(qr(cbind(x0, w)), t(matrix(stats::rnorm(features * n), features, n))))
    e <- qr.resid(qr(loadings), e)
    means <- matrix(stats::rnorm(features * ncol(x0)), features) %*% t(x0)
    list(values = kit316Names(means + loadings %*% t(w) + e), group = group, w = w, loadings = loadings, e = e)
}

# The estimate with the count set by hand, so that a test of the numbers computed from the counted patterns does not
# depend on what the permutation rule counts on the fixture.
kit316EstimateWithK <- function(values, group, k) {
    estimate <- estimateRuvFactorCount(values, group)
    estimate$k <- as.integer(k)
    estimate$components$counted <- estimate$components$component <= k
    estimate
}

kit316HandF <- function(y, labels) {
    observed <- !is.na(y)
    present <- unique(labels[observed])
    if (length(present) < length(unique(labels)) || sum(observed) - length(present) < 2L) return(NA_real_)
    stats::anova(stats::lm(y[observed] ~ labels[observed]))[["Pr(>F)"]][[1L]]
}

# ------------------------------------------------------------------------------------------------------------------
# T1: the diagnostic scale.
# ------------------------------------------------------------------------------------------------------------------

# KIT-327: D6's elements as KIT-316 defined them (the product's D6 also holds `design`, `design_values` and `limit`).
kit316D6 <- function(d6) d6[setdiff(names(d6), c("design", "design_values", "limit"))]

test_that("T1 log2 values: each sample's median is exactly 0 and a per-sample offset changes nothing", {
    set.seed(31601)
    x <- kit316Names(matrix(sample(seq(80, 240) / 8, 60 * 7, replace = TRUE), 60, 7))
    x[sample(length(x), 40)] <- NA_real_
    shifted <- sweep(x, 2L, c(0, 0.25, -1.5, 3, 0.75, -0.5, 2), "+")
    plain <- ruvDiagnosticScale(x, "log2_median")
    moved <- ruvDiagnosticScale(shifted, "log2_median")
    expect_identical(unname(apply(plain$values, 2L, stats::median, na.rm = TRUE)), rep(0, 7))
    expect_identical(moved$values, plain$values)
    expect_identical(plain$scale, "log2_median")
    expect_identical(plain$version, RUV_DIAGNOSTICS_SCALE_VERSION)
    expect_identical(plain$version, "1")
    group <- c("A", "A", "A", "A", "B", "B", "B")
    controls <- rownames(x)[1:15]
    expect_identical(ruvDiagD5(moved$values, group, controls), ruvDiagD5(plain$values, group, controls))
})

test_that("T1 raw intensities: the panel's log2 rule, then the medians; a per-sample factor changes nothing", {
    set.seed(31602)
    exponents <- matrix(sample(4:20, 50 * 6, replace = TRUE), 50, 6)
    raw <- kit316Names(2^exponents)
    raw[1, 1] <- 0
    raw[2, 3] <- -5
    raw[3, 2] <- NA_real_
    scaled <- ruvDiagnosticScale(raw, "raw_log2_median")
    expect_true(all(is.na(scaled$values[cbind(c(1, 2, 3), c(1, 3, 2))])))
    expect_identical(sum(is.na(scaled$values)), 3L)
    expect_equal(unname(apply(scaled$values, 2L, stats::median, na.rm = TRUE)), rep(0, 6), tolerance = 1e-12)
    multiplied <- sweep(raw, 2L, 2^c(0, 1, -2, 3, 5, -1), "*")
    expect_equal(ruvDiagnosticScale(multiplied, "raw_log2_median")$values, scaled$values, tolerance = 1e-12)
    expect_identical(scaled$offset, 0)
    # Above offset 0 the code path of the panel: a negative value is set to 0, then log2(x + offset).
    with_offset <- ruvDiagnosticScale(raw, "raw_log2_median", offset = 1)
    by_hand <- log2(pmax(raw, 0) + 1)
    by_hand <- sweep(by_hand, 2L, apply(by_hand, 2L, stats::median, na.rm = TRUE))
    expect_equal(with_offset$values, by_hand, tolerance = 1e-12)
    expect_identical(with_offset$offset, 1)
    expect_identical(sum(is.na(with_offset$values)), 1L)
})

test_that("T1 transcriptomics: the scale is the package's TMM log-CPM matrix, unchanged", {
    skip_if_not_installed("edgeR")
    set.seed(31603)
    counts <- matrix(stats::rpois(300 * 6, 60), 300, 6, dimnames = list(sprintf("G%03d", 1:300), sprintf("s%d", 1:6)))
    log_cpm <- trxTmmLogCpm(counts, factor(rep(c("A", "B"), each = 3)))$log_cpm_tmm
    scaled <- ruvDiagnosticScale(log_cpm, "tmm_log_cpm")
    expect_identical(scaled$values, log_cpm)
    expect_identical(scaled$scale, "tmm_log_cpm")
    expect_identical(scaled$version, RUV_DIAGNOSTICS_SCALE_VERSION)
})

test_that("every number is printed by one helper: one, two and three decimals, counts and seeds exact", {
    expect_identical(formatRuvDiagnosticNumber(0.62, "percent"), "62.0")
    expect_identical(formatRuvDiagnosticNumber(sqrt(9 / 8), "ratio"), "1.06")
    expect_identical(formatRuvDiagnosticNumber(0.4123, "correlation"), "0.412")
    expect_identical(formatRuvDiagnosticNumber(3812, "count"), "3,812")
    expect_identical(formatRuvDiagnosticNumber(20261118L, "seed"), "20261118")
})

# ------------------------------------------------------------------------------------------------------------------
# Rule L.
# ------------------------------------------------------------------------------------------------------------------

test_that("rule L counts the distinct arrangements up to renaming of the labels", {
    s8 <- kit316S8()
    expect_identical(ruvDiagArrangementCounts(s8$batch, s8$group), list(labelled = 225, distinct = 225))
    balanced <- rep(c("b1", "b2"), 6L)
    expect_identical(ruvDiagArrangementCounts(balanced, s8$group), list(labelled = 400, distinct = 200))
    all_samples <- function(n) rep("all", n)
    expect_identical(ruvDiagArrangementCounts(rep(c("A", "B"), each = 3L), all_samples(6L)), list(labelled = 20, distinct = 10))
    expect_identical(ruvDiagArrangementCounts(rep(c("A", "B"), each = 4L), all_samples(8L)), list(labelled = 70, distinct = 35))
    expect_identical(ruvDiagArrangementCounts(rep(c("A", "B"), each = 6L), all_samples(12L)), list(labelled = 924, distinct = 462))
    # 3 per group, 2 + 1 against 1 + 2: 9; seven batches of one sample in one group: every arrangement is a renaming.
    expect_identical(ruvDiagArrangementCounts(c("b1", "b1", "b2", "b1", "b2", "b2"), rep(c("A", "B"), each = 3L)),
        list(labelled = 9, distinct = 9))
    expect_identical(ruvDiagArrangementCounts(letters[1:7], all_samples(7L)), list(labelled = 5040, distinct = 1))
    expect_identical(nrow(ruvDiagEnumerateArrangements(s8$batch, s8$group)), 225L)
    enumerated <- ruvDiagEnumerateArrangements(rep(c("A", "B"), each = 4L), all_samples(8L))
    expect_identical(nrow(unique(enumerated)), 70L)
    expect_true(all(rowSums(enumerated == "A") == 4L))
})

test_that("rule L at 4 against 4: the level is the 34th of the 35 values, one arrangement is above it (K-37)", {
    x <- sqrt(c(2, 3, 5, 7, 11, 13, 17, 19))
    statistic <- function(labels) {
        first <- labels == labels[[1L]]
        c(value = abs(mean(x[first]) - mean(x[!first])))
    }
    labels <- rep(c("A", "B"), each = 4L)
    level <- ruvDiagLabelLevel(labels, NULL, statistic)
    with_first <- utils::combn(2:8, 3L)
    by_hand <- vapply(seq_len(ncol(with_first)), function(j) {
        first <- seq_len(8L) %in% c(1L, with_first[, j])
        abs(mean(x[first]) - mean(x[!first]))
    }, numeric(1))
    expect_length(by_hand, 35L)
    expect_identical(level$status, "ok")
    expect_identical(level$case, "enumerated")
    expect_identical(level$distinct, 35)
    expect_identical(level$labelled, 70)
    expect_equal(level$level[["value"]], sort(by_hand)[[34L]], tolerance = 1e-12)
    expect_identical(sum(by_hand > level$level[["value"]] + 1e-12), 1L)
    expect_false(isTRUE(all.equal(unname(stats::quantile(by_hand, 0.95)), sort(by_hand)[[34L]])))
    expect_equal(level$mean[["value"]], mean(by_hand), tolerance = 1e-12)
    expect_true(is.na(level$seed))
})

test_that("rule L: below 20 distinct arrangements no level; above 999 labelled ones 999 are drawn under the seed", {
    statistic <- function(labels) c(value = sum(which(labels == labels[[1L]])))
    few <- ruvDiagLabelLevel(rep(c("A", "B"), each = 3L), NULL, statistic)
    expect_identical(few$status, "too_few_arrangements")
    expect_identical(few$distinct, 10)
    expect_null(few$level)
    enumerated <- ruvDiagLabelLevel(rep(c("A", "B"), each = 6L), NULL, statistic)
    expect_identical(enumerated[c("status", "case", "distinct", "labelled")],
        list(status = "ok", case = "enumerated", distinct = 462, labelled = 924))
    set.seed(11)
    stream <- .Random.seed
    labels <- rep(c("A", "B"), each = 10L)
    drawn <- ruvDiagLabelLevel(labels, NULL, statistic)
    expect_identical(.Random.seed, stream)
    expect_identical(drawn$case, "drawn")
    expect_identical(drawn$draws, 999L)
    expect_identical(drawn$seed, RUV_DIAGNOSTICS_LABEL_SEED)
    expect_identical(drawn$labelled, 184756)
    expect_identical(ruvDiagLabelLevel(labels, NULL, statistic), drawn)
    expect_false(identical(ruvDiagLabelLevel(labels, NULL, statistic, seed = 5L)$mean, drawn$mean))
    replicates <- ruvDiagLabelLevel(labels, NULL, statistic, technical_replicates = TRUE)
    expect_identical(replicates$status, "technical_replicates")
    expect_null(replicates$level)
})

# ------------------------------------------------------------------------------------------------------------------
# T2: D1.
# ------------------------------------------------------------------------------------------------------------------

kit316D1 <- function(group, batch) {
    declaration <- omicBatchDeclaration(kit316Design(group, batch), "group")
    list(d1 = ruvDiagD1(group, batch, declaration), declaration = declaration)
}

test_that("T2 D1: the layout's cost is 1.00 balanced, sqrt(9/8) for 4 + 2 against 2 + 4, sqrt(1.8) for 5 + 1", {
    group <- rep(c("A", "B"), each = 6L)
    balanced <- kit316D1(group, rep(c("b1", "b2"), 6L))$d1
    expect_identical(balanced$status, "ok")
    expect_equal(balanced$pairs$overlap, 1, tolerance = 1e-12)
    s8 <- kit316D1(group, kit316S8()$batch)$d1
    expect_equal(s8$pairs$overlap, sqrt(9 / 8), tolerance = 1e-12)
    expect_identical(formatRuvDiagnosticNumber(s8$pairs$overlap, "ratio"), "1.06")
    expect_identical(s8$pairs$label, "B - A")
    expect_identical(s8$residual_df_without_batch, 10L)
    expect_identical(s8$residual_df, 9L)
    expect_identical(s8$counts[["A", "b1"]], 4L)
    expect_identical(s8$counts[["B", "b1"]], 2L)
    uneven <- kit316D1(group, c(rep("b1", 5L), "b2", "b1", rep("b2", 5L)))$d1
    expect_equal(uneven$pairs$overlap, sqrt(1.8), tolerance = 1e-12)
    three <- kit316D1(rep(c("A", "B", "C"), each = 4L), rep(c("b1", "b2"), 6L))$d1
    expect_identical(three$pairs$label, c("B - A", "C - A", "C - B"))
    expect_equal(three$pairs$overlap, rep(1, 3L), tolerance = 1e-12)
})

test_that("T2 D1 makes no statement for a design of one group, whatever class the helper returns for it", {
    # KIT-314 implementation audit IA-07: the helper returns a class for one group although there is no comparison.
    one <- kit316D1(rep("A", 6L), rep(c("b1", "b2"), 3L))
    expect_true(isTRUE(one$declaration$declared))
    expect_identical(one$d1$status, "no_group_contrast")
    expect_identical(one$d1$groups, 1L)
    expect_null(one$d1$class)
    expect_null(one$d1$pairs)
    expect_identical(ruvDiagnosticSentences("d1", one$d1, omicGuiRuvTexts("proteins")), character(0))
})

test_that("T2 D1 reads the helper's six fields and recomputes none of them", {
    group <- rep(c("A", "B"), each = 6L)
    cases <- list(
        estimable = kit316S8()$batch,
        nested = rep(c("b1", "b2", "b3", "b4"), each = 3L),
        equal_to_group = group,
        few = NULL)
    for (name in names(cases)) {
        case <- if (identical(name, "few")) {
            kit316D1(c("A", "A", "B", "B"), c("b1", "b2", "b1", "b3"))
        } else {
            kit316D1(group, cases[[name]])
        }
        fields <- c("class", "n_levels", "group_df_added", "residual_df")
        expect_identical(case$d1[fields], case$declaration[fields], info = name)
        unseparable <- paste(case$d1$pairs$group_a, case$d1$pairs$group_b)[!case$d1$pairs$separable]
        expect_identical(unseparable, paste(case$declaration$inestimable_pairs$group_a,
            case$declaration$inestimable_pairs$group_b), info = name)
        expect_true(all(is.na(case$d1$pairs$overlap[!case$d1$pairs$separable])), info = name)
    }
    expect_identical(kit316D1(group, cases$estimable)$d1$class, "estimable")
    expect_identical(kit316D1(group, cases$nested)$d1$class, "aliased")
    expect_true(kit316D1(c("A", "A", "B", "B"), c("b1", "b2", "b1", "b3"))$declaration$residual_df < 1L)
    # Values the helper could not have returned come back as given: D1 does not derive them again.
    declaration <- omicBatchDeclaration(kit316Design(group, kit316S8()$batch), "group")
    declaration$class <- "sentinel"
    declaration$n_levels <- 55L
    declaration$group_df_added <- 77L
    declaration$residual_df <- 99L
    declaration$inestimable_pairs <- data.frame(group_a = "A", group_b = "B")
    planted <- ruvDiagD1(group, kit316S8()$batch, declaration)
    expect_identical(planted[c("class", "n_levels", "group_df_added", "residual_df")],
        list(class = "sentinel", n_levels = 55L, group_df_added = 77L, residual_df = 99L))
    expect_false(planted$pairs$separable)
    expect_true(is.na(planted$pairs$overlap))
    undeclared <- kit316D1(group, rep("b1", 12L))$d1
    expect_identical(undeclared, list(status = "not_declared", n_levels = 1L))
})

# ------------------------------------------------------------------------------------------------------------------
# T3: D2.
# ------------------------------------------------------------------------------------------------------------------

test_that("T3 D2: the per-feature share, q and nu1 equal stats::lm fitted on each feature's own samples", {
    set.seed(31604)
    s8 <- kit316S8()
    values <- kit316Names(matrix(stats::rnorm(40 * 12), 40, 12))
    values[sample(length(values), 60)] <- NA_real_
    values[1, ] <- stats::rnorm(12)
    values[1, s8$batch == "b2"] <- NA_real_
    values[2, ] <- stats::rnorm(12)
    values[2, 1] <- NA_real_
    computed <- ruvDiagTermShare(values, s8$group, s8$batch)
    expected <- t(vapply(seq_len(nrow(values)), function(i) {
        observed <- !is.na(values[i, ])
        y <- values[i, observed]
        x0 <- outer(s8$group[observed], unique(s8$group[observed]), "==") * 1
        x1 <- cbind(x0, outer(s8$batch[observed], unique(s8$batch[observed]), "==") * 1)
        fit0 <- stats::lm(y ~ 0 + x0)
        fit1 <- stats::lm(y ~ 0 + x1)
        q <- fit1$rank - fit0$rank
        share <- if (q >= 1L && fit1$df.residual >= 2L) 1 - stats::deviance(fit1) / stats::deviance(fit0) else NA_real_
        c(q = q, nu0 = fit0$df.residual, nu1 = fit1$df.residual, share = share)
    }, numeric(4)))
    expect_identical(computed$q, as.integer(expected[, "q"]))
    expect_identical(computed$nu0, as.integer(expected[, "nu0"]))
    expect_identical(computed$nu1, as.integer(expected[, "nu1"]))
    expect_equal(computed$share, unname(expected[, "share"]), tolerance = 1e-10)
    # A feature measured in one batch only cannot be read (q = 0); one missing sample leaves q = 1 and nu1 = 8.
    expect_identical(computed$q[[1L]], 0L)
    expect_true(is.na(computed$share[[1L]]))
    expect_identical(c(computed$q[[2L]], computed$nu1[[2L]]), c(1L, 8L))
    expect_identical(computed$complete, unname(rowSums(is.na(values)) == 0L))
})

test_that("T3 D2 on complete features is the frozen scorer's definition, and the set level follows rule L", {
    set.seed(31605)
    s8 <- kit316S8()
    values <- kit316Names(matrix(stats::rnorm(30 * 12), 30, 12))
    values <- values + outer(stats::rnorm(30), as.numeric(s8$batch == "b2"))
    declaration <- omicBatchDeclaration(kit316Design(s8$group, s8$batch), "group")
    d2 <- ruvDiagD2(values, s8$group, s8$batch, declaration)
    x0 <- outer(s8$group, c("A", "B"), "==") * 1
    sharesFor <- function(labels) {
        rss1 <- colSums(as.matrix(stats::lm.fit(cbind(x0, as.numeric(labels == "b2")), t(values))$residuals)^2)
        1 - rss1 / colSums(as.matrix(stats::lm.fit(x0, t(values))$residuals)^2)
    }
    shares <- sharesFor(s8$batch)
    expect_identical(d2$status, "ok")
    expect_identical(c(d2$q, d2$nu1), c(1L, 9L))
    expect_identical(c(d2$features, d2$features_complete), c(30L, 30L))
    expect_equal(d2$chance_median, stats::qbeta(0.5, 1 / 2, 9 / 2), tolerance = 1e-12)
    expect_equal(d2$median, stats::median(shares), tolerance = 1e-10)
    point <- stats::qbeta(0.95, 1 / 2, 9 / 2)
    expect_equal(d2$share_above, mean(shares > point), tolerance = 1e-12)
    expect_identical(d2$share_above_complete, d2$share_above)
    expect_identical(sum(d2$bins), 30L)
    expect_false(d2$nested)
    # Rule L: 225 arrangements of the batch labels within the groups, all enumerated; the level is the 214th value.
    in_a <- utils::combn(6L, 2L)
    in_b <- utils::combn(6L, 4L)
    by_hand <- do.call(rbind, lapply(seq_len(ncol(in_a)), function(i) {
        t(vapply(seq_len(ncol(in_b)), function(j) {
            labels <- rep("b1", 12L)
            labels[c(in_a[, i], 6L + in_b[, j])] <- "b2"
            arranged <- sharesFor(labels)
            c(stats::median(arranged), mean(arranged > point))
        }, numeric(2)))
    }))
    expect_identical(nrow(by_hand), 225L)
    expect_identical(d2$level[c("status", "case", "distinct", "labelled")],
        list(status = "ok", case = "enumerated", distinct = 225, labelled = 225))
    expect_equal(d2$level$level[["median"]], sort(by_hand[, 1L])[[214L]], tolerance = 1e-10)
    expect_equal(d2$level$level[["share_above"]], sort(by_hand[, 2L])[[214L]], tolerance = 1e-12)
    expect_identical(ruvDiagD2(values, s8$group, s8$batch, declaration), d2)
    # Technical replicates (T15): the values, and no level.
    replicates <- ruvDiagD2(values, s8$group, s8$batch, declaration, technical_replicates = TRUE)
    expect_identical(replicates$median, d2$median)
    expect_identical(replicates$level$status, "technical_replicates")
    expect_null(replicates$level$level)
})

test_that("T3 D2: 3 against 3 has chance median 0.163 and no set level; nested batches are measured within groups", {
    set.seed(31606)
    group <- rep(c("A", "B"), each = 3L)
    batch <- c("b1", "b1", "b2", "b1", "b2", "b2")
    small <- ruvDiagD2(kit316Names(matrix(stats::rnorm(25 * 6), 25, 6)), group, batch,
        omicBatchDeclaration(kit316Design(group, batch), "group"))
    expect_identical(c(small$q, small$nu1), c(1L, 3L))
    expect_identical(round(small$chance_median, 3), 0.163)
    expect_identical(small$level$status, "too_few_arrangements")
    expect_identical(small$level$distinct, 9)
    expect_null(small$level$level)
    expect_true(is.finite(small$median))
    group <- rep(c("A", "B"), each = 6L)
    nested_batch <- rep(c("b1", "b2", "b3", "b4"), each = 3L)
    declaration <- omicBatchDeclaration(kit316Design(group, nested_batch), "group")
    expect_identical(declaration$class, "aliased")
    nested <- ruvDiagD2(kit316Names(matrix(stats::rnorm(25 * 12), 25, 12)), group, nested_batch, declaration)
    expect_identical(nested$status, "ok")
    expect_identical(c(nested$q, nested$nu1), c(2L, 8L))
    expect_true(nested$nested)
    expect_identical(nested$level[c("status", "case", "distinct", "labelled")],
        list(status = "ok", case = "enumerated", distinct = 100, labelled = 400))
})

test_that("T3 D2: a batch equal to the groups, a one-level batch and no batch are statuses without a number", {
    set.seed(31607)
    group <- rep(c("A", "B"), each = 6L)
    values <- kit316Names(matrix(stats::rnorm(25 * 12), 25, 12))
    d2For <- function(batch) ruvDiagD2(values, group, batch, omicBatchDeclaration(kit316Design(group, batch), "group"))
    expect_identical(d2For(group), list(status = "not_computable", reason_code = "same_as_groups"))
    expect_identical(d2For(rep("b1", 12L)), list(status = "not_computable", reason_code = "one_level"))
    expect_identical(d2For(rep(NA_character_, 12L)), list(status = "not_declared"))
})

# ------------------------------------------------------------------------------------------------------------------
# T4: D3.
# ------------------------------------------------------------------------------------------------------------------

test_that("T4 guard: without the new argument the estimate is sva::num.sv's with its own shuffles", {
    skip_if_not_installed("sva")
    set.seed(31608)
    group <- rep(c("A", "B"), each = 6L)
    values <- kit316Names(matrix(stats::rnorm(200 * 12), 200, 12) + outer(stats::rnorm(200), stats::rnorm(12)))
    values[sample(length(values), 30)] <- NA_real_
    complete <- unname(values[rowSums(is.na(values)) == 0L, , drop = FALSE])
    model <- stats::model.matrix(~ group, data.frame(group = group))
    estimate <- estimateRuvFactorCount(values, group)
    expect_identical(estimate$k, as.integer(sva::num.sv(complete, model, method = "be", B = 200, seed = 20261118L)))
    shares <- withr::with_seed(20261118L, permuteRuvResidualShares(complete, model, 200L, 20261118L),
        .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion", .rng_sample_kind = "Rejection")
    expect_identical(estimate$components$observed_share, shares$observed)
    expect_identical(estimate$null_shares, shares$null)
    expect_identical(estimate$removed, "groups")
    expect_identical(names(estimate), c("k", "rule", "seed", "permutations", "p_threshold", "features_used",
        "features_total", "samples", "groups", "components", "null_shares", "sva_version", "rng_kind", "rng_normal_kind",
        "rng_sample_kind", "removed", "technical_replicates_ignored"))
})

test_that("T4 D3: the count, shares, shuffle counts and seed are the estimate's own; the stream is untouched", {
    skip_if_not_installed("sva")
    set.seed(31609)
    group <- rep(c("A", "B"), each = 6L)
    values <- kit316Names(matrix(stats::rnorm(200 * 12), 200, 12) + 2 * outer(stats::rnorm(200), stats::rnorm(12)))
    values[sample(length(values), 30)] <- NA_real_
    direct <- estimateRuvFactorCount(values, group)
    set.seed(12)
    stream <- .Random.seed
    d3 <- ruvDiagD3(values, group)
    expect_identical(.Random.seed, stream)
    expect_identical(d3$status, "ok")
    expect_identical(d3$k, direct$k)
    expect_identical(d3$seed, 20261118L)
    expect_identical(d3$permutations, 200L)
    expect_identical(d3$rule_threshold, 20L)
    shown <- seq_len(min(5L, max(direct$k, 1L)))
    expect_identical(d3$patterns$pattern, shown)
    expect_identical(d3$patterns$share, direct$components$observed_share[shown])
    expect_identical(d3$patterns$shuffled_mean, direct$components$null_mean[shown])
    expect_identical(d3$patterns$reached, as.integer(round(200 * direct$components$p_value[shown])))
    expect_identical(d3$patterns$counted, direct$components$counted[shown])
    expect_identical(c(d3$features_used, d3$features_total, d3$samples), c(direct$features_used, 200L, 12L))
    expect_lt(d3$share_difference, 1e-10)
    expect_false(d3$saved_estimate)
    expect_identical(d3$estimate, direct)
    expect_identical(ruvDiagD3(values, group)[setdiff(names(d3), "internal")], d3[setdiff(names(d3), "internal")])
    # A saved estimate of the same matrix is read and no shuffle is repeated (T16).
    testthat::local_mocked_bindings(estimateRuvFactorCount = function(...) stop("the estimate was computed again"),
        .package = "MultiScholaR")
    saved <- ruvDiagD3(values, group, estimate = direct)
    expect_true(saved$saved_estimate)
    expect_identical(saved$patterns, d3$patterns)
    expect_identical(saved$noise, d3$noise)
})

test_that("T4 D3: the noise term of an exactly orthogonal pattern is sqrt((1 - R2) nu0 / nu1), per feature", {
    skip_if_not_installed("sva")
    group <- rep(c("A", "B"), each = 6L)
    fixture <- kit316PatternFixture(31610, group, c(1, -1, 2, 0, -2, 0, 1, 1, -1, 0, -1, 0), 60)
    estimate <- kit316EstimateWithK(fixture$values, group, 1L)
    d3 <- ruvDiagD3(fixture$values, group, estimate = estimate)
    expect_true(d3$saved_estimate)
    expect_identical(c(d3$k, d3$nu0, d3$nu1), c(1L, 10L, 9L))
    expect_equal(d3$patterns$share[[1L]], 60^2 / (60^2 + sum(fixture$e^2)), tolerance = 1e-10)
    r2 <- fixture$loadings[, 1L]^2 / (fixture$loadings[, 1L]^2 + rowSums(fixture$e^2))
    expect_equal(d3$noise, stats::median(sqrt((1 - r2) * 10 / 9)), tolerance = 1e-10)
    expect_equal(d3$noise_shuffled, sqrt((1 - mean(estimate$null_shares[, 1L])) * 10 / 9), tolerance = 1e-12)
    # The pattern itself is recovered: its scores are the planted vector up to sign.
    expect_equal(abs(sum(d3$internal$scores[, 1L] * fixture$w[, 1L])), 1, tolerance = 1e-10)
})

test_that("T4 D3: the previewed overlap is that of the RUV-III kernel's factors with all features as controls", {
    skip_if_not_installed("sva")
    skip_if_not_installed("ruv")
    group <- rep(c("A", "B"), each = 6L)
    fixture <- kit316PatternFixture(31611, group, matrix(stats::rnorm(24), 12, 2), c(60, 30))
    d3 <- ruvDiagD3(fixture$values, group, estimate = kit316EstimateWithK(fixture$values, group, 2L))
    indicators <- outer(group, c("A", "B"), "==") * 1
    dimnames(indicators) <- list(colnames(fixture$values), c("A", "B"))
    kernel <- computeOmicsRuvAssayFactors(fixture$values, indicators, 2L)
    expect_identical(kernel$status, "ok")
    x1 <- cbind(indicators, kernel$W)
    contrast <- c(-1, 1, 0, 0)
    expected <- sqrt(drop(t(contrast) %*% solve(crossprod(x1)) %*% contrast) / (1 / 6 + 1 / 6))
    expect_identical(d3$pairs$label, "B - A")
    expect_equal(d3$pairs$overlap, expected, tolerance = 1e-8)
    expect_gt(d3$pairs$overlap, 1)
})

test_that("T4 D3: a nested batch is removed through a full-rank basis; a batch that adds nothing is a status", {
    skip_if_not_installed("sva")
    set.seed(31612)
    group <- rep(c("A", "B"), each = 6L)
    values <- kit316Names(matrix(stats::rnorm(150 * 12), 150, 12) + outer(stats::rnorm(150), stats::rnorm(12)))
    nested <- rep(c("b1", "b2", "b3", "b4"), each = 3L)
    with_batch <- ruvDiagD3(values, group, additional_term = nested)
    expect_identical(with_batch$status, "ok")
    expect_identical(with_batch$nu0, 8L)
    expect_true(nrow(with_batch$estimate$components) %in% c(7L, 8L))
    expect_identical(with_batch$removed, "groups and the additional term")
    expect_null(with_batch$pairs)
    expect_lt(with_batch$share_difference, 1e-10)
    crossing <- ruvDiagD3(values, group, additional_term = kit316S8()$batch)
    expect_identical(c(crossing$status, as.character(crossing$nu0)), c("ok", "9"))
    equal <- ruvDiagD3(values, group, additional_term = group)
    expect_identical(equal$status, "not_computable")
    expect_identical(equal$reason_code, "ruv_factor_count_term_adds_nothing")
    three <- rep(c("A", "B", "C"), each = 4L)
    coarse <- ruvDiagD3(values, three, additional_term = ifelse(three == "C", "late", "early"))
    expect_identical(coarse$reason_code, "ruv_factor_count_term_adds_nothing")
    few <- ruvDiagD3(values[1:10, ], group)
    expect_identical(few$status, "not_computable")
    expect_identical(few$reason_code, "ruv_factor_count_too_few_features")
    expect_identical(names(few), c("status", "reason_code", "reason"))
})

# ------------------------------------------------------------------------------------------------------------------
# T5: D4.
# ------------------------------------------------------------------------------------------------------------------

test_that("T5 D4: a first pattern that is a batch contrast within groups gives 1.000, and the level is rule L's", {
    skip_if_not_installed("sva")
    s8 <- kit316S8()
    fixture <- kit316PatternFixture(31613, s8$group, as.numeric(s8$batch == "b2"), 60)
    d3 <- ruvDiagD3(fixture$values, s8$group, estimate = kit316EstimateWithK(fixture$values, s8$group, 1L))
    constant <- rep(c("x", "y"), each = 6L)
    d4 <- ruvDiagD4(d3, s8$group, list(batch = s8$batch, factor1 = constant), colnames(fixture$values))
    expect_identical(d4$patterns, 2L)
    expect_identical(d4$samples, colnames(fixture$values))
    expect_identical(dim(d4$scores), c(12L, 2L))
    batch <- d4$columns$batch
    expect_identical(batch$status, "ok")
    expect_identical(formatRuvDiagnosticNumber(batch$shares[[1L]], "correlation"), "1.000")
    expect_equal(batch$shares[[1L]], 1, tolerance = 1e-10)
    expect_equal(batch$largest, max(batch$shares), tolerance = 1e-12)
    # A column that is constant within every group is not computable.
    expect_identical(d4$columns$factor1, list(status = "not_computable", reason_code = "constant_within_groups"))
    # The level: the largest share over the shown patterns, over the 225 arrangements within the groups.
    in_a <- utils::combn(6L, 2L)
    in_b <- utils::combn(6L, 4L)
    by_hand <- unlist(lapply(seq_len(ncol(in_a)), function(i) {
        vapply(seq_len(ncol(in_b)), function(j) {
            labels <- rep("b1", 12L)
            labels[c(in_a[, i], 6L + in_b[, j])] <- "b2"
            fit <- stats::lm(d4$scores ~ s8$group + labels)
            max(1 - colSums(stats::residuals(fit)^2) / colSums(stats::residuals(stats::lm(d4$scores ~ s8$group))^2))
        }, numeric(1))
    }))
    expect_identical(batch$level[c("status", "case", "distinct", "labelled")],
        list(status = "ok", case = "enumerated", distinct = 225, labelled = 225))
    expect_equal(batch$level$level[["largest"]], sort(by_hand)[[214L]], tolerance = 1e-8)
    replicates <- ruvDiagD4(d3, s8$group, list(batch = s8$batch), colnames(fixture$values), technical_replicates = TRUE)
    expect_equal(replicates$columns$batch$shares, batch$shares, tolerance = 1e-12)
    expect_identical(replicates$columns$batch$level$status, "technical_replicates")
})

test_that("T5 D4: 3 per group with a 2 + 1 layout has 9 arrangements and no level", {
    skip_if_not_installed("sva")
    set.seed(31614)
    design <- kit316Design(rep(c("A", "B"), each = 3L), c("b1", "b1", "b2", "b1", "b2", "b2"))
    design$factor1 <- rep(c("x", "y"), each = 3L)
    values <- kit316Names(matrix(stats::rnorm(80 * 6), 80, 6))
    shuffle <- computeRuvDiagnostics(values, design, "group", part = "shuffle")
    expect_identical(names(shuffle), c("d3", "d3_batch", "d4"))
    expect_identical(shuffle$d3$status, "ok")
    expect_null(shuffle$d3$internal)
    expect_identical(shuffle$d3_batch$status, "ok")
    expect_identical(shuffle$d3_batch$nu0, 3L)
    expect_identical(shuffle$d4$columns$batch$status, "ok")
    expect_identical(shuffle$d4$columns$batch$level$status, "too_few_arrangements")
    expect_identical(shuffle$d4$columns$batch$level$distinct, 9)
    expect_null(shuffle$d4$columns$batch$level$level)
    expect_identical(shuffle$d4$columns$factor1$status, "not_computable")
    expect_identical(names(shuffle$d4$columns), c("batch", "factor1"))
})

# ------------------------------------------------------------------------------------------------------------------
# T6: D5.
# ------------------------------------------------------------------------------------------------------------------

test_that("T6 D5: count, share and median shift of controls with a planted group shift, and the 4 against 4 level", {
    set.seed(31615)
    group <- rep(c("A", "B"), each = 4L)
    values <- kit316Names(matrix(stats::rnorm(40 * 8, sd = 0.3), 40, 8))
    controls <- rownames(values)[1:12]
    values[1:8, 5:8] <- values[1:8, 5:8] + 1
    values[2, 1] <- NA_real_
    values[9, 6] <- NA_real_
    values[10, 1:4] <- NA_real_
    d5 <- ruvDiagD5(values, group, c(controls, "absent"))
    p <- vapply(1:12, function(i) kit316HandF(values[i, ], group), numeric(1))
    usable <- !is.na(p)
    shift <- vapply(1:12, function(i) mean(values[i, 5:8], na.rm = TRUE) - mean(values[i, 1:4], na.rm = TRUE), numeric(1))
    expect_identical(d5$status, "ok")
    expect_identical(c(d5$listed, d5$found, d5$usable), c(13L, 12L, 11L))
    expect_identical(sum(usable), 11L)
    expect_identical(d5$below, sum(p[usable] < 0.05))
    expect_gte(d5$below, 6L)
    expect_equal(d5$share, mean(p[usable] < 0.05), tolerance = 1e-12)
    expect_identical(d5$pairs$label, "B - A")
    expect_equal(d5$pairs$median_difference, stats::median(shift[usable]), tolerance = 1e-10)
    expect_null(d5$bins)
    # 35 distinct arrangements, enumerated: the level is the 34th smallest of the 35 shares.
    with_first <- utils::combn(2:8, 3L)
    by_hand <- vapply(seq_len(ncol(with_first)), function(j) {
        labels <- ifelse(seq_len(8L) %in% c(1L, with_first[, j]), "A", "B")
        arranged <- vapply(1:12, function(i) kit316HandF(values[i, ], labels), numeric(1))
        mean(arranged[!is.na(arranged)] < 0.05)
    }, numeric(1))
    expect_identical(d5$level[c("status", "case", "distinct", "labelled")],
        list(status = "ok", case = "enumerated", distinct = 35, labelled = 70))
    expect_equal(d5$level$level[["share"]], sort(by_hand)[[34L]], tolerance = 1e-12)
    expect_equal(d5$level$mean[["share"]], mean(by_hand), tolerance = 1e-12)
    replicates <- ruvDiagD5(values, group, controls, technical_replicates = TRUE)
    expect_identical(replicates$below, d5$below)
    expect_identical(replicates$level$status, "technical_replicates")
})

test_that("T6 D5: 3 against 3 has no level, 6 against 6 is enumerated, 20 usable controls give the histogram", {
    set.seed(31616)
    small <- ruvDiagD5(kit316Names(matrix(stats::rnorm(30 * 6), 30, 6)), rep(c("A", "B"), each = 3L), sprintf("F%04d", 1:10))
    expect_identical(small$level$status, "too_few_arrangements")
    expect_identical(small$level$distinct, 10)
    expect_null(small$level$level)
    expect_identical(small$usable, 10L)
    values <- kit316Names(matrix(stats::rnorm(60 * 12), 60, 12))
    group <- rep(c("A", "B"), each = 6L)
    many <- ruvDiagD5(values, group, sprintf("F%04d", 1:25))
    expect_identical(many$level[c("status", "case", "distinct", "labelled")],
        list(status = "ok", case = "enumerated", distinct = 462, labelled = 924))
    expect_length(many$bins, 20L)
    expect_identical(sum(many$bins), 25L)
    nineteen <- ruvDiagD5(values, group, sprintf("F%04d", 1:19))
    expect_null(nineteen$bins)
    expect_identical(c(nineteen$found, nineteen$usable), c(19L, 19L))
    expect_identical(ruvDiagD5(values, group, NULL), list(status = "no_list"))
    expect_identical(ruvDiagD5(values, group, character(0)), list(status = "no_list"))
    expect_identical(ruvDiagD5(values, group, c("x", "y")), list(status = "no_control_in_data", listed = 2L, found = 0L))
})

# ------------------------------------------------------------------------------------------------------------------
# One assay, one stage (the cheap and the shuffle part); T16 at the level of the function.
# ------------------------------------------------------------------------------------------------------------------

test_that("the cheap part holds D1, D2 and D5 and leaves out the samples without a group", {
    set.seed(31617)
    s8 <- kit316S8()
    values <- kit316Names(matrix(stats::rnorm(40 * 13), 40, 13))
    design <- kit316Design(c(s8$group, NA), c(s8$batch, "b1"))
    cheap <- computeRuvDiagnostics(values, design, "group", part = "cheap", control_ids = rownames(values)[1:6])
    expect_identical(names(cheap), c("d1", "d2", "d5"))
    kept <- values[, 1:12]
    declaration <- omicBatchDeclaration(design, "group")
    expect_identical(cheap$d1, ruvDiagD1(s8$group, s8$batch, declaration))
    expect_identical(cheap$d2, ruvDiagD2(kept, s8$group, s8$batch, declaration))
    expect_identical(cheap$d5, ruvDiagD5(kept, s8$group, rownames(values)[1:6]))
    no_batch <- computeRuvDiagnostics(kept, kit316Design(s8$group), "group", part = "cheap")
    expect_identical(no_batch$d1$status, "not_declared")
    expect_identical(no_batch$d2$status, "not_declared")
    expect_identical(no_batch$d5$status, "no_list")
})

test_that("T16 a data set above the size constant is not computed automatically, and is computed on request", {
    skip_if_not_installed("sva")
    set.seed(31618)
    s8 <- kit316S8()
    # the constant as lowered by the measured timing (audit I-05, VAL-637): 30 features by 1,300 samples is 5.07e7, above
    # it (and below the earlier 2e8, so this fails on a head with the earlier constant)
    expect_identical(RUV_DIAGNOSTICS_AUTO_SIZE, 1e7)
    wide <- matrix(stats::rnorm(30 * 1300), 30, 1300)
    large <- computeRuvDiagnostics(wide, kit316Design(rep(c("A", "B"), 650L)), "group", part = "shuffle")
    expect_identical(large$d3, list(status = "not_computed_size", features_complete = 30L, samples = 1300L))
    expect_identical(large$d4$status, "not_computed_size")
    expect_null(large$d3_batch)
    testthat::local_mocked_bindings(RUV_DIAGNOSTICS_AUTO_SIZE = 1, .package = "MultiScholaR")
    values <- kit316Names(matrix(stats::rnorm(60 * 12), 60, 12))
    design <- kit316Design(s8$group, s8$batch)
    automatic <- computeRuvDiagnostics(values, design, "group", part = "shuffle")
    expect_identical(c(automatic$d3$status, automatic$d3_batch$status, automatic$d4$status), rep("not_computed_size", 3L))
    requested <- computeRuvDiagnostics(values, design, "group", part = "shuffle", requested = TRUE)
    expect_identical(c(requested$d3$status, requested$d3_batch$status, requested$d4$status), rep("ok", 3L))
    # With the run's saved estimate the after stage shows D3 and D4 at any size; the batch variant waits for a request.
    saved <- computeRuvDiagnostics(values, design, "group", part = "shuffle", estimate = estimateRuvFactorCount(values, s8$group))
    expect_identical(c(saved$d3$status, saved$d3_batch$status, saved$d4$status), c("ok", "not_computed_size", "ok"))
    expect_true(saved$d3$saved_estimate)
})

test_that("T16 a forced timeout gives the timeout status for the whole shuffle request, never an error", {
    skip_if_not_installed("sva")
    set.seed(31619)
    s8 <- kit316S8()
    values <- kit316Names(matrix(stats::rnorm(600 * 12), 600, 12))
    design <- kit316Design(s8$group, s8$batch)
    timed_out <- computeRuvDiagnostics(values, design, "group", part = "shuffle", deadline = 0.001)
    status <- list(status = "timed_out", seconds = 0.001)
    expect_identical(timed_out, list(d3 = status, d3_batch = status, d4 = status))
    withr::local_options(MultiScholaR.ruv_diagnostics_deadline = 0.002)
    by_option <- computeRuvDiagnostics(values, design, "group", part = "shuffle")
    expect_identical(by_option$d3, list(status = "timed_out", seconds = 0.002))
    # A request by the analyst has no automatic deadline, and an error that is not a timeout is still an error.
    expect_identical(computeRuvDiagnostics(values, design, "group", part = "shuffle", requested = TRUE)$d3$status, "ok")
    expect_error(ruvDiagWithDeadline(function() stop("another failure"), 60), "another failure")
    expect_identical(ruvDiagWithDeadline(function() 7, NULL), 7)
})

# ------------------------------------------------------------------------------------------------------------------
# T7: D7, the effect on each comparison (the D6 half of T7 waits for KIT-313 on the base).
# ------------------------------------------------------------------------------------------------------------------

# The comparison "B - A" of one feature fitted by stats::lm on its own samples: the estimate, the residual standard
# deviation and the unscaled standard error, without and with further model columns.
kit316LmComparison <- function(y, group, group_a, group_b, terms = NULL) {
    observed <- !is.na(y)
    x <- outer(group, sort(unique(group)), "==") * 1
    colnames(x) <- sort(unique(group))
    contrast <- (colnames(x) == group_b) - (colnames(x) == group_a)
    if (!is.null(terms)) {
        contrast <- c(contrast, numeric(ncol(terms)))
        x <- cbind(x, terms)
    }
    fit <- summary(stats::lm(y[observed] ~ 0 + x[observed, , drop = FALSE]))
    list(estimate = sum(contrast * fit$coefficients[, "Estimate"]), sigma = fit$sigma,
        unscaled = sqrt(drop(t(contrast) %*% fit$cov.unscaled %*% contrast)))
}

test_that("T7 D7: the overlap of a feature with missing samples is exact, 1.4142 where contrasts.fit gives 1.2247 (K-01)", {
    skip_if_not_installed("limma")
    set.seed(31621)
    group <- rep(c("A", "B"), each = 3L)
    w <- matrix(c(1, 0, -1, 1, 0, -1), ncol = 1L)
    values <- kit316Names(matrix(stats::rnorm(6 * 6), 6, 6))
    values[4:6, 3:4] <- NA_real_
    fits <- ruvDiagD7Fits(values, group, w)
    expect_identical(fits$q, 1L)
    expect_identical(fits$pairs$label, "B - A")
    expect_true(all(fits$both))
    expect_equal(fits$overlap[1:3, 1L], rep(1, 3), tolerance = 1e-10)
    expect_equal(fits$overlap[4:6, 1L], rep(sqrt(2), 3), tolerance = 1e-10)
    by_lm <- vapply(4:6, function(i) {
        kit316LmComparison(values[i, ], group, "A", "B", w)$unscaled / kit316LmComparison(values[i, ], group, "A", "B")$unscaled
    }, numeric(1))
    expect_equal(fits$overlap[4:6, 1L], by_lm, tolerance = 1e-10)
    # limma::contrasts.fit on the fit with the factor: the approximation an implementation must not use.
    design <- cbind(A = (group == "A") * 1, B = (group == "B") * 1, term1 = w[, 1L])
    contrast <- matrix(c(-1, 1, 0), dimnames = list(colnames(design), "B - A"))
    approximate <- suppressWarnings(limma::contrasts.fit(limma::lmFit(values, design), contrast))$stdev.unscaled[4:6, 1L] /
        limma::contrasts.fit(limma::lmFit(values, design[, 1:2]), contrast[1:2, , drop = FALSE])$stdev.unscaled[4:6, 1L]
    expect_equal(unname(approximate), rep(sqrt(1.5), 3), tolerance = 1e-10)
    expect_true(all(abs(fits$overlap[4:6, 1L] - approximate) > 0.18))
})

test_that("T7 D7: a feature whose own samples alias the factor with the comparison can no longer be compared", {
    skip_if_not_installed("limma")
    set.seed(31622)
    group <- rep(c("A", "B"), each = 4L)
    w <- matrix(c(1, 1, -1, -1, 1, 1, -1, -1), ncol = 1L)
    values <- kit316Names(matrix(stats::rnorm(5 * 8), 5, 8))
    values[5, 3:6] <- NA_real_
    fits <- ruvDiagD7Fits(values, group, w)
    expect_identical(fits$tested0[, 1L], rep(TRUE, 5))
    expect_identical(fits$tested1[, 1L], c(TRUE, TRUE, TRUE, TRUE, FALSE))
    expect_true(is.na(fits$overlap[5, 1L]))
    d7 <- ruvDiagD7(values, group, w, random_reference = FALSE)
    expect_identical(d7$status, "ok")
    expect_identical(c(d7$pairs$features, d7$pairs$lost), c(4L, 1L))
    expect_equal(d7$pairs$overlap, 1, tolerance = 1e-10)
    expect_identical(c(d7$pairs$with_missing, d7$pairs$pair_missing), c(0L, 0L))
    expect_true(is.na(d7$pairs$reference))
    expect_null(d7$reference)
})

test_that("T7 D7: per feature the product is the ratio of the two fits' unmoderated standard errors (K-02)", {
    skip_if_not_installed("limma")
    set.seed(31623)
    group <- rep(c("A", "B", "C"), each = 5L)
    w <- cbind(stats::rnorm(15) + 0.8 * (group == "B"), stats::rnorm(15) - 0.8 * (group == "C"))
    values <- kit316Names(matrix(stats::rnorm(40 * 15), 40, 15) + matrix(stats::rnorm(80), 40, 2) %*% t(w))
    # At most one missing sample per group, so that every pair stays comparable and 7 or more residual df are left.
    for (feature in 11:40) {
        for (members in split(1:15, group)) if (stats::runif(1) < 0.6) values[feature, sample(members, 1L)] <- NA_real_
    }
    fits <- ruvDiagD7Fits(values, group, w)
    pairs <- fits$pairs
    expect_identical(pairs$label, c("B - A", "C - A", "C - B"))
    expect_true(all(fits$both))
    by_lm <- lapply(seq_len(nrow(pairs)), function(pair) {
        t(vapply(seq_len(nrow(values)), function(i) {
            without <- kit316LmComparison(values[i, ], group, pairs$group_a[[pair]], pairs$group_b[[pair]])
            with <- kit316LmComparison(values[i, ], group, pairs$group_a[[pair]], pairs$group_b[[pair]], w)
            c(noise = with$sigma / without$sigma, overlap = with$unscaled / without$unscaled,
                product = (with$sigma * with$unscaled) / (without$sigma * without$unscaled),
                difference = with$estimate - without$estimate)
        }, numeric(4)))
    })
    for (pair in seq_len(nrow(pairs))) {
        expect_equal(fits$noise, by_lm[[pair]][, "noise"], tolerance = 1e-10)
        expect_equal(fits$overlap[, pair], by_lm[[pair]][, "overlap"], tolerance = 1e-10)
        expect_equal(fits$product[, pair], by_lm[[pair]][, "product"], tolerance = 1e-10)
        expect_equal(fits$difference[, pair], by_lm[[pair]][, "difference"], tolerance = 1e-10)
    }
    # The printed numbers are medians and counts of those per-feature values, counted here by hand.
    d7 <- ruvDiagD7(values, group, w, noise_shuffled = 0.93, amount = 0.25)
    incomplete <- rowSums(is.na(values)) > 0L
    expect_identical(d7$status, "ok")
    expect_identical(c(d7$q, d7$features), c(2L, 40L))
    expect_identical(c(d7$amount, d7$noise_shuffled), c(0.25, 0.93))
    expect_equal(d7$noise, stats::median(by_lm[[1L]][, "noise"]), tolerance = 1e-10)
    for (pair in seq_len(nrow(pairs))) {
        overlap <- by_lm[[pair]][, "overlap"]
        in_pair <- rowSums(is.na(values[, group %in% c(pairs$group_a[[pair]], pairs$group_b[[pair]])])) > 0L
        expect_equal(d7$pairs$overlap[[pair]], stats::median(overlap), tolerance = 1e-10)
        expect_equal(d7$pairs$product[[pair]], stats::median(by_lm[[pair]][, "product"]), tolerance = 1e-10)
        expect_identical(unlist(d7$pairs[pair, c("features", "above_2", "above_5", "above_10", "lost")], use.names = FALSE),
            c(40L, sum(overlap > 2), sum(overlap > 5), sum(overlap > 10), 0L))
        expect_identical(d7$pairs$moved[[pair]], sum(abs(by_lm[[pair]][, "difference"]) > 0.25))
        expect_identical(unlist(d7$pairs[pair, c("with_missing", "with_missing_above_5", "pair_missing",
            "pair_missing_above_5")], use.names = FALSE),
            c(sum(incomplete), sum(overlap[incomplete] > 5), sum(in_pair), sum(overlap[in_pair] > 5)))
    }
    expect_gt(sum(d7$pairs$moved), 0L)
    expect_lt(sum(d7$pairs$moved), 120L)
    expect_identical(ruvDiagD7(values, group, w)$amount, 1)
})

test_that("T7 D7: two groups and one factor with correlation r give 1 / sqrt(1 - r^2); the reference is 2,000 random sets", {
    skip_if_not_installed("limma")
    set.seed(31624)
    group <- rep(c("A", "B"), each = 6L)
    indicator <- (group == "B") * 1
    w <- matrix(stats::rnorm(12) + 0.9 * indicator, ncol = 1L)
    values <- kit316Names(matrix(stats::rnorm(30 * 12), 30, 12))
    stream <- .Random.seed
    d7 <- ruvDiagD7(values, group, w)
    expect_identical(.Random.seed, stream)
    expect_equal(d7$pairs$overlap, 1 / sqrt(1 - stats::cor(w[, 1L], indicator)^2), tolerance = 1e-10)
    expect_identical(c(d7$pairs$lost, d7$pairs$features), c(0L, 30L))
    expect_identical(d7$reference, list(seed = 20261204L, draws = 2000L, level = 0.95))
    # The reference by hand: the same 2,000 draws, each read by the closed form for two groups (R squared of the group
    # indicator on the drawn factors).
    by_hand <- function(q) {
        withr::with_seed(20261204L, vapply(seq_len(2000L), function(draw) {
            drawn <- matrix(stats::rnorm(12 * q), 12, q)
            1 / sqrt(1 - summary(stats::lm(indicator ~ drawn))$r.squared)
        }, numeric(1)), .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion", .rng_sample_kind = "Rejection")
    }
    expect_equal(d7$pairs$reference, unname(stats::quantile(by_hand(1L), 0.95, type = 7)), tolerance = 1e-10)
    expect_equal(ruvDiagOverlapReference(group, 3L), unname(stats::quantile(by_hand(3L), 0.95, type = 7)), tolerance = 1e-10)
    expect_gt(ruvDiagOverlapReference(group, 3L), d7$pairs$reference)
    expect_identical(ruvDiagOverlapReference(group, 10L), NA_real_)
})

test_that("T7 D7: statuses for a legacy option, technical replicates and terms that add nothing; batch terms equal D1", {
    skip_if_not_installed("limma")
    set.seed(31625)
    s8 <- kit316S8()
    values <- kit316Names(matrix(stats::rnorm(20 * 12), 20, 12))
    batch_terms <- outer(s8$batch, c("b1", "b2"), "==") * 1
    expect_identical(ruvDiagD7(values, s8$group, batch_terms, legacy = TRUE), list(status = "legacy_option"))
    expect_identical(ruvDiagD7(values, s8$group, batch_terms, technical_replicates = TRUE), list(status = "technical_replicates"))
    expect_identical(ruvDiagD7(values, s8$group, NULL), list(status = "no_terms"))
    expect_identical(ruvDiagD7(values, s8$group, outer(s8$group, c("A", "B"), "==") * 1),
        list(status = "not_computable", reason_code = "terms_add_nothing"))
    expect_identical(ruvDiagD7(values, rep("A", 12L), batch_terms), list(status = "not_computable", reason_code = "one_group"))
    # On features measured in every sample the overlap of the batch in the model is D1's factor, sqrt(9/8) for S8.
    d7 <- ruvDiagD7(values, s8$group, batch_terms, random_reference = FALSE)
    d1 <- kit316D1(s8$group, s8$batch)$d1
    expect_identical(d7$q, 1L)
    expect_equal(d7$pairs$overlap, d1$pairs$overlap, tolerance = 1e-10)
    expect_equal(d7$pairs$overlap, sqrt(9 / 8), tolerance = 1e-10)
})

test_that("T7 after a run of a batch design D7 describes the batch in the model, with the factors where there are any, and D6 the factors alone", {
    skip_if_not_installed("limma")
    set.seed(31633)
    s8 <- kit316S8()
    values <- kit316Names(matrix(stats::rnorm(40 * 12), 40, 12))
    values[1:5, 3L] <- NA_real_
    design <- kit316Design(s8$group, s8$batch)
    indicators <- ruvDiagIndicators(s8$batch)
    d1 <- kit316D1(s8$group, s8$batch)$d1
    run <- list(legacy = FALSE, terms = NULL, test_values = values, all_features = FALSE, batch_in_model = TRUE)
    # `batch_in_model`: no factor, so nothing for D6; D7 is the two fits with the batch's columns as the terms
    alone <- computeRuvDiagnosticsOfRun("cheap", run, design, "group")
    expect_identical(alone$d6, list(status = "no_terms"))
    by_hand <- ruvDiagD7(values, s8$group, indicators, random_reference = FALSE)
    expect_identical(alone$d7$status, "ok")
    expect_identical(alone$d7[c("q", "batch_in_model", "k")], list(q = 1L, batch_in_model = TRUE, k = 0L))
    expect_equal(alone$d7$pairs[names(by_hand$pairs)], by_hand$pairs, tolerance = 1e-12)
    expect_equal(alone$d7$noise, by_hand$noise, tolerance = 1e-12)
    # a batch term has no random-factor reference and no shuffled-data noise value: its reference is the layout's number
    expect_true(all(is.na(alone$d7$pairs$reference)))
    expect_null(alone$d7$reference)
    expect_true(is.na(alone$d7$noise_shuffled))
    expect_equal(alone$d7$pairs$layout, d1$pairs$overlap, tolerance = 1e-12)
    # T7: on features measured in every sample the overlap of `batch_in_model` equals D1's factor
    complete <- computeRuvDiagnosticsOfRun("cheap", utils::modifyList(run, list(test_values = values[6:40, ])), design, "group")
    expect_equal(complete$d7$pairs$overlap, d1$pairs$overlap, tolerance = 1e-10)
    expect_identical(formatRuvDiagnosticNumber(complete$d7$pairs$overlap, "ratio"), "1.06")
    # `groups_all_features_batch`: D6 reads the estimated factor alone; D7's terms are the factor with the batch
    w <- matrix(stats::rnorm(12), ncol = 1L, dimnames = list(colnames(values), "W1"))
    estimate <- list(null_shares = matrix(0.1, 200L, 3L))
    both <- computeRuvDiagnosticsOfRun("cheap", utils::modifyList(run, list(terms = w, all_features = TRUE, estimate = estimate,
        association_factors = 0.321)), design, "group")
    expect_identical(kit316D6(both$d6), kit316D6(ruvDiagD6(w, s8$group, s8$batch, omicBatchDeclaration(design, "group"), recorded = 0.321)))
    expect_identical(both$d6$k, 1L)
    joined <- ruvDiagD7(values, s8$group, cbind(w, indicators), random_reference = FALSE)
    expect_identical(both$d7[c("q", "batch_in_model", "k")], list(q = 2L, batch_in_model = TRUE, k = 1L))
    expect_equal(both$d7$pairs[names(joined$pairs)], joined$pairs, tolerance = 1e-12)
    expect_true(all(is.na(both$d7$pairs$reference)))
    expect_true(is.na(both$d7$noise_shuffled))
    expect_equal(both$d7$pairs$layout, d1$pairs$overlap, tolerance = 1e-12)
    # the same factor without the batch in the model: the factor alone, with its references, and no field of the batch
    plain <- computeRuvDiagnosticsOfRun("cheap", utils::modifyList(run, list(terms = w, all_features = TRUE, estimate = estimate,
        batch_in_model = FALSE)), design, "group")
    expect_identical(plain$d7, ruvDiagD7(values, s8$group, w, noise_shuffled = ruvDiagShuffledNoise(estimate, 1L, 10L)))
    expect_false(any(c("batch_in_model", "k", "layout") %in% c(names(plain$d7), names(plain$d7$pairs))))
    expect_false(is.na(plain$d7$noise_shuffled))
    # a design that declares no batch has no batch term to describe, whatever the run says
    undeclared <- computeRuvDiagnosticsOfRun("cheap", run, kit316Design(s8$group), "group")
    expect_identical(undeclared$d7, list(status = "no_terms"))
    # declared technical replicates: the status, which still names the batch design (for the caption)
    technical <- computeRuvDiagnosticsOfRun("cheap", run, design, "group", units = rep(paste0("u", 1:6), each = 2L))
    expect_identical(technical$d7, list(status = "technical_replicates", batch_in_model = TRUE, k = 0L))
})

# ------------------------------------------------------------------------------------------------------------------
# T7, the D6 half: the estimated factors against the groups and the batch (the reference's own property is KIT-313's
# unit test; here the values and which reference stands beside which value).
# ------------------------------------------------------------------------------------------------------------------

test_that("T7 D6: a factor orthogonal to the groups gives 0 and one with correlation r gives r; the reference is KIT-313's at k = 1", {
    group <- rep(c("A", "B"), each = 3L)
    orthogonal <- matrix(c(1, 0, -1, 1, 0, -1), ncol = 1L, dimnames = list(paste0("s", 1:6), "W1"))
    set.seed(31626)
    stream <- .Random.seed
    d6 <- ruvDiagD6(orthogonal, group)
    expect_identical(.Random.seed, stream)
    expect_identical(d6[c("status", "k", "groups", "association_source", "batch_declared", "first_pass_check")],
        list(status = "ok", k = 1L, groups = 2L, association_source = "computed", batch_declared = FALSE, first_pass_check = FALSE))
    expect_lt(abs(d6$factors$group), 1e-12)
    expect_lt(abs(d6$joint), 1e-12)
    expect_identical(d6$reference, list(seed = 20261204L, draws = 2000L, level = 0.95))
    expect_identical(d6$factors$group_reference, ruvDesignCorrelationReference(group, 1L))
    expect_identical(d6$joint_reference, ruvDesignCorrelationReference(group, 1L))
    expect_identical(c(d6$factors$batch, d6$factors$batch_reference), c(NA_real_, NA_real_))
    # the plot's values: the factor as it came, by sample, with the groups; no batch labels without a declared batch
    expect_identical(d6[c("samples", "scores", "group", "labels")],
        list(samples = paste0("s", 1:6), scores = unname(orthogonal), group = group, labels = list()))
    group <- rep(c("A", "B"), each = 6L)
    indicator <- (group == "B") * 1
    w <- matrix(stats::rnorm(12) + 0.9 * indicator, ncol = 1L)
    tied <- ruvDiagD6(w, group, first_pass_check = TRUE)
    expect_equal(tied$factors$group, abs(stats::cor(w[, 1L], indicator)), tolerance = 1e-12)
    # one factor: the joint value is the factor's own
    expect_equal(tied$joint, tied$factors$group, tolerance = 1e-12)
    expect_true(tied$first_pass_check)
})

test_that("T7 D6: k = 1 beside each factor and the run's k beside the joint value, over all group dimensions (K-13)", {
    set.seed(31627)
    group <- rep(c("A", "B", "C"), each = 4L)
    contrast <- (group == "C") - (group == "A")
    z <- stats::residuals(stats::lm(stats::rnorm(12) ~ group))
    # w1 - w2 is a group contrast, so together the two factors hold a direction of the groups exactly; alone, the
    # second has none of it and the first a part
    W <- cbind(W1 = contrast + z, W2 = z)
    d6 <- ruvDiagD6(W, group)
    expect_identical(d6$k, 2L)
    expect_identical(d6$groups, 3L)
    expect_identical(d6$factors$factor, 1:2)
    expect_identical(d6$factors$group, ruvFactorGroupAssociations(W, group))
    expect_equal(d6$factors$group, c(sqrt(sum(contrast^2) / (sum(contrast^2) + sum(z^2))), 0), tolerance = 1e-10)
    expect_identical(d6$joint, ruvFactorDesignCorrelation(W, group))
    expect_equal(d6$joint, 1, tolerance = 1e-10)
    expect_identical(d6$factors$group_reference, rep(ruvDesignCorrelationReference(group, 1L), 2L))
    expect_identical(d6$joint_reference, ruvDesignCorrelationReference(group, 2L))
    expect_gt(d6$joint_reference, d6$factors$group_reference[[1L]])
    # the values the step recorded for UVR-070 are shown as recorded; a record of another length is not this run's
    recorded <- ruvDiagD6(W, group, recorded = c(0.123, 0.456))
    expect_identical(recorded$factors$group, c(0.123, 0.456))
    expect_identical(recorded$association_source, "recorded")
    expect_identical(recorded[c("joint", "joint_reference")], d6[c("joint", "joint_reference")])
    expect_identical(ruvDiagD6(W, group, recorded = 0.123)[c("association_source", "factors")], d6[c("association_source", "factors")])
})

test_that("T7 D6: with a declared batch each factor is also read against the batch, with the reference on the batch column", {
    set.seed(31628)
    s8 <- kit316S8()
    in_b2 <- (s8$batch == "b2") * 1
    W <- cbind(stats::rnorm(12) + in_b2, stats::rnorm(12))
    declaration <- omicBatchDeclaration(kit316Design(s8$group, s8$batch), "group")
    d6 <- ruvDiagD6(W, s8$group, s8$batch, declaration)
    expect_true(d6$batch_declared)
    expect_equal(d6$factors$batch, abs(stats::cor(W, in_b2))[, 1L], tolerance = 1e-12)
    expect_identical(d6$factors$batch, ruvFactorGroupAssociations(W, s8$batch))
    expect_identical(d6$factors$batch_reference, rep(ruvDesignCorrelationReference(s8$batch, 1L), 2L))
    expect_identical(d6$labels, list(batch = s8$batch))
    # the group values do not depend on the batch
    expect_identical(d6$factors$group, ruvDiagD6(W, s8$group)$factors$group)
    # a batch column that is not a declared batch (one level) is not read
    one_level <- ruvDiagD6(W, s8$group, rep("b1", 12L), omicBatchDeclaration(kit316Design(s8$group, rep("b1", 12L)), "group"))
    expect_false(one_level$batch_declared)
    expect_identical(one_level$factors$batch, c(NA_real_, NA_real_))
})

test_that("T7 D6: statuses for a legacy option, a run without a factor and a design of one group; with the after stage's cheap part", {
    skip_if_not_installed("limma")
    set.seed(31629)
    s8 <- kit316S8()
    w <- matrix(stats::rnorm(12), ncol = 1L)
    expect_identical(ruvDiagD6(w, s8$group, legacy = TRUE), list(status = "legacy_option"))
    expect_identical(ruvDiagD6(NULL, s8$group), list(status = "no_terms"))
    expect_identical(ruvDiagD6(matrix(0, 12L, 0L), s8$group), list(status = "no_terms"))
    expect_identical(ruvDiagD6(w, rep("A", 12L)), list(status = "not_computable", reason_code = "one_group"))
    values <- kit316Names(matrix(stats::rnorm(20 * 12), 20, 12))
    rownames(w) <- colnames(values)
    design <- kit316Design(s8$group, s8$batch)
    run <- list(legacy = FALSE, terms = w, test_values = values, all_features = FALSE, association_factors = 0.321,
        first_pass_check = TRUE)
    cheap <- computeRuvDiagnosticsOfRun("cheap", run, design, "group")
    expect_identical(names(cheap), c("d6", "d7"))
    expect_identical(kit316D6(cheap$d6), kit316D6(ruvDiagD6(w, s8$group, s8$batch, omicBatchDeclaration(design, "group"), recorded = 0.321,
        first_pass_check = TRUE)))
    expect_identical(cheap$d6$factors$group, 0.321)
    # the samples without a group are left out of the factors as they are of the design
    design$group[[12L]] <- NA_character_
    fewer <- computeRuvDiagnosticsOfRun("cheap", utils::modifyList(run, list(association_factors = NULL)), design, "group")
    expect_identical(fewer$d6$samples, colnames(values)[1:11])
    expect_identical(fewer$d6$factors$group, ruvFactorGroupAssociations(w[1:11, , drop = FALSE], s8$group[1:11]))
    # declared technical replicates: D6 is shown as without them, D7 is not computed (ticket 3.5)
    design <- kit316Design(s8$group, s8$batch)
    technical <- computeRuvDiagnosticsOfRun("cheap", run, design, "group", units = rep(paste0("u", 1:6), each = 2L))
    expect_identical(technical$d6, cheap$d6)
    expect_identical(technical$d7, list(status = "technical_replicates"))
    legacy <- list(status = "legacy_option")
    expect_identical(computeRuvDiagnosticsOfRun("cheap", list(legacy = TRUE), design, "group"), list(d6 = legacy, d7 = legacy))
    expect_identical(computeRuvDiagnosticsOfRun("shuffle", list(legacy = TRUE), design, "group"), list(d8 = legacy))
})

# ------------------------------------------------------------------------------------------------------------------
# T8: D8, the controls not used for the estimate (the route-level guard of T8 is in the panel's test file).
# ------------------------------------------------------------------------------------------------------------------

# 60 controls and 240 other features on 6 against 6 samples; one unwanted factor that follows the groups reaches every
# feature; the controls have no group difference of their own.
kit316HeldOutFixture <- function() {
    set.seed(31626)
    group <- rep(c("A", "B"), each = 6L)
    unwanted <- c(rep(-1, 6L), rep(1, 6L)) + stats::rnorm(12, sd = 0.5)
    values <- kit316Names(matrix(stats::rnorm(300), 300, 1) %*% t(unwanted) + matrix(stats::rnorm(300 * 12, sd = 0.1), 300, 12))
    values[61:120, 7:12] <- values[61:120, 7:12] + 1
    replicate_matrix <- outer(group, c("A", "B"), "==") * 1
    dimnames(replicate_matrix) <- list(colnames(values), c("A", "B"))
    list(values = values, group = group, controls = rownames(values)[1:60], replicate_matrix = replicate_matrix)
}

test_that("T8 D8: held-out controls differ between the groups before and not after, by count, with the halves under the seed", {
    skip_if_not_installed("ruv")
    fixture <- kit316HeldOutFixture()
    values <- fixture$values
    group <- fixture$group
    kernel <- ruvDiagD8Kernel(values, fixture$replicate_matrix, 1L)
    stream <- .Random.seed
    d8 <- ruvDiagD8(values, group, c(fixture$controls, "absent"), 1L, kernel)
    expect_identical(.Random.seed, stream)
    expect_identical(d8$status, "ok")
    expect_identical(c(d8$k, d8$usable, d8$halves, d8$seed), c(1L, 60L, 30L, 30L, 20261205L))
    expect_identical(ruvDiagD8(values, group, rev(fixture$controls), 1L, kernel), d8)
    # By hand: the split, the kernel's factor from each half on the matrix without the other half, stats::lm per control.
    first <- withr::with_seed(20261205L, sample.int(60L, 30L), .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion",
        .rng_sample_kind = "Rejection")
    halves <- list(fixture$controls[sort(first)], fixture$controls[-first])
    by_hand <- do.call(rbind, lapply(1:2, function(half) {
        tested <- halves[[3L - half]]
        estimated <- computeOmicsRuvAssayFactors(values[!rownames(values) %in% tested, ], fixture$replicate_matrix, 1L,
            control_ids = halves[[half]])
        expect_identical(estimated$control_ids, halves[[half]])
        expect_identical(estimated$complete_features, 270L)
        factor <- estimated$W[, 1L]
        t(vapply(tested, function(id) {
            full <- stats::lm(values[id, ] ~ 0 + group + factor)
            c(p = stats::anova(stats::lm(values[id, ] ~ factor), full)[["Pr(>F)"]][[2L]],
                after = unname(stats::coef(full)[["groupB"]] - stats::coef(full)[["groupA"]]),
                before = mean(values[id, 7:12]) - mean(values[id, 1:6]))
        }, numeric(3)))
    }))
    p_before <- vapply(fixture$controls, function(id) kit316HandF(values[id, ], group), numeric(1))
    expect_identical(d8$before$below, sum(p_before < 0.05))
    expect_equal(d8$before$share, mean(p_before < 0.05), tolerance = 1e-12)
    expect_identical(d8$after$below, sum(by_hand[, "p"] < 0.05))
    expect_equal(d8$after$share, mean(by_hand[, "p"] < 0.05), tolerance = 1e-12)
    expect_identical(c(sum(d8$before$bins), sum(d8$after$bins)), c(60L, 60L))
    expect_identical(d8$pairs$label, "B - A")
    expect_equal(d8$pairs$before_median_abs, stats::median(abs(by_hand[, "before"])), tolerance = 1e-10)
    expect_equal(d8$pairs$after_median_abs, stats::median(abs(by_hand[, "after"])), tolerance = 1e-8)
    # Before high, after low: the unwanted factor follows the groups and the controls have no difference of their own.
    expect_gte(d8$before$share, 0.6)
    expect_lte(d8$after$share, 0.2)
    expect_lt(d8$pairs$after_median_abs, d8$pairs$before_median_abs / 4)
    # "Before" has rule L's level (6 against 6: 462 distinct arrangements, enumerated); "after" has none, only 5 %.
    expect_identical(d8$before$level[c("status", "case", "distinct")], list(status = "ok", case = "enumerated", distinct = 462))
    expect_identical(names(d8$after), c("below", "share", "bins", "expected_share"))
    expect_identical(d8$after$expected_share, 0.05)
    replicates <- ruvDiagD8(values, group, fixture$controls, 1L, kernel, technical_replicates = TRUE)
    expect_identical(replicates$after, d8$after)
    expect_identical(replicates$before$below, d8$before$below)
    expect_identical(replicates$before$level$status, "technical_replicates")
})

test_that("T8 D8: 49 usable controls, 6 factors, no factor and no list are statuses without a number", {
    skip_if_not_installed("ruv")
    fixture <- kit316HeldOutFixture()
    values <- fixture$values
    values[50, 3] <- NA_real_
    never <- function(control_ids, excluded_ids) stop("the estimate must not run")
    expect_identical(ruvDiagD8(values, fixture$group, fixture$controls[1:50], 1L, never),
        list(status = "outside_validated_size", usable = 49L, k = 1L, reason_code = "too_few_controls"))
    expect_identical(ruvDiagD8(fixture$values, fixture$group, fixture$controls, 6L, never),
        list(status = "outside_validated_size", usable = 60L, k = 6L, reason_code = "k_above_limit"))
    expect_identical(ruvDiagD8(fixture$values, fixture$group, fixture$controls, 0L, never), list(status = "no_factor", usable = 60L))
    expect_identical(ruvDiagD8(fixture$values, fixture$group, NULL, 1L, never), list(status = "no_list"))
    expect_identical(ruvDiagD8(fixture$values, fixture$group, fixture$controls[1:50], 5L,
        ruvDiagD8Kernel(fixture$values, fixture$replicate_matrix, 5L))$status, "ok")
    refused <- function(control_ids, excluded_ids) list(status = "refused", reason = "k = 1 is not below the controls")
    expect_identical(ruvDiagD8(fixture$values, fixture$group, fixture$controls, 1L, refused),
        list(status = "not_computable", usable = 60L, k = 1L, reason_code = "estimate_refused",
            reason = "k = 1 is not below the controls"))
})
