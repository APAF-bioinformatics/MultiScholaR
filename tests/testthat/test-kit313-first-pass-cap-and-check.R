# KIT-313 (VAL-550, VAL-554, VAL-555): the first-pass control rule capped to a least-changed share, transcriptomics first-pass
# factors by RUVs, the joint check of the estimated factors against the groups (warning; refusal only inside a calibrated
# domain, and the table of limits is empty until the validation run), the replay markers of the earlier rule, the text.
# Each test fails on base by value (the functions or the behaviour are absent there) except the guards, marked.

# KIT-334 (VAL-821): this file pins the declared design groups_all_features to the earlier rule (every gene a control, the
# simulator arm 7); the current rule (empirical controls) is tested in test-kit334-no-ruv-default.R.
withr::local_options(list(MultiScholaR.trx_ruv_empirical_controls = "all_features"), .local_envir = testthat::teardown_env())

kit313Quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# The earlier rules' own expressions, as they stood on base, for the bit-for-bit comparison at the share 0.75.
kit313EarlierRank <- function(p) {
    wide <- rank(p, ties.method = "first", na.last = "keep") > 0.25 * sum(is.finite(p))
    wide[is.na(wide)] <- FALSE
    unname(wide)
}

kit313Limits <- function(omic, estimator, samples_per_group, groups, k, warn_above, refuse_above,
                         warn_outcome = "accepted", refuse_outcome = "accepted") {
    data.frame(omic = omic, estimator = estimator, samples_per_group = samples_per_group, groups = groups, k = k,
        warn_above = warn_above, refuse_above = refuse_above, basis = "simulator", setting_run = "test", acceptance_run = "test",
        warn_acceptance_outcome = warn_outcome, refuse_acceptance_outcome = refuse_outcome, stringsAsFactors = FALSE)
}

# ---- T2: control counts, each caller's own rounding ------------------------------------------------------------------------

test_that("(T2) the keep count: each caller's rounding, a tolerance, a floor, never above the tested features", {
    # the transcriptomics rule at the counted SEQC size: floor(0.75 N) = 16,063 of 21,418
    expect_identical(ruvFirstPassKeepCount(21418L, 0.75, 0L, "complement"), 16063L)
    expect_identical(21418L - ceiling(0.25 * 21418L), 16063)
    # the omics rule: ceiling(0.75 N)
    for (n in c(1L, 7L, 40L, 100L, 101L, 999L)) {
        expect_identical(ruvFirstPassKeepCount(n, 0.75, 0L, "ceiling"), as.integer(n - floor(0.25 * n)))
        expect_identical(ruvFirstPassKeepCount(n, 0.75, 0L, "complement"), as.integer(n - ceiling(0.25 * n)))
    }
    # N-12: a declared 0.07 of 100 is 7 (0.07 * 100 is 7.000000000000001), not 8
    expect_identical(ruvFirstPassKeepCount(100L, 0.07, 0L, "ceiling"), 7L)
    expect_identical(ruvFirstPassKeepCount(100L, 0.93, 0L, "complement"), 93L)
    # the grid shares
    expect_identical(vapply(c(0.75, 0.5, 0.25, 0.1), ruvFirstPassKeepCount, 1L, tested = 1000L), c(750L, 500L, 250L, 100L))
    # floor and min(tested, ...)
    expect_identical(ruvFirstPassKeepCount(150L, 0.1, 50L), 50L)
    expect_identical(ruvFirstPassKeepCount(30L, 0.1, 50L), 30L)
    expect_identical(ruvFirstPassKeepCount(0L, 0.5, 0L), 0L)
})

test_that("(T2) the rank rule at the share 0.75 is the earlier rule bit for bit, with ties and missing p-values", {
    set.seed(313)
    for (n in c(12L, 60L, 101L)) {
        p <- round(stats::runif(n), 1)
        p[sample.int(n, 3L)] <- NA_real_
        expect_identical(ruvFirstPassRankControls(p), kit313EarlierRank(p))
        expect_identical(ruvFirstPassRankControls(p, 0.75, 0L), kit313EarlierRank(p))
    }
    p <- stats::runif(100L)
    for (share in c(0.5, 0.25, 0.1)) {
        controls <- ruvFirstPassRankControls(p, share)
        expect_identical(sum(controls), ruvFirstPassKeepCount(100L, share))
        # the controls are the largest p-values
        expect_gte(min(p[controls]), max(p[!controls]))
    }
    # a floor keeps at least that many
    expect_identical(sum(ruvFirstPassRankControls(p, 0.1, 40L)), 40L)
    expect_false(any(ruvFirstPassRankControls(c(NA, 0.5, 0.9), 1)[1L]))
})

test_that("(T2) classic proteomics: the first-pass controls of the share, the earlier rule without it", {
    skip_if_not_installed("limma")
    set.seed(31)
    group <- rep(c("A", "B"), each = 5L)
    values <- matrix(stats::rnorm(100L * 10L), 100L, 10L)
    values[1:20, group == "B"] <- values[1:20, group == "B"] + 3
    earlier <- protRuvFirstPassControls(values, group)
    expect_identical(sum(earlier), 75L)
    expect_identical(protRuvFirstPassControls(values, group, 0.75, 0L), earlier)
    half <- protRuvFirstPassControls(values, group, 0.5, 0L)
    expect_identical(sum(half), 50L)
    expect_true(all(earlier[half]))
    expect_false(any(half[1:10]))
})

# ---- trx fixtures -----------------------------------------------------------------------------------------------------------

kit313TrxData <- function(seed = 313L, genes = 700L, per_group = 6L) {
    for (package in c("edgeR", "limma", "EDASeq", "RUVSeq")) testthat::skip_if_not_installed(package)
    withr::local_seed(seed, .local_envir = parent.frame())
    group <- factor(rep(c("A", "B"), each = per_group), levels = c("A", "B"))
    n <- length(group)
    lambda <- 2^stats::rnorm(genes, 6.5, 1.5)
    phi <- (0.2 + 1 / sqrt(lambda))^2
    effect <- rep(0, genes)
    effect[1:100] <- rep(c(1, -1), 50)
    depth <- stats::rlnorm(n, 0, 0.2)
    factor1 <- stats::rnorm(n)
    alpha <- stats::rnorm(genes, sd = 0.4)
    mu <- outer(lambda, depth) * 2^(outer(effect, as.numeric(group == "B")) + outer(alpha, factor1))
    counts <- matrix(as.double(stats::rnbinom(genes * n, mu = mu, size = 1 / phi)), genes, n)
    runs <- sprintf("%s_%02d", group, stats::ave(seq_len(n), group, FUN = seq_along))
    dimnames(counts) <- list(sprintf("g%05d", seq_len(genes)), runs)
    design <- data.frame(Run = runs, group = group, stringsAsFactors = FALSE)
    y <- trxExpressionFilter(counts, design$group)$filtered_counts
    list(y = y, design = design, log_cpm_tmm = trxTmmLogCpm(y, design$group)$log_cpm_tmm)
}

test_that("(T2, T10) transcriptomics: the controls of the share, and the first-pass estimator is RUVs with the groups as replicate sets", {
    d <- kit313TrxData()
    n <- nrow(d$y)
    earlier <- kit313Quiet(trxRuvDesignControls(d$y, d$design, "first_pass_nulls"))
    expect_identical(earlier[c("control_rule", "method")], list(control_rule = "first_pass_drop_top_25", method = "RUVg"))
    expect_identical(length(earlier$control_genes), as.integer(n - ceiling(0.25 * n)))
    # the share 0.75 keeps the earlier control set; the rule and the estimator are the new ones
    same <- kit313Quiet(trxRuvDesignControls(d$y, d$design, "first_pass_nulls", first_pass_share = 0.75, first_pass_min = 0L))
    expect_identical(same$control_genes, earlier$control_genes)
    expect_identical(same[c("control_rule", "method")], list(control_rule = "first_pass_least_changed", method = "RUVs"))
    half <- kit313Quiet(trxRuvDesignControls(d$y, d$design, "first_pass_nulls", first_pass_share = 0.5, first_pass_min = 0L))
    expect_identical(length(half$control_genes), as.integer(n - ceiling(0.5 * n)))
    expect_true(all(half$control_genes %in% earlier$control_genes))
    floor_binds <- kit313Quiet(trxRuvDesignControls(d$y, d$design, "first_pass_nulls", first_pass_share = 0.1, first_pass_min = 200L))
    expect_identical(length(floor_binds$control_genes), 200L)

    # T10: the declared design's factors are RUVSeq::RUVs on upper-quartile counts with the groups as replicate sets
    parameters <- c(trxRuvDesignParameters("first_pass_nulls", ruv_k = 1L, ruv_k_rule = "user"),
        list(ruv_first_pass_control_share = 0.5, ruv_first_pass_control_min = 0L))
    choice <- kit313Quiet(trxChooseRuvDesign(list(counts = d$y, design = d$design), parameters))
    expect_identical(choice$ruv_design[c("method", "control_rule", "first_pass_share", "first_pass_min")],
        list(method = "RUVs", control_rule = "first_pass_least_changed", first_pass_share = 0.5, first_pass_min = 0L))
    fit <- kit313Quiet(trxRuvFactors(d$y, d$log_cpm_tmm, d$design, choice$control_genes, 1L, choice$ruv_design$method))
    direct <- kit313Quiet(RUVSeq::RUVs(trxUpperQuartileCounts(d$y), choice$control_genes, 1L, RUVSeq::makeGroups(d$design$group)))
    expect_equal(unname(as.matrix(fit$W)), unname(direct$W), tolerance = 1e-10)
    # without the share, the earlier arm 5 (RUVg, controls alone) is unchanged
    old <- kit313Quiet(trxChooseRuvDesign(list(counts = d$y, design = d$design), trxRuvDesignParameters("first_pass_nulls", ruv_k = 1L,
        ruv_k_rule = "user")))
    expect_identical(old$ruv_design[c("method", "control_rule")], list(method = "RUVg", control_rule = "first_pass_drop_top_25"))
    # a share is the first-pass design's only
    expect_error(trxChooseRuvDesign(list(counts = d$y, design = d$design), c(trxRuvDesignParameters("groups_all_features", ruv_k = 1L,
        ruv_k_rule = "user"), list(ruv_first_pass_control_share = 0.5))), class = "workflow_execution_invalid")
})

# ---- T9: the statistic ---------------------------------------------------------------------------------------------------------

test_that("(T9) the first canonical correlation: the per-factor value at k = 1, at least the per-factor maximum, 1 on a group contrast", {
    set.seed(9)
    group <- rep(c("A", "B", "C"), each = 5L)
    W <- matrix(stats::rnorm(15L * 3L), 15L, 3L)
    expect_equal(ruvFactorDesignCorrelation(W[, 1L, drop = FALSE], group), ruvFactorGroupAssociations(W[, 1L, drop = FALSE], group), tolerance = 1e-10)
    expect_gte(ruvFactorDesignCorrelation(W, group), max(ruvFactorGroupAssociations(W, group)) - 1e-12)
    expect_lte(ruvFactorDesignCorrelation(W, group), 1)
    contrast <- cbind(as.numeric(group == "A") - as.numeric(group == "B"), W[, 2:3])
    expect_equal(ruvFactorDesignCorrelation(contrast, group), 1, tolerance = 1e-10)
    # two factors that each follow the groups only half, but together span a contrast
    a <- as.numeric(group == "A")
    b <- as.numeric(group == "B")
    two <- cbind(a + 0.3 * stats::rnorm(15L), b + 0.3 * stats::rnorm(15L))
    expect_gte(ruvFactorDesignCorrelation(two, group), max(ruvFactorGroupAssociations(two, group)))
    # a constant factor has no column space
    expect_identical(ruvFactorDesignCorrelation(matrix(1, 15L, 1L), group), 0)
})

# ---- T8: the limits table, the domain, the reference ---------------------------------------------------------------------------

test_that("(T8) the limits table holds the shipped-share rows of section 5: schema, 29 accepted, 3 rejected that never apply", {
    limits <- ruvDesignCorrelationLimits()
    expect_identical(nrow(limits), 32L)
    expect_identical(sum(limits$refuse_acceptance_outcome == "accepted"), 29L)
    expect_identical(sum(limits$refuse_acceptance_outcome == "rejected"), 3L)
    # no warning domain anywhere; every refusal bound is a proportion; refuse_above >= warn_above holds by construction
    expect_true(all(is.na(limits$warn_above)) && all(is.na(limits$warn_acceptance_outcome)))
    expect_true(all(limits$refuse_above > 0 & limits$refuse_above < 1))
    expect_false(anyDuplicated(limits[c("omic", "estimator", "samples_per_group", "groups", "k")]) > 0L)
    expect_identical(unique(limits$setting_run), "47519364701")
    expect_identical(unique(limits$acceptance_run), "47528887122")
    # the rejected rows: lipidomics and metabolomics 6 x 2 k = 2, transcriptomics 6 x 2 k = 3 (VAL-639, VAL-640)
    rejected <- limits[limits$refuse_acceptance_outcome == "rejected", ]
    expect_setequal(paste(rejected$omic, rejected$samples_per_group, rejected$groups, rejected$k),
        c("lipidomics 6 2 2", "metabolomics 6 2 2", "transcriptomics 6 2 3"))
    # an accepted row applies to a design of its own stratum; a rejected stratum has no row to fall back on (no smaller
    # accepted row of the same groups and k), so nothing refuses or warns from it, whatever the design's size
    stratum <- function(omic, estimator, spg, groups, k) ruvDesignCorrelationStratum(limits, omic, estimator, groups, k, spg, "refusal")
    for (i in which(limits$refuse_acceptance_outcome == "accepted")) {
        row <- limits[i, ]
        expect_identical(stratum(row$omic, row$estimator, row$samples_per_group, row$groups, row$k)$refuse_above, row$refuse_above)
    }
    for (spg in c(6L, 8L, 12L)) expect_null(stratum("transcriptomics", "RUVs", spg, 2L, 3L), info = spg)
    for (omic in c("lipidomics", "metabolomics")) {
        # 12 per group k = 2 is accepted; 6 to 11 per group have no smaller accepted row to use
        for (spg in 6:11) expect_null(stratum(omic, "RUV-III", spg, 2L, 2L), info = paste(omic, spg))
        expect_identical(stratum(omic, "RUV-III", 12L, 2L, 2L)$samples_per_group, 12L)
    }
})

test_that("(T8, VAL-644 (2)) the transcriptomics 3 per group, 2 groups, k = 2 row applies to 3 per group only; no other row is restricted", {
    limits <- ruvDesignCorrelationLimits()
    stratum <- function(spg, k, bound = "refusal", groups = 2L) ruvDesignCorrelationStratum(limits, "transcriptomics", "RUVs", groups, k, spg, bound)
    expect_identical(stratum(3L, 2L)$refuse_above, 0.0844785137323694)
    for (spg in c(4L, 5L, 6L, 8L, 12L)) {
        expect_null(stratum(spg, 2L), info = spg)
        # outside the domain, so the check refuses nothing there whatever the value
        expect_identical(ruvDesignCorrelationCheck(cbind(rep(c(1, -1), each = spg), (seq_len(2L * spg) - spg)^2), rep(c("A", "B"), each = spg), "transcriptomics",
            "RUVs", limits)$ruv_design_correlation_refusal_domain, "outside", info = spg)
    }
    # k = 1 at 4 per group still uses the 3 per group row; the other rows keep their size ranges
    expect_identical(stratum(4L, 1L)$samples_per_group, 3L)
    expect_identical(stratum(7L, 1L)$samples_per_group, 6L)
    expect_identical(sum(!is.na(limits$max_samples_per_group)), 1L)
    expect_identical(limits$max_samples_per_group[!is.na(limits$max_samples_per_group)], 3L)
    # a planted row with a size maximum is used up to it and not above (the lookup, with and without the column)
    planted <- cbind(kit313Limits("lipidomics", "RUV-III", 3L, 2L, 1L, NA, 0.5), max_samples_per_group = 4L)
    expect_identical(ruvDesignCorrelationStratum(planted, "lipidomics", "RUV-III", 2L, 1L, 4L, "refusal")$samples_per_group, 3L)
    expect_null(ruvDesignCorrelationStratum(planted, "lipidomics", "RUV-III", 2L, 1L, 5L, "refusal"))
})

test_that("(T8) the limits table schema; a design outside every row is outside the domain and nothing refuses", {
    limits <- ruvDesignCorrelationLimits()
    expect_identical(names(limits), c("omic", "estimator", "samples_per_group", "groups", "k", "warn_above", "refuse_above", "basis",
        "setting_run", "acceptance_run", "warn_acceptance_outcome", "refuse_acceptance_outcome", "max_samples_per_group"))
    set.seed(8)
    group <- rep(c("A", "B"), each = 6L)
    W <- cbind(as.numeric(group == "A") + 0.01 * stats::rnorm(12L))
    check <- ruvDesignCorrelationCheck(W, group, "lipidomics", "RUV-III")
    expect_identical(c(check$ruv_design_correlation_warning_domain, check$ruv_design_correlation_refusal_domain), c("outside", "outside"))
    expect_gt(check$ruv_design_correlation, 0.99)
    expect_identical(check$ruv_design_correlation_outcome, "warning")
    expect_true(is.na(check$ruv_design_correlation_refuse_bound))
    # a warning, the check's fields recorded, and no refusal whatever the value
    expect_warning(ruvSignalDesignCorrelation(check, "lipidomics", 0.75, 1L), class = "ruv_factors_follow_groups_warning")
    expect_no_error(suppressWarnings(ruvSignalDesignCorrelation(check, "lipidomics", 0.75, 1L)))
    # no factors, factors without groups
    expect_identical(ruvDesignCorrelationCheck(NULL, NULL, "lipidomics", "RUV-III")$ruv_design_correlation_outcome, "no_factors")
    expect_identical(ruvDesignCorrelationCheck(W, c(group[-1L], NA), "lipidomics", "RUV-III")$ruv_design_correlation_outcome, "not_computed")
    expect_setequal(names(check), ruvDesignCorrelationFieldNames())
})

test_that("(T8) the reference: fixed seed, the caller's random stream left as it was, above the value of unrelated factors in about 95 percent", {
    group <- rep(c("A", "B"), each = 6L)
    set.seed(42)
    before <- .Random.seed
    reference <- ruvDesignCorrelationReference(group, 2L)
    expect_identical(.Random.seed, before)
    expect_identical(ruvDesignCorrelationReference(group, 2L), reference)
    expect_gt(reference, 0)
    expect_lt(reference, 1)
    # more factors reach a higher chance correlation; at no residual degrees of freedom no warning is possible
    expect_gt(ruvDesignCorrelationReference(group, 6L), reference)
    expect_identical(ruvDesignCorrelationReference(group, 11L), 1)
})

test_that("(T8) per bound: the stratum of the largest samples per group not above the design's own; outside beyond the range", {
    limits <- rbind(kit313Limits("lipidomics", "RUV-III", 3L, 2L, 1L, 0.6, 0.9), kit313Limits("lipidomics", "RUV-III", 6L, 2L, 1L, 0.5, 0.8))
    for (bound in c("warning", "refusal")) {
        stratum <- function(...) ruvDesignCorrelationStratum(limits, "lipidomics", "RUV-III", ..., bound = bound)
        expect_identical(stratum(2L, 1L, 6L)$samples_per_group, 6L)
        expect_identical(stratum(2L, 1L, 5L)$samples_per_group, 3L)
        expect_identical(stratum(2L, 1L, 12L)$samples_per_group, 6L)
        expect_null(stratum(2L, 1L, 2L))
        expect_null(stratum(3L, 1L, 6L))
        expect_null(stratum(2L, 2L, 6L))
        expect_null(ruvDesignCorrelationStratum(limits, "metabolomics", "RUV-III", 2L, 1L, 6L, bound))
    }
    # one acceptance outcome per bound: a bound that was not accepted takes the stratum outside that bound's domain only
    limits$warn_acceptance_outcome[limits$samples_per_group == 6L] <- "not_accepted"
    expect_identical(ruvDesignCorrelationStratum(limits, "lipidomics", "RUV-III", 2L, 1L, 12L, "warning")$samples_per_group, 3L)
    expect_identical(ruvDesignCorrelationStratum(limits, "lipidomics", "RUV-III", 2L, 1L, 12L, "refusal")$samples_per_group, 6L)
    # a bound that is not set (NA) is no domain of that bound
    limits$refuse_above[limits$samples_per_group == 3L] <- NA_real_
    expect_null(ruvDesignCorrelationStratum(limits, "lipidomics", "RUV-III", 2L, 1L, 4L, "refusal"))
})

test_that("(T8) the check by bound: refusal-only strata cap the reference; the warning domain needs its own acceptance", {
    group <- rep(c("A", "B"), each = 6L)
    follows <- cbind(as.numeric(group == "A") + 0.01 * seq_along(group) / 100)
    set.seed(3)
    unrelated <- cbind(stats::rnorm(12L))
    check <- function(W, ...) ruvDesignCorrelationCheck(W, group, "lipidomics", "RUV-III", kit313Limits("lipidomics", "RUV-III", 6L, 2L, 1L, ...))
    # both bounds accepted: inside both domains; above the refusal bound refuses, between warns, below is clear
    both <- check(follows, 0.5, 0.8)
    expect_identical(c(both$ruv_design_correlation_warning_domain, both$ruv_design_correlation_refusal_domain, both$ruv_design_correlation_outcome),
        c("inside", "inside", "refusal"))
    expect_identical(check(follows, 0.5, 1)$ruv_design_correlation_outcome, "warning")
    expect_identical(check(unrelated, 0.999, 1)$ruv_design_correlation_outcome, "below_bound")
    # a warning domain alone: it warns and never refuses
    warns <- check(follows, 0.5, NA_real_)
    expect_identical(c(warns$ruv_design_correlation_warning_domain, warns$ruv_design_correlation_refusal_domain, warns$ruv_design_correlation_outcome),
        c("inside", "outside", "warning"))
    expect_true(is.na(warns$ruv_design_correlation_refuse_bound))
    # a refusal-only stratum: the warning is the reference capped at the refusal bound; no band before the refusal
    reference <- ruvDesignCorrelationReference(group, 1L)
    low <- check(follows, NA_real_, reference / 2)
    expect_identical(c(low$ruv_design_correlation_warning_domain, low$ruv_design_correlation_refusal_domain), c("outside", "inside"))
    expect_identical(low$ruv_design_correlation_bound, reference / 2)
    expect_identical(low$ruv_design_correlation_outcome, "refusal")
    high <- check(follows, NA_real_, 1)
    expect_identical(high$ruv_design_correlation_bound, reference)
    expect_identical(high$ruv_design_correlation_outcome, "warning")
    # a refusal bound accepted but the warning bound not accepted: refusal domain only
    mixed <- check(follows, 0.5, 0.8, warn_outcome = "not_accepted")
    expect_identical(c(mixed$ruv_design_correlation_warning_domain, mixed$ruv_design_correlation_refusal_domain), c("outside", "inside"))
    expect_identical(mixed$ruv_design_correlation_outcome, "refusal")
    # a refusal bound not accepted never refuses
    expect_identical(check(follows, NA_real_, 0.8, refuse_outcome = "not_accepted")$ruv_design_correlation_outcome, "warning")
})

# ---- T4: refusal ---------------------------------------------------------------------------------------------------------------

test_that("(T4) a refusal is classed with its fields, never applies to a record made before, and a warning is classed", {
    check <- ruvDesignCorrelationCheck(cbind(as.numeric(rep(c(1, 0), each = 6L)) + 1e-3 * seq_len(12L)), rep(c("A", "B"), each = 6L),
        "lipidomics", "RUV-III", kit313Limits("lipidomics", "RUV-III", 6L, 2L, 1L, 0.3, 0.4))
    expect_identical(check$ruv_design_correlation_outcome, "refusal")
    error <- expect_error(ruvSignalDesignCorrelation(check, "lipidomics", 0.5, 1L), class = "ruv_factors_follow_groups")
    expect_identical(error$bound, 0.4)
    expect_identical(error[c("omic", "share", "k", "samples_per_group", "groups")],
        list(omic = "lipidomics", share = 0.5, k = 1L, samples_per_group = 6L, groups = 2L))
    expect_gt(error$value, 0.4)
    expect_match(conditionMessage(error), "0.400", fixed = TRUE)
    # defence only, a direct call under the earlier marker: package code never calls this function at the earlier rule, because
    # every call site runs the check only when `ruvFirstPassCurrent()` (VAL-592); if it were reached it would still warn,
    # which G1 does not allow.
    withr::local_options(list(MultiScholaR.ruv_first_pass_controls = "drop_top_25"))
    expect_warning(ruvSignalDesignCorrelation(check, "lipidomics", NA_real_, 1L), class = "ruv_warning")
})

kit313Lipid <- function(seed = 313L) {
    testthat::skip_if_not_installed("ruv")
    set.seed(seed)
    design <- data.frame(Sample_ID = sprintf("S%02d", 1:12), group = rep(c("A", "B"), each = 6L), stringsAsFactors = FALSE)
    n <- nrow(design)
    p <- 60L
    f <- stats::residuals(stats::lm(stats::rnorm(n) ~ factor(design$group)))
    f <- f / sqrt(mean(f^2))
    mats <- lapply(c(pos = "pos", neg = "neg"), function(assay) {
        level <- stats::rnorm(p, 20, 2)
        effect <- c(rep(1, 6L), rep(-1, 6L), rep(0, p - 12L))
        y <- level + outer(effect, as.numeric(design$group == "B")) + outer(stats::rnorm(p, sd = 0.6), f) +
            matrix(stats::rnorm(p * n, sd = 0.5), p)
        dimnames(y) <- list(sprintf("%s_f%03d", assay, seq_len(p)), design$Sample_ID)
        y
    })
    tables <- lapply(mats, function(m) {
        table <- tibble::as_tibble(as.data.frame(m, check.names = FALSE))
        table <- tibble::add_column(table, database_identifier = rownames(m), .before = 1L)
        tibble::add_column(table, name = rownames(m), .after = 1L)
    })
    methods::new("LipidomicsAssayData", lipid_data = tables, lipid_id_column = "database_identifier", annotation_id_column = "name",
        design_matrix = design, sample_id = "Sample_ID", group_id = "group", args = list())
}

kit313LipidParameters <- function(...) {
    base <- list(ruv_design = "first_pass_nulls", ruv_grouping_variable = "group", ruv_k = 1L, ruv_k_rule = "user")
    given <- list(...)
    base[names(given)] <- given
    base
}

test_that("(T1, T2, T4) lipidomics: the capped controls, the joint check in the record, the refusal naming the assay", {
    object <- kit313Lipid()
    store <- list(checkpoint = function(object, name) paste0("checkpoint:", name))
    binding <- omicsDeclarationBindings()[["lipidomics"]]
    variant <- omicsRuvDesignOperation(binding, first_pass = TRUE)
    base <- omicsRuvDesignOperation(binding)
    expect_true(all(RUV_FIRST_PASS_PARAMETERS %in% variant$parameters))
    expect_false(any(RUV_FIRST_PASS_PARAMETERS %in% base$parameters))
    run <- function(operation, ...) kit313Quiet(operation$kernel(object, kit313LipidParameters(...), store))
    earlier <- run(base)
    expect_null(earlier$ruv_first_pass_control_share)
    at_75 <- run(variant, ruv_first_pass_control_share = 0.75, ruv_first_pass_control_min = 0L)
    at_50 <- run(variant, ruv_first_pass_control_share = 0.5, ruv_first_pass_control_min = 0L)
    for (assay in c("pos", "neg")) {
        # the share 0.75 is the earlier control set and W (the earlier rule, bit for bit)
        expect_identical(at_75$factors[[assay]]$control_ids, earlier$factors[[assay]]$control_ids)
        expect_identical(at_75$factors[[assay]]$W, earlier$factors[[assay]]$W)
        expect_true(all(at_50$factors[[assay]]$control_ids %in% at_75$factors[[assay]]$control_ids))
        expect_lt(length(at_50$factors[[assay]]$control_ids), length(at_75$factors[[assay]]$control_ids))
        # the joint check is in the record, the value of the factors against the groups
        expect_gte(at_50$factors[[assay]]$ruv_first_pass$ruv_design_correlation, 0)
        expect_identical(at_50$factors[[assay]]$ruv_first_pass$ruv_first_pass_control_share, 0.5)
        expect_identical(at_50$factors[[assay]]$ruv_first_pass$ruv_design_correlation_refusal_domain, "outside")
    }
    expect_identical(at_50$ruv_first_pass_control_share, 0.5)
    expect_identical(at_50$factors$pos$ruv_first_pass$ruv_first_pass_estimator, "RUV-III")
    # another design records no joint check (N-09)
    all_features <- kit313Quiet(base$kernel(object, kit313LipidParameters(ruv_design = "groups_all_features"), store))
    expect_null(all_features$factors$pos$ruv_first_pass)
    # a share belongs to the first-pass design only, and to the first-pass variant
    expect_error(kit313Quiet(variant$kernel(object, kit313LipidParameters(ruv_design = "groups_all_features",
        ruv_first_pass_control_share = 0.5), store)), class = "workflow_execution_invalid")
    expect_error(kit313Quiet(base$kernel(object, kit313LipidParameters(ruv_first_pass_control_share = 0.5), store)),
        class = "workflow_execution_invalid")
    # the refusal: one assay over the bound stops the step; the message names the assay; the table is empty during the run
    planted <- kit313Limits("lipidomics", "RUV-III", 3L, 2L, 1L, 0, 0)
    local_mocked_bindings(ruvDesignCorrelationLimits = function() planted, .package = "MultiScholaR")
    stopped <- expect_error(kit313Quiet(variant$kernel(object, kit313LipidParameters(ruv_first_pass_control_share = 0.5,
        ruv_first_pass_control_min = 0L), store)), class = "ruv_factors_follow_groups")
    expect_match(conditionMessage(stopped), "assay", fixed = TRUE)
    expect_identical(stopped$omic, "lipidomics")
    expect_identical(stopped$share, 0.5)
    # a record made before replays without a refusal, and without the check: no check runs and none of its fields is recorded
    # (decision of 2026-12-05: the product is the one 0.9.1 wrote)
    withr::with_options(list(MultiScholaR.ruv_first_pass_controls = "drop_top_25"), {
        replay <- kit313Quiet(base$kernel(object, kit313LipidParameters(), store))
        expect_identical(replay$factors$pos$W, earlier$factors$pos$W)
        expect_null(replay$factors$pos$ruv_first_pass)
    })
    # the shown text of a stopped lipidomics run carries the value and the bound
    shown <- NULL
    omicsRuvRunStopped(new.env(), list(ruv_mode = "first_pass_nulls"), function(text) NULL, stopped, FALSE, function(text) shown <<- text)
    expect_match(shown, "correlation with the groups", fixed = TRUE)
})

# ---- T12 and the selection of the variant -----------------------------------------------------------------------------------

test_that("(T12) a first-pass request runs the first-pass variant with the omic's default share; every other request runs today's declaration", {
    entry <- function(name) workflowOperationEntry(name)
    choose <- function(name, parameters, omic = NULL) {
        binding <- if (!is.null(omic)) omicsDeclarationBindings()[[omic]]
        workflowRequestOperation(NULL, entry(name), NULL, parameters)
    }
    cases <- list(
        list("lipid_ruv", list(ruv_design = "first_pass_nulls"), "ruv_design"),
        list("metab_ruv", list(ruv_design = "first_pass_nulls"), "ruv_design"),
        list("trx_ruv_grid", list(ruv_design = "first_pass_nulls"), "ruv_design"),
        list("normalization-ruv", list(ruv_design = "first_pass_nulls"), "ruv_design"),
        list("protein_ruv_covariates", list(ruv_control_rule = "first_pass_drop_top_25"), "ruv_control_rule"))
    for (case in cases) {
        chosen <- choose(case[[1L]], case[[2L]])
        expect_true(all(RUV_FIRST_PASS_PARAMETERS %in% chosen$declaration$parameters), info = case[[1L]])
        expect_identical(chosen$parameters$ruv_first_pass_control_share, RUV_FIRST_PASS_EARLIER_SHARE, info = case[[1L]])
        # the floor set by KIT-313 section 5: 20 in classic proteomics, lipidomics and metabolomics, none in DIA with limpa and
        # transcriptomics (selection a6fb38f4)
        expect_identical(chosen$parameters$ruv_first_pass_control_min,
            c(lipid_ruv = 20L, metab_ruv = 20L, trx_ruv_grid = 0L, `normalization-ruv` = 20L, protein_ruv_covariates = 0L)[[case[[1L]]]],
            info = case[[1L]])
        # a share given is kept
        given <- choose(case[[1L]], c(case[[2L]], list(ruv_first_pass_control_share = 0.25)))
        expect_identical(given$parameters$ruv_first_pass_control_share, 0.25, info = case[[1L]])
        # a record made before replays at the earlier rule: no share, today's declared declaration
        withr::with_options(list(MultiScholaR.ruv_first_pass_controls = "drop_top_25"), {
            earlier <- choose(case[[1L]], case[[2L]])
            expect_false(any(RUV_FIRST_PASS_PARAMETERS %in% earlier$declaration$parameters), info = case[[1L]])
            expect_null(earlier$parameters$ruv_first_pass_control_share)
        })
    }
    # limpa names the new rule with the share
    expect_identical(choose("protein_ruv_covariates", list(ruv_control_rule = "first_pass_drop_top_25"))$parameters$ruv_control_rule,
        "first_pass_least_changed")
    # (guard) the other designs: today's declared declaration, identities and values unchanged, no share
    for (case in list(list("lipid_ruv", list(ruv_design = "groups_all_features"), omicsRuvOperation(omicsDeclarationBindings()[["lipidomics"]],
        "declared")), list("trx_ruv_grid", list(ruv_design = "groups_all_features"), trxRuvGridOperation(omicsDeclarationBindings()[["transcriptomics"]],
        "declared")), list("normalization-ruv", list(ruv_design = "groups_all_features"), diaNormalizationOperation("declared")),
        list("protein_ruv_covariates", list(ruv_control_rule = "all_features"), diaRuvCovariatesOperation("declared")))) {
        chosen <- choose(case[[1L]], case[[2L]])
        expect_identical(chosen$declaration$parameters, case[[3L]]$parameters, info = case[[1L]])
        expect_identical(chosen$parameters, case[[2L]], info = case[[1L]])
    }
})

test_that("(T6) the replay markers: every RUV step's registry declaration lists them, and a step without them replays at the earlier rule", {
    markers <- workflowReplayRuleMarkers[c("ruv_first_pass_controls", "ruv_first_pass_estimator")]
    expect_identical(markers$ruv_first_pass_controls[c("current", "earlier")], list(current = "least_changed_share", earlier = "drop_top_25"))
    expect_identical(markers$ruv_first_pass_estimator[c("current", "earlier")], list(current = "ruvs_groups", earlier = "ruvg"))
    for (name in c("lipid_ruv", "metab_ruv", "normalization-ruv", "protein_ruv_covariates", "trx_ruvs")) {
        fixed <- workflowOperationEntry(name)$declaration$fixed
        expect_identical(fixed$ruv_first_pass_controls, "least_changed_share", info = name)
        expect_identical("ruv_first_pass_estimator" %in% names(fixed), identical(name, "trx_ruvs"), info = name)
    }
    # a step recorded without the marker (a 0.9.1 step) replays under the earlier token, a step that lists it under the current
    step <- list(parameters = list())
    expect_identical(workflowReplayRule(step, "ruv_first_pass_controls"), "drop_top_25")
    expect_identical(workflowReplayRuleOptions(step, workflowOperationEntry("trx_ruvs")$declaration)[c("MultiScholaR.ruv_first_pass_controls",
        "MultiScholaR.ruv_first_pass_estimator")], list(MultiScholaR.ruv_first_pass_controls = "drop_top_25",
        MultiScholaR.ruv_first_pass_estimator = "ruvg"))
    listed <- list(parameters = list(list(name = "ruv_first_pass_controls", source = "fixed",
        value = encodeWorkflowRecordValue("least_changed_share"))))
    expect_identical(workflowReplayRule(listed, "ruv_first_pass_controls"), "least_changed_share")
    expect_true(ruvFirstPassCurrent())
    withr::with_options(list(MultiScholaR.ruv_first_pass_controls = "drop_top_25"), expect_false(ruvFirstPassCurrent()))
    # the first-pass variants declare the two parameters and the base declarations do not
    expect_true(all(RUV_FIRST_PASS_PARAMETERS %in% diaNormalizationOperation("declared", first_pass = TRUE)$parameters))
    expect_true(all(RUV_FIRST_PASS_PARAMETERS %in% diaRuvCovariatesOperation("declared", first_pass = TRUE)$parameters))
    expect_true(all(RUV_FIRST_PASS_PARAMETERS %in% trxRuvGridOperation(omicsDeclarationBindings()[["transcriptomics"]], "declared",
        first_pass = TRUE)$parameters))
    expect_false(any(RUV_FIRST_PASS_PARAMETERS %in% diaNormalizationOperation("declared")$parameters))
    expect_false(any(RUV_FIRST_PASS_PARAMETERS %in% diaRuvCovariatesOperation("declared")$parameters))
})

# ---- T11: the consumers of the rule name ---------------------------------------------------------------------------------------

test_that("(T11) the new and the earlier rule name are accepted by every consumer of the rule name", {
    expect_true(all(c("first_pass_drop_top_25", RUV_FIRST_PASS_RULE) %in% RUV_CONTROL_RULES))
    limit <- ruvFactorCountLimit(12L, 2L, 2L, 50L)
    for (rule in c("first_pass_drop_top_25", "first_pass_least_changed")) {
        resolved <- resolveRuvFactorCount("sweep_bounded", rule, limit, separation_rule = function() 2L)
        expect_identical(c(resolved$k, resolved$control_rule), c(2L, rule))
        parameters <- resolveDiaRuvRuleParameters("covariates", rule)
        expect_identical(parameters[c("ruv_control_rule", "ruv_k_rule")], list(ruv_control_rule = rule, ruv_k_rule = "sweep_bounded"))
    }
    # the first-pass parameters: shares above 0 and at most 1, a whole floor, the first-pass design only
    expect_identical(ruvFirstPassParameters(list(ruv_first_pass_control_share = 0.5), TRUE), list(share = 0.5, min = 0L))
    expect_identical(ruvFirstPassParameters(list(), TRUE), list(share = NULL, min = NULL))
    for (bad in list(0, 1.5, NA_real_, "a")) {
        expect_error(ruvFirstPassParameters(list(ruv_first_pass_control_share = bad), TRUE), class = "workflow_execution_invalid")
    }
    expect_error(ruvFirstPassParameters(list(ruv_first_pass_control_share = 0.5, ruv_first_pass_control_min = 1.5), TRUE),
        class = "workflow_execution_invalid")
    expect_error(ruvFirstPassParameters(list(ruv_first_pass_control_share = 0.5), FALSE), class = "workflow_execution_invalid")
})

# ---- T7: the text ------------------------------------------------------------------------------------------------------------------

test_that("(T7) the assumption is in the preset text of every omic, the record words, and the stopping sentence waits for an accepted stratum", {
    for (table in list(omicGuiRuvTableClassic(), omicGuiRuvTableDiaLimpa(), omicGuiRuvTableTrx(), omicGuiRuvTableFeature("lipids"))) {
        option <- Filter(function(o) identical(o$id, "first_pass_nulls"), table$options)[[1L]]
        expect_match(option$description, "Assumes that most", fixed = TRUE)
        expect_match(option$description, "changed least in a first test of the groups", fixed = TRUE)
        expect_match(option$tooltip, "Assumes that most", fixed = TRUE)
        expect_identical(option$control_rule, "first_pass_least_changed")
    }
    # the table holds accepted refusal rows (KIT-313 section 5), so the stopping sentence is part of the text
    assumption <- omicGuiRuvFirstPassAssumption("genes")
    expect_match(assumption, "at most 75% of the genes", fixed = TRUE)
    expect_match(assumption, "may stop when they do for designs it has been checked on", fixed = TRUE)
    # VAL-651 (1) (neutral wording): a stop is not a verdict on RUV, and every other option stays available
    expect_match(assumption, "A stop does not mean RUV would harm your data; every other option stays available.",
        fixed = TRUE)
    empty <- utils::head(ruvDesignCorrelationLimits(), 0L)
    local_mocked_bindings(ruvDesignCorrelationLimits = function() empty, .package = "MultiScholaR")
    expect_match(omicGuiRuvFirstPassAssumption("genes"), "may show a warning", fixed = TRUE)
    expect_no_match(omicGuiRuvFirstPassAssumption("genes"), "may stop")
    local_mocked_bindings(ruvDesignCorrelationLimits = function() kit313Limits("lipidomics", "RUV-III", 6L, 2L, 1L, 0.5, 0.8),
        .package = "MultiScholaR")
    expect_match(omicGuiRuvFirstPassAssumption("genes"), "may stop when they do for designs it has been checked on", fixed = TRUE)
    texts <- omicGuiRuvRecordTexts()
    expect_match(texts[["design_first_pass_nulls"]], "changed least", fixed = TRUE)
    expect_match(texts[["design_first_pass_nulls_earlier"]], "outside the 25% most significant", fixed = TRUE)
    expect_match(texts[["controls_first_pass"]], "changed least", fixed = TRUE)
    expect_match(texts[["controls_first_pass_earlier"]], "outside the 25%% most significant", fixed = TRUE)
    # the panel's words for the joint check
    expect_null(omicNormRuvDesignCorrelationText(NULL))
    words <- omicNormRuvDesignCorrelationText(list(ruv_design_correlation = 0.91234, ruv_design_correlation_bound = 0.8,
        ruv_design_correlation_outcome = "warning", ruv_design_correlation_warning_domain = "outside",
        ruv_design_correlation_refusal_domain = "outside"))
    expect_match(words, "0.912", fixed = TRUE)
    expect_match(words, "above 0.800", fixed = TRUE)
})

# ---- T5 (guard, N-09) for lipidomics, F2 and F4 of the implementation audit ------------------------------------------------------

test_that("(T5) lipidomics: other designs at the current rule never refuse, warn or gain a name in the product, and write no check field", {
    object <- kit313Lipid()
    store <- list(checkpoint = function(object, name) paste0("checkpoint:", name))
    base <- omicsRuvDesignOperation(omicsDeclarationBindings()[["lipidomics"]])
    # a bound that a first-pass run over these factors would refuse at: no check may read it
    planted <- kit313Limits("lipidomics", "RUV-III", 3L, 2L, 1L, 0, 0)
    local_mocked_bindings(ruvDesignCorrelationLimits = function() planted, .package = "MultiScholaR")
    supplied <- c(sprintf("pos_f%03d", 13:40), sprintf("neg_f%03d", 13:40))
    for (parameters in list(kit313LipidParameters(ruv_design = "groups_all_features"),
        kit313LipidParameters(ruv_design = "supplied_controls", ruv_control_ids = supplied))) {
        classes <- character()
        result <- NULL
        # the request path chooses the declaration and adds the supplied list's identity (the base declaration takes no list)
        chosen <- workflowRequestOperation(NULL, workflowOperationEntry("lipid_ruv"), NULL, parameters)
        kernel <- if (identical(parameters$ruv_design, "supplied_controls")) chosen$declaration$kernel else base$kernel
        run_parameters <- if (identical(parameters$ruv_design, "supplied_controls")) chosen$parameters else parameters
        # KIT-312: the quality filters leave the supplied list in the state's args, and the step refuses a state without it
        run_object <- if (identical(parameters$ruv_design, "supplied_controls")) qcSetProtected(object, supplied) else object
        utils::capture.output(withCallingHandlers(result <- kernel(run_object, run_parameters, store),
            warning = function(w) {
                classes <<- c(classes, class(w))
                invokeRestart("muffleWarning")
            }, message = function(m) invokeRestart("muffleMessage")))
        expect_false(any(c("ruv_factors_follow_groups_warning", "ruv_warning") %in% classes), info = parameters$ruv_design)
        expect_false(any(c("ruv_first_pass_control_share", "ruv_first_pass_control_min") %in% names(result)), info = parameters$ruv_design)
        expect_null(result$factors$pos$ruv_first_pass, info = parameters$ruv_design)
    }
})

test_that("(F4, VAL-592) a step recorded at the current first-pass rule without its bounds is refused at replay, never read against the live table", {
    declaration <- workflowOperationEntry("lipid_ruv")$declaration
    marker <- list(name = "ruv_first_pass_controls", source = "fixed", value = encodeWorkflowRecordValue("least_changed_share"))
    step <- list(operation = "lipid_ruv", parameters = list(marker), outcomes = list(ruv_control_rule = "first_pass_least_changed"))
    expect_error(workflowReplayRuleOptions(step, declaration), class = "ruv_first_pass_recorded_bounds_missing")
    # another design records no bounds and needs none
    other <- step
    other$outcomes <- list(ruv_control_rule = "all_features")
    expect_false("MultiScholaR.ruv_first_pass_recorded_check" %in% names(workflowReplayRuleOptions(other, declaration)))
    # an assay that the record's per-assay bounds do not name
    held <- step
    held$outcomes <- c(step$outcomes, list(ruv_design_correlation_bound_per_assay = list(pos = 0.5),
        ruv_design_correlation_refuse_bound_per_assay = list(pos = 0.9), ruv_design_correlation_warning_domain_per_assay = list(pos = "inside"),
        ruv_design_correlation_refusal_domain_per_assay = list(pos = "inside")))
    options <- workflowReplayRuleOptions(held, declaration)
    W <- cbind(as.numeric(rep(c(1, 0), each = 6L)) + 0.001 * seq_len(12L))
    groups <- rep(c("A", "B"), each = 6L)
    withr::with_options(options, {
        expect_identical(ruvDesignCorrelationCheck(W, groups, "lipidomics", "RUV-III", assay = "pos")$ruv_design_correlation_refuse_bound, 0.9)
        expect_error(ruvDesignCorrelationCheck(W, groups, "lipidomics", "RUV-III", assay = "neg"), class = "ruv_first_pass_recorded_bounds_missing")
    })
})
