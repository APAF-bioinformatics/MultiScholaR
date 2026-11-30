# KIT-291 (VAL-448, VAL-449): the optional per-feature guard on the unwanted factors W in the lipidomics and metabolomics
# groups_all_features DA. X1 (the default leaves the output and the step declaration as they were), X2 (a guard that fires
# on nothing leaves the table as it was), X3 (the residual df and the variance inflation equal hand computation, per
# comparison), X4 (one moderation over the union, limma's own). W is given directly: no RUV package is called.

k291Quiet <- function(expr) {
    con <- file(nullfile(), "w")
    sink(con)
    sink(con, type = "message")
    on.exit({
        sink(type = "message")
        sink()
        close(con)
    })
    suppressWarnings(suppressMessages(expr))
}

# Groups of `per` samples; two unwanted factors; 40 complete features, and four with a planted pattern of observed samples:
# `few` (5 samples: groups 3 and 2, W1 almost equal to the group contrast on them, so the comparison is nearly confounded
# with W1), `zero_df` (4 samples, no residual df), `one_group` (only the first group: its comparison to the others is not
# estimable) and `not_est` (2 samples: W's coefficients are not estimable, the feature is not tested).
k291Fixture <- function(groups = c("A", "B"), per = 6L, k = 2L, seed = 291L) {
    set.seed(seed)
    design <- data.frame(Sample_ID = sprintf("S%02d", seq_len(length(groups) * per)), group = rep(groups, each = per),
        stringsAsFactors = FALSE)
    n <- nrow(design)
    w <- matrix(stats::rnorm(n * k, sd = 0.3), n, k)
    if (identical(groups, c("A", "B"))) {
        w[c(1:3, 7:8), 1L] <- c(1, 1, 1, -1, -1) + stats::rnorm(5L, sd = 0.01)
    }
    w <- scale(w, center = TRUE, scale = FALSE)
    dimnames(w) <- list(design$Sample_ID, paste0("W", seq_len(k)))
    p <- 40L
    effect <- as.numeric(factor(design$group)) - 1
    y <- matrix(stats::rnorm(p, 20, 2), p, n) + outer(stats::rnorm(p, 0, 0.4), effect) + outer(stats::rnorm(p, 0, 0.5), w[, 1L]) +
        matrix(stats::rnorm(p * n, sd = 0.5), p)
    rownames(y) <- sprintf("f%03d", seq_len(p))
    colnames(y) <- design$Sample_ID
    if (identical(groups, c("A", "B"))) {
        extra <- function(name, observed) {
            row <- stats::rnorm(n, 20, 1) + 0.5 * w[, 1L]
            row[setdiff(seq_len(n), observed)] <- NA_real_
            stats::setNames(list(row), name)
        }
        rows <- c(extra("few", c(1:3, 7:8)), extra("zero_df", c(1:2, 7:8)), extra("one_group", 1:6), extra("not_est", c(1L, 7L)))
        y <- rbind(y, do.call(rbind, rows))
    }
    list(design = design, y = y, w = w, groups = groups,
        factors = function(assay) list(assay = assay, status = "ok", W = w, not_tested = character()),
        contrasts_tbl = data.frame(contrasts = paste0("group", groups[-1L], "-group", groups[1L]),
            friendly_names = paste(groups[-1L], "vs", groups[1L]), stringsAsFactors = FALSE))
}
k291Table <- function(m) {
    table <- tibble::as_tibble(as.data.frame(m, check.names = FALSE))
    table <- tibble::add_column(table, database_identifier = rownames(m), .before = 1L)
    tibble::add_column(table, name = rownames(m), .after = 1L)
}
k291Lipid <- function(mats, design) {
    methods::new("LipidomicsAssayData", lipid_data = lapply(mats, k291Table), lipid_id_column = "database_identifier",
        annotation_id_column = "name", design_matrix = design, sample_id = "Sample_ID", group_id = "group", args = list())
}
k291Metab <- function(mats, design) {
    methods::new("MetaboliteAssayData", metabolite_data = lapply(mats, k291Table), metabolite_id_column = "database_identifier",
        annotation_id_column = "name", design_matrix = design, sample_id = "Sample_ID", group_id = "group", args = list())
}
k291Run <- function(fixture, ..., omic = "lipid") {
    mats <- list(pos = fixture$y)
    factors <- list(pos = fixture$factors("pos"))
    if (identical(omic, "lipid")) {
        k291Quiet(runLipidsDA(k291Lipid(mats, fixture$design), fixture$contrasts_tbl, "~ 0 + group", 0.05, 0, TRUE, TRUE,
            ruv_factors = factors, ...))
    } else {
        k291Quiet(runMetabolitesDA(k291Metab(mats, fixture$design), fixture$contrasts_tbl, "~ 0 + group", 0.05, 0, TRUE, TRUE,
            ruv_factors = factors, ...))
    }
}
k291Long <- function(da, omic = "lipid") if (identical(omic, "lipid")) da$da_lipids_long else da$da_metabolites_long
k291IdOf <- function(omic = "lipid") if (identical(omic, "lipid")) "lipid_id" else "metabolite_id"
K291_NEW_COLUMNS <- c("ruv_w_in_model", "ruv_guard_reason", "ruv_guard_value", "ruv_n_observed", "ruv_resid_df", "ruv_vif_plain",
    "ruv_vif_relative", "ruv_var_unscaled")

# The unscaled variance of a comparison by hand, from the inverse of X'X on the columns that have an observed row.
k291HandVariance <- function(x, rows, contrast) {
    x_j <- x[rows, , drop = FALSE]
    used <- colSums(x_j != 0) > 0
    drop(t(contrast[used]) %*% solve(crossprod(x_j[, used, drop = FALSE])) %*% contrast[used])
}

test_that("X1: the default leaves the output, the columns and the declaration as they were", {
    fixture <- k291Fixture()
    plain <- k291Run(fixture)
    explicit <- k291Run(fixture, ruv_w_guard = "none")
    expect_identical(names(plain), names(explicit))
    expect_identical(plain$da_lipids_long, explicit$da_lipids_long)
    expect_false(any(K291_NEW_COLUMNS %in% names(plain$da_lipids_long)))
    expect_null(plain$ruv_w_guard_counts)
    expect_setequal(names(plain), c("theObject", "contrasts_results", "da_lipids_long", "per_assay_results", "significant_counts",
        "qvalue_warnings", "da_q_val_thresh", "treat_lfc_cutoff", "ruv_features_not_tested", "ruv_features_not_observed"))
    # the declaration: today's parameter names; the guard's two are declared only for a guarded DA
    declared <- omicsDaContrastOperation(lipidomicsDeclarationBinding, "declared")
    expect_identical(declared$parameters, c("formula", "qvalue", "lfc", "contrast", "friendly_name", "ruv_da_method"))
    guarded <- omicsDaContrastOperation(lipidomicsDeclarationBinding, "declared", guarded = TRUE)
    expect_identical(guarded$parameters, c(declared$parameters, "ruv_w_guard", "ruv_w_guard_threshold"))
    # the contrast steps name the guard only when the settings ask for one other than "none"
    contrasts <- fixture$contrasts_tbl
    settings <- list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0)
    base <- omicsDaContrastSteps(lipidomicsDeclarationBinding, settings, contrasts)
    expect_identical(omicsDaContrastSteps(lipidomicsDeclarationBinding, c(settings, list(ruv_w_guard = "none")), contrasts), base)
    named <- omicsDaContrastSteps(lipidomicsDeclarationBinding, c(settings, list(ruv_w_guard = "residual_df", ruv_w_guard_threshold = 2)),
        contrasts)
    expect_identical(named[[1L]]$parameters[c("ruv_w_guard", "ruv_w_guard_threshold")], list(ruv_w_guard = "residual_df", ruv_w_guard_threshold = 2))
    expect_identical(named[[1L]]$parameters[names(base[[1L]]$parameters)], base[[1L]]$parameters)
    expect_identical(omicsDaGuardRecord(list(list(ruv_da_method = "x"))), list())
    expect_identical(omicsDaGuardRecord(list(list(ruv_w_guard = "residual_df", ruv_w_guard_threshold = 2))),
        list(ruv_w_guard = "residual_df", ruv_w_guard_threshold = 2))
})

test_that("a guard needs factors, a valid rule and bound, and no technical replicates", {
    fixture <- k291Fixture()
    expect_error(runLipidsDA(k291Lipid(list(pos = fixture$y), fixture$design), fixture$contrasts_tbl, ruv_w_guard = "report"),
        class = "omics_ruv_w_guard_invalid")
    expect_error(omicsRuvWGuardSpec("nonsense"), class = "omics_ruv_w_guard_invalid")
    expect_error(omicsRuvWGuardSpec("residual_df", 0), class = "omics_ruv_w_guard_invalid")
    expect_error(omicsRuvWGuardSpec("residual_df", 2.5), class = "omics_ruv_w_guard_invalid")
    expect_error(omicsRuvWGuardSpec("variance_inflation", NA_real_), class = "omics_ruv_w_guard_invalid")
    expect_null(omicsRuvWGuardSpec("none"))
    expect_identical(omicsRuvWGuardSpec("report", 7)$threshold, NA_real_)
    expect_identical(omicsRuvWGuardSpec("variance_inflation", 1.5, "W1")$w_terms, "W1")
    expect_error(omicsRuvGuardedContrastsFitFn(list(uses_duplicate_correlation = TRUE), NULL, NULL, "Sample_ID", "group", "unit",
        omicsRuvWGuardSpec("report"), new.env()), class = "omics_ruv_w_guard_technical_replicates")
})

test_that("X3: the residual df and the variance inflation equal hand computation, per comparison", {
    fixture <- k291Fixture(groups = c("A", "B", "C"), per = 4L)
    design <- cbind(fixture$design, as.data.frame(fixture$w[fixture$design$Sample_ID, , drop = FALSE]))
    x <- stats::model.matrix(~ 0 + group + W1 + W2, design)
    x0 <- x[, c("groupA", "groupB", "groupC"), drop = FALSE]
    n <- nrow(x)
    observed <- list(
        complete = rep(TRUE, n),
        three = seq_len(n) %in% c(1L, 2L, 5L, 6L, 9L, 10L, 11L), # 2, 2 and 3 observed values in the groups: 7 rows, rank 5
        six = seq_len(n) %in% c(1:3, 5:7, 9:10), # 3, 3 and 2 observed values: 8 rows, rank 5
        group_c_unobserved = seq_len(n) %in% 1:8) # a whole group unobserved: 8 rows, rank 4
    seen <- do.call(rbind, observed)
    colnames(seen) <- rownames(x)
    for (comparison in list(c(groupA = -1, groupB = 1, groupC = 0), c(groupA = -1, groupB = 0, groupC = 1), c(groupA = 0, groupB = -1, groupC = 1))) {
        contrast <- c(comparison, W1 = 0, W2 = 0)[colnames(x)]
        got <- omicsRuvWGuardDiagnostics(x, x0, seen, contrast)
        reference <- k291HandVariance(x, rep(TRUE, n), contrast) / k291HandVariance(x0, rep(TRUE, n), contrast[colnames(x0)])
        expect_identical(got$resid_df, c(n - 5L, 2L, 3L, 4L))
        expect_identical(got$n_observed, c(12L, 7L, 8L, 8L))
        for (feature in rownames(got)) {
            rows <- unname(seen[feature, ])
            # a comparison that involves the unobserved group is not estimable on that feature
            estimable <- !(feature == "group_c_unobserved" && comparison[["groupC"]] != 0)
            expect_identical(got[feature, "estimable"], estimable)
            if (!estimable) {
                expect_true(is.na(got[feature, "vif_plain"]))
                next
            }
            plain <- k291HandVariance(x, rows, contrast) / k291HandVariance(x0, rows, contrast[colnames(x0)])
            expect_equal(got[feature, "vif_plain"], plain, tolerance = 1e-8)
            expect_equal(got[feature, "vif_relative"], plain / reference, tolerance = 1e-8)
        }
        # the complete feature has relative inflation 1 by definition
        expect_equal(got["complete", "vif_relative"], 1, tolerance = 1e-10)
    }
    # no factors (k = 0 for the matrix handed over): the ratio is 1 everywhere
    expect_equal(omicsRuvWGuardDiagnostics(x0, x0, seen, c(groupA = -1, groupB = 1, groupC = 0))$vif_relative[1:3], c(1, 1, 1))
    # the decision
    diagnostics <- omicsRuvWGuardDiagnostics(x, x0, seen, c(c(groupA = -1, groupB = 1, groupC = 0), W1 = 0, W2 = 0)[colnames(x)])
    by_df <- omicsRuvWGuardDecision(diagnostics, omicsRuvWGuardSpec("residual_df", 3))
    expect_identical(by_df$fails, diagnostics$resid_df < 3L & diagnostics$estimable)
    expect_identical(by_df$reason, ifelse(by_df$fails, "residual_df", ""))
    by_vif <- omicsRuvWGuardDecision(diagnostics, omicsRuvWGuardSpec("variance_inflation", 1.01))
    expect_identical(by_vif$fails, !is.na(diagnostics$vif_relative) & diagnostics$vif_relative > 1.01 & diagnostics$estimable)
    expect_false(any(omicsRuvWGuardDecision(diagnostics, omicsRuvWGuardSpec("report"))$fails))
    expect_false(by_vif$fails[1L])
})

test_that("IR1-01: the fit's own coefficient decides estimability, and a finite coefficient with a huge variance fails the guard", {
    fixture <- k291Fixture(groups = c("A", "B", "C"), per = 4L)
    design <- cbind(fixture$design, as.data.frame(fixture$w[fixture$design$Sample_ID, , drop = FALSE]))
    x <- stats::model.matrix(~ 0 + group + W1 + W2, design)
    x0 <- x[, 1:3, drop = FALSE]
    # `thin` sees one sample in each group: the guard's own SVD test calls B - A not estimable on it
    seen <- rbind(complete = rep(TRUE, 12L), thin = seq_len(12L) %in% c(1L, 5L, 9L))
    colnames(seen) <- rownames(x)
    contrast <- c(groupA = -1, groupB = 1, groupC = 0, W1 = 0, W2 = 0)[colnames(x)]
    own <- omicsRuvWGuardDiagnostics(x, x0, seen, contrast)
    expect_false(own["thin", "estimable"])
    # the variance the fit formed (limma's exact contrast step): finite for `thin` although the SVD test said no
    huge <- omicsRuvWGuardDiagnostics(x, x0, seen, contrast, var_with_w = c(0.5, 1e12))
    expect_true(all(huge$estimable))
    expect_true(is.finite(huge["thin", "vif_relative"]) && huge["thin", "vif_relative"] > 1e6)
    expect_equal(huge["complete", "var_unscaled"], 0.5)
    expect_identical(omicsRuvWGuardDecision(huge, omicsRuvWGuardSpec("variance_inflation", 3))$fails, c(FALSE, TRUE))
    # an infinite variance is infinite inflation; a missing one is a comparison the fit does not estimate
    infinite <- omicsRuvWGuardDiagnostics(x, x0, seen, contrast, var_with_w = c(0.5, Inf))
    expect_identical(infinite$vif_relative[[2L]], Inf)
    expect_identical(omicsRuvWGuardDecision(infinite, omicsRuvWGuardSpec("variance_inflation", 1000))$fails, c(FALSE, TRUE))
    missing <- omicsRuvWGuardDiagnostics(x, x0, seen, contrast, var_with_w = c(0.5, NA_real_))
    expect_identical(missing$estimable, c(TRUE, FALSE))
    expect_identical(omicsRuvWGuardDecision(missing, omicsRuvWGuardSpec("residual_df", 5))$fails, c(FALSE, FALSE))
})

test_that("a planted feature fails the right guard, the table says so, and k = 0 or a passing guard changes nothing (X2)", {
    for (omic in c("lipid", "metab")) {
        fixture <- k291Fixture()
        id <- k291IdOf(omic)
        none <- k291Long(k291Run(fixture, omic = omic), omic)
        report <- k291Long(k291Run(fixture, ruv_w_guard = "report", omic = omic), omic)
        expect_true(all(K291_NEW_COLUMNS %in% names(report)))
        expect_equal(report[, names(none)], none)
        expect_true(all(report$ruv_w_in_model, na.rm = TRUE))
        expect_false("not_est" %in% report[[id]])
        few <- report[report[[id]] == "few", ]
        expect_identical(few$ruv_resid_df, 1L)
        expect_gt(few$ruv_vif_relative, 3)
        expect_equal(report$ruv_vif_relative[report[[id]] == "f001"], 1, tolerance = 1e-10)
        # residual df: `few` (1) and `zero_df` (0) fail a bound of 2; `one_group` is not estimable for the comparison and stays untested
        by_df <- k291Run(fixture, ruv_w_guard = "residual_df", ruv_w_guard_threshold = 2, omic = omic)
        long <- k291Long(by_df, omic)
        expect_setequal(long[[id]][which(!long$ruv_w_in_model)], c("few", "zero_df"))
        expect_identical(long$ruv_guard_reason[match(c("few", "zero_df", "f001"), long[[id]])], c("residual_df", "residual_df", ""))
        expect_identical(long$ruv_guard_value[match("few", long[[id]])], 1)
        expect_identical(by_df$ruv_w_guard_counts$pos[[1L]]$without_w[["residual_df"]], 2L)
        expect_identical(by_df$ruv_w_guard_counts$pos[[1L]]$with_w, by_df$ruv_w_guard_counts$pos[[1L]]$features - 2L)
        expect_setequal(long[[id]], none[[id]])
        # the guard fires on nothing at a bound of 1 residual df for the passing features: their rows equal "none"'s only up to the prior
        by_vif <- k291Long(k291Run(fixture, ruv_w_guard = "variance_inflation", ruv_w_guard_threshold = 3, omic = omic), omic)
        expect_true("few" %in% by_vif[[id]][which(!by_vif$ruv_w_in_model)])
        expect_false("f001" %in% by_vif[[id]][which(!by_vif$ruv_w_in_model)])
        expect_identical(by_vif$ruv_guard_reason[match("few", by_vif[[id]])], "variance_inflation")
        # X2: a guard that fires on no feature gives the table of "none"
        quiet <- k291Long(k291Run(fixture, ruv_w_guard = "variance_inflation", ruv_w_guard_threshold = 1e9, omic = omic), omic)
        expect_equal(quiet[, names(none)], none)
        expect_true(all(quiet$ruv_w_in_model, na.rm = TRUE))
    }
    # the warning of its own class names the count; a report raises none
    fixture <- k291Fixture()
    mats <- list(pos = fixture$y)
    object <- k291Lipid(mats, fixture$design)
    expect_warning(suppressMessages(runLipidsDA(object, fixture$contrasts_tbl, "~ 0 + group", 0.05, 0, TRUE, TRUE,
        ruv_factors = list(pos = fixture$factors("pos")), ruv_w_guard = "residual_df", ruv_w_guard_threshold = 2)),
        class = "omics_ruv_w_guard_features", regexp = "2 of")
})

test_that("X2: an assay without factors is as it was whatever the guard", {
    fixture <- k291Fixture()
    mats <- list(pos = fixture$y)
    object <- k291Lipid(mats, fixture$design)
    none_factors <- list(pos = list(assay = "pos", status = "none", W = NULL, not_tested = character()))
    base <- k291Quiet(runLipidsDA(object, fixture$contrasts_tbl, "~ 0 + group", 0.05, 0, TRUE, TRUE, ruv_factors = none_factors))
    guarded <- k291Quiet(runLipidsDA(object, fixture$contrasts_tbl, "~ 0 + group", 0.05, 0, TRUE, TRUE, ruv_factors = none_factors,
        ruv_w_guard = "variance_inflation", ruv_w_guard_threshold = 1.5))
    expect_equal(guarded$da_lipids_long, base$da_lipids_long)
    expect_false(any(K291_NEW_COLUMNS %in% names(guarded$da_lipids_long)))
})

test_that("X3 and X4: each comparison is decided alone, and the union is moderated once, as limma does", {
    fixture <- k291Fixture(groups = c("A", "B", "C"), per = 4L)
    # `thin_c`: four values in each of the first two groups and two in the third, so 5 residual df against 7 for a complete feature
    thin <- fixture$y[1L, ]
    thin[c(11L, 12L)] <- NA_real_
    fixture$y <- rbind(fixture$y, thin_c = thin)
    contrasts_tbl <- data.frame(contrasts = c("groupB-groupA", "groupC-groupA", "groupC-groupB"),
        friendly_names = c("B vs A", "C vs A", "C vs B"), stringsAsFactors = FALSE)
    fixture$contrasts_tbl <- contrasts_tbl
    # each comparison carries its own decision, and its own counts
    by_vif <- k291Run(fixture, ruv_w_guard = "variance_inflation", ruv_w_guard_threshold = 1.05, omic = "metab")
    long <- k291Long(by_vif, "metab")
    per_comparison <- split(long, long$comparison)
    expect_setequal(names(per_comparison), contrasts_tbl$contrasts)
    for (comparison in names(per_comparison)) {
        table <- per_comparison[[comparison]]
        expect_identical(table$ruv_w_in_model, !(!is.na(table$ruv_vif_relative) & table$ruv_vif_relative > 1.05))
        expect_identical(by_vif$ruv_w_guard_counts$pos[[comparison]]$without_w[["variance_inflation"]], sum(!table$ruv_w_in_model))
    }
    # IR1-03: the merged fit has no joint model's fields, and each comparison's own moderation is kept
    merged <- by_vif$contrasts_results$pos
    for (field in c("F", "F.p.value", "cov.coefficients")) expect_null(merged$fit.eb[[field]])
    expect_setequal(names(merged$ruv_w_guard$moderation), contrasts_tbl$contrasts)
    for (moderation in merged$ruv_w_guard$moderation) expect_true(all(c("sigma", "df.residual", "s2.prior", "df.prior") %in% names(moderation)))
    # the guarded table of one comparison equals the hand-built union moderated once
    one <- fixture
    one$contrasts_tbl <- contrasts_tbl[3L, ]
    got <- k291Long(k291Run(one, ruv_w_guard = "residual_df", ruv_w_guard_threshold = 6, omic = "metab"), "metab")
    expect_identical(got$metabolite_id[which(!got$ruv_w_in_model)], "thin_c")
    design <- cbind(one$design, as.data.frame(one$w[one$design$Sample_ID, , drop = FALSE]))
    x <- stats::model.matrix(~ 0 + group + W1 + W2, design)
    values <- one$y[got$metabolite_id, rownames(x), drop = FALSE]
    contrast <- matrix(c(0, -1, 1, 0, 0), dimnames = list(colnames(x), "groupC-groupB"))
    with_w <- limma::contrasts.fit(limma::lmFit(values, x), contrast)
    refit <- limma::lmFit(values, limma::contrastAsCoef(x, contrast)$design)
    with_w$coefficients[, 1L] <- refit$coefficients[, 1L]
    with_w$stdev.unscaled[, 1L] <- refit$stdev.unscaled[, 1L]
    failing <- which(!got$ruv_w_in_model)
    x0 <- x[, 1:3, drop = FALSE]
    values_0 <- values[failing, , drop = FALSE]
    fit_0 <- limma::lmFit(values_0, x0)
    exact_0 <- limma::lmFit(values_0, limma::contrastAsCoef(x0, contrast[1:3, , drop = FALSE])$design)
    with_w$coefficients[failing, 1L] <- exact_0$coefficients[, 1L]
    with_w$stdev.unscaled[failing, 1L] <- exact_0$stdev.unscaled[, 1L]
    with_w$sigma[failing] <- fit_0$sigma
    with_w$df.residual[failing] <- fit_0$df.residual
    moderated <- limma::eBayes(with_w, trend = TRUE, robust = TRUE)
    expected <- limma::topTable(moderated, coef = 1L, number = Inf)
    at <- match(got$metabolite_id, rownames(expected))
    expect_equal(got$logFC, expected$logFC[at], tolerance = 1e-10)
    expect_equal(got$P.Value, expected$P.Value[at], tolerance = 1e-10)
    expect_equal(got$t, expected$t[at], tolerance = 1e-10)
    valid <- is.finite(got$P.Value)
    q_reference <- tryCatch(qvalue::qvalue(got$P.Value[valid])$qvalues, error = function(e) stats::p.adjust(got$P.Value[valid], "BH"))
    expect_equal(got$fdr_qvalue[valid], q_reference, tolerance = 1e-10)
    expect_equal(got$fdr_value_bh[valid], stats::p.adjust(got$P.Value[valid], "BH"), tolerance = 1e-10)
    # the moderation was one: the prior of the returned fit is limma's on the union
    returned <- k291Run(one, ruv_w_guard = "residual_df", ruv_w_guard_threshold = 6, omic = "metab")$contrasts_results$pos$fit.eb
    at_returned <- match(rownames(moderated$coefficients), rownames(returned$coefficients))
    per_feature <- function(x) if (length(x) == nrow(returned$coefficients)) x[at_returned] else x
    expect_equal(per_feature(returned$s2.prior), moderated$s2.prior, tolerance = 1e-10)
    expect_equal(per_feature(returned$df.prior), moderated$df.prior, tolerance = 1e-10)
    # a failing feature's fold change is the group model's: the difference of the observed means
    observed <- values[failing[[1L]], ]
    group <- design$group[match(colnames(values), design$Sample_ID)]
    expect_equal(got$logFC[failing[[1L]]], mean(observed[group == "C"], na.rm = TRUE) - mean(observed[group == "B"], na.rm = TRUE),
        tolerance = 1e-10)
})
