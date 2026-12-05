# KIT-303 (VAL-499, VAL-500, VAL-501, VAL-492, VAL-490): the legacy subtract-then-test route takes the factors RUV-III-C removed
# from the test's residual degrees of freedom and variance ("(a1)"); it is refused when the formula has terms outside RUV's
# replicate sets, not adjusted for technical-replicate designs, and adjusted anyway (with a note) when runs were removed after RUV.
# Failing first: none of these functions or arguments exist before the change.

kit303Quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

# A planted limma fit: 200 features, two groups of six, per-feature scales (a finite empirical-Bayes prior).
kit303Planted <- function(n_features = 200L, seed = 303001L) {
    set.seed(seed)
    group <- factor(rep(c("A", "B"), each = 6L))
    X <- stats::model.matrix(~ 0 + group)
    Y <- matrix(stats::rnorm(n_features * 12L), n_features, dimnames = list(sprintf("f%03d", seq_len(n_features)), sprintf("S%02d", 1:12)))
    Y <- Y * exp(stats::rnorm(n_features, 0, 0.5))
    Y[1:20, 7:12] <- Y[1:20, 7:12] + 1
    list(Y = Y, X = X, design = data.frame(Sample_ID = colnames(Y), group = as.character(group), stringsAsFactors = FALSE))
}

test_that("KIT-303 a1: the adjusted fit has df d - k and sigma^2 = RSS / (d - k), and k = 0 changes nothing", {
    p <- kit303Planted()
    fit <- limma::lmFit(p$Y, p$X)
    adjusted <- ruvAdjustFitForRemovedFactors(fit, 2L)
    d <- fit$df.residual
    rss <- fit$sigma^2 * d
    expect_equal(unname(adjusted$df.residual), unname(d - 2L))
    expect_equal(unname(adjusted$sigma^2), unname(rss / (d - 2L)), tolerance = 1e-12)
    expect_identical(adjusted$ruv_removed_k, 2L)
    expect_length(adjusted$ruv_not_tested, 0L)
    expect_identical(ruvAdjustFitForRemovedFactors(fit, 0L), fit)
})

test_that("KIT-303 a1: the moderated p-value equals the closed form from the adjusted fit's own prior", {
    p <- kit303Planted()
    adjusted <- ruvAdjustFitForRemovedFactors(limma::lmFit(p$Y, p$X), 2L)
    contrast <- limma::makeContrasts(contrasts = "groupB-groupA", levels = colnames(p$X))
    eb <- limma::eBayes(limma::contrasts.fit(adjusted, contrast), trend = FALSE, robust = FALSE)
    post <- (eb$df.prior * eb$s2.prior + adjusted$df.residual * adjusted$sigma^2) / (eb$df.prior + adjusted$df.residual)
    t_hand <- eb$coefficients[, 1L] / (sqrt(post) * eb$stdev.unscaled[, 1L])
    p_hand <- 2 * stats::pt(-abs(t_hand), eb$df.prior + adjusted$df.residual)
    expect_equal(unname(p_hand), unname(eb$p.value[, 1L]), tolerance = 1e-10)
    nominal <- limma::eBayes(limma::contrasts.fit(limma::lmFit(p$Y, p$X), contrast), trend = FALSE, robust = FALSE)
    # the adjustment raises the p-values of the features that carry no effect
    expect_gt(mean(eb$p.value[21:200, 1L] < 0.05), 0)
    expect_lt(mean(eb$p.value[21:200, 1L] < 0.05), mean(nominal$p.value[21:200, 1L] < 0.05) + 1e-12)
})

test_that("KIT-303 a1: a feature with d - k < 1 is marked not tested (Amean NA), or dropped", {
    p <- kit303Planted()
    Y <- p$Y
    Y[5L, c(1:5, 7:11)] <- NA_real_   # two values left, one per group: d = 0
    Y[6L, c(1:4, 7:10)] <- NA_real_   # four values, two per group: d = 2
    fit <- limma::lmFit(Y, p$X)
    adjusted <- ruvAdjustFitForRemovedFactors(fit, 2L)
    expect_setequal(adjusted$ruv_not_tested, c("f005", "f006"))
    expect_true(all(is.na(adjusted$Amean[c(5L, 6L)])))
    expect_identical(unname(adjusted$df.residual[c(5L, 6L)]), c(0, 0))
    dropped <- ruvAdjustFitForRemovedFactors(fit, 2L, drop = TRUE)
    expect_false(any(c("f005", "f006") %in% rownames(dropped$coefficients)))
    expect_equal(nrow(dropped$coefficients), nrow(fit$coefficients) - 2L)
})

test_that("KIT-303 a1: runTestsContrasts with ruv_removed_k equals the closed form, with k = 0 as before, and lists the untested", {
    p <- kit303Planted()
    Y <- p$Y
    Y[5L, c(1:5, 7:11)] <- NA_real_
    dm <- p$design
    rownames(dm) <- dm$Sample_ID
    call <- function(k) kit303Quiet(runTestsContrasts(Y, contrast_strings = "groupB-groupA", design_matrix = dm,
        formula_string = "~ 0 + group", treat_lfc_cutoff = NA, eBayes_trend = FALSE, eBayes_robust = FALSE, group_id = "group",
        technical_replicate_id = "replicates", ruv_removed_k = k))
    zero <- call(0L)
    two <- call(2L)
    reference <- ruvAdjustFitForRemovedFactors(limma::lmFit(Y, p$X), 2L)
    contrast <- limma::makeContrasts(contrasts = "groupB-groupA", levels = colnames(p$X))
    eb <- limma::eBayes(limma::contrasts.fit(reference[-5L, ], contrast), trend = FALSE, robust = FALSE)
    table <- two$results[[1L]]
    expect_equal(unname(table[rownames(eb$coefficients), "raw_pvalue"]), unname(eb$p.value[, 1L]), tolerance = 1e-10)
    expect_true("f005" %in% two$features_without_values)
    expect_false("f005" %in% zero$features_without_values)
    # k = 0 is the head's test: raw p-values are not larger than the adjusted ones for the features without effect
    z <- zero$results[[1L]]
    common <- setdiff(rownames(eb$coefficients)[21:199], "f005")
    expect_true(mean(table[common, "raw_pvalue"] >= z[common, "raw_pvalue"] - 1e-12, na.rm = TRUE) > 0.95)
})

test_that("KIT-303 K303I-01: only the fixed key ruv_correction_applied is read; the config section and the caller-named keys are not", {
    expect_identical(ruvRecordedK(list(ruv_correction_applied = list(k = 3L, grouping = "g"))), 3L)
    expect_identical(ruvRecordedK(list(ruv_correction_applied = list(k = list(pos = 1L, neg = 2L)))), 0L)
    expect_identical(ruvRecordedK(list(ruv_correction_applied = list(k = list(pos = 1L, neg = 2L))), "neg"), 2L)
    expect_identical(ruvRecordedK(list(ruv_correction_applied = list(k = list(pos = 1L, neg = 2L))), "other"), 0L)
    # the configuration's default, the top-level and the caller-named records are ignored
    expect_identical(ruvRecordedK(list(ruvIII_C_Varying = list(ruv_number_k = 5L))), 0L)
    expect_identical(ruvRecordedK(list(ruvIII_C_VaryingFn = list(ruv_number_k = 2L), ruv_number_k = 4L)), 0L)
    expect_identical(ruvRecordedK(list()), 0L)
    expect_identical(ruvRecordedGrouping(list(ruv_correction_applied = list(k = 1L, grouping = "batch_set")), "group"), "batch_set")
    expect_identical(ruvRecordedGrouping(list(ruvIII_C_Varying = list(ruv_grouping_variable = "x")), "group"), "group")
})

# --- e1 to e4: the guard ---------------------------------------------------------------------------------------------------

kit303Design <- function() {
    data.frame(Sample_ID = sprintf("S%02d", 1:12), group = rep(c("A", "B"), each = 6L),
        batch = rep(c("x", "y"), 6L), replicates = sprintf("%s_%d", rep(c("A", "B"), each = 6L), rep(1:3, each = 2L, times = 2L)),
        stringsAsFactors = FALSE)
}

test_that("KIT-303 e1: a formula term outside RUV's replicate sets is refused with a classed error, per omic wording", {
    design <- kit303Design()
    for (omic in c("proteomics", "limpa", "lipidomics", "metabolomics")) {
        expect_error(ruvDaAdjustmentStatus(design, "~ 0 + group + batch", 2L, "group", "group", "no_such_column", omic = omic),
            class = "ruv_legacy_formula_outside_replicate_sets", info = omic)
    }
    message_lipid <- tryCatch(ruvDaAdjustmentStatus(design, "~ 0 + group + batch", 2L, "group", "group", "no_such_column", omic = "lipidomics"),
        error = function(e) conditionMessage(e))
    message_prot <- tryCatch(ruvDaAdjustmentStatus(design, "~ 0 + group + batch", 2L, "group", "group", "no_such_column", omic = "proteomics"),
        error = function(e) conditionMessage(e))
    expect_match(message_prot, "default option")
    expect_match(message_lipid, "without RUV")
    # the groups alone, and a term constant within each replicate set, are not refused
    expect_identical(ruvDaAdjustmentStatus(design, "~ 0 + group", 2L, "group", "group", "no_such_column")$status, "applied")
    design$sex <- rep(c("f", "m"), each = 6L)
    expect_identical(ruvDaAdjustmentStatus(design, "~ 0 + group + sex", 2L, "group", "group", "no_such_column")$status, "applied")
    # no RUV step recorded: nothing is decided, nothing refused
    expect_identical(ruvDaAdjustmentStatus(design, "~ 0 + group + batch", 0L, "group", "group", "no_such_column")$status, "none")
})

test_that("KIT-303 e2: runs removed after RUV still get df - k, with a note that says the adjustment is conservative", {
    status <- ruvDaAdjustmentStatus(kit303Design()[-12L, ], "~ 0 + group", 2L, "group", "group", "no_such_column")
    expect_identical(status$status, "applied")
    expect_identical(status$k_apply, 2L)
    expect_match(status$caveat, "removed after RUV the adjustment is conservative")
})

test_that("KIT-303 K303I-03: with technical replicates the nesting is checked against RUV's units, not the groups", {
    design <- kit303Design()
    design$unit_covariate <- rep(c("p", "q", "p", "q", "p", "q"), each = 2L)   # constant within each unit, varies within a group
    ok <- ruvDaAdjustmentStatus(design, "~ 0 + group + unit_covariate", 2L, "group", "group", "replicates",
        replicate_structure = "technical_replicates")
    expect_identical(ok$status, "technical_replicates_no_adjustment")
    expect_error(ruvDaAdjustmentStatus(design, "~ 0 + group + batch", 2L, "group", "group", "replicates",
        replicate_structure = "technical_replicates"), class = "ruv_legacy_formula_outside_replicate_sets")
})

test_that("KIT-303 R1-03: the replicate sets come from the record's structure: where RUV used the groups, a unit-level term is refused", {
    design <- kit303Design()
    design$unit_covariate <- rep(c("p", "q", "p", "q", "p", "q"), each = 2L)   # constant within units, varying within groups
    # lipidomics, metabolomics and peptide RUV record no structure (they use the grouping variable): refused
    for (omic in c("lipidomics", "metabolomics")) {
        expect_error(ruvDaAdjustmentStatus(design, "~ 0 + group + unit_covariate", 2L, "group", "group", "replicates", omic = omic),
            class = "ruv_legacy_formula_outside_replicate_sets", info = omic)
        expect_error(ruvDaAdjustmentStatus(design, "~ 0 + group + unit_covariate", 2L, "group", "group", "replicates", omic = omic,
            replicate_structure = "group"), class = "ruv_legacy_formula_outside_replicate_sets", info = omic)
    }
    # proteomics recorded the units: the same term is inside RUV's replicate sets
    expect_identical(ruvRecordedStructure(list(ruv_correction_applied = list(k = 2L, replicate_structure = "technical_replicates"))),
        "technical_replicates")
    expect_true(is.na(ruvRecordedStructure(list(ruv_correction_applied = list(k = 2L, replicate_structure = NA_character_)))))
    expect_true(is.na(ruvRecordedStructure(list())))
})

test_that("KIT-303 R1-05: the peptide-to-protein roll-ups clear the applied-correction record", {
    args <- list(globalParameters = list(workflow_type = "DIA"), ruv_correction_applied = list(k = 2L, grouping = "group"))
    cleared <- ruvClearCorrectionRecord(args)
    expect_null(cleared$ruv_correction_applied)
    expect_identical(cleared$globalParameters, args$globalParameters)
    expect_identical(ruvRecordedK(cleared), 0L)
    # the two places that build a protein object from a peptide object call it
    roll_up <- paste(deparse(MultiScholaR:::computeDIAReferenceIQRollup), collapse = "\n")
    expect_match(roll_up, "ruvClearCorrectionRecord(peptideS4@args)", fixed = TRUE)
    limpa <- paste(deparse(methods::getMethod("proteinMissingValueImputationLimpa", "PeptideQuantitativeData")@.Data), collapse = "\n")
    expect_match(limpa, "ruvClearCorrectionRecord(theObject@args)", fixed = TRUE)
})

test_that("KIT-303 e3: a design with technical replicates is not adjusted, with a log note", {
    status <- ruvDaAdjustmentStatus(kit303Design(), "~ 0 + group", 2L, "group", "group", "replicates")
    expect_identical(status$status, "technical_replicates_no_adjustment")
    expect_identical(status$k_apply, 0L)
    expect_identical(status$k_recorded, 2L)
    expect_match(status$note, "technical replicates")
})

test_that("KIT-303 e4: the recorded k travels in the status, and a plain design applies it", {
    status <- ruvDaAdjustmentStatus(kit303Design(), "~ 0 + group", 3L, "group", "group", "no_such_column")
    expect_identical(c(status$k_apply, status$k_recorded), c(3L, 3L))
    expect_match(status$note, "allows for the 3 unwanted factors removed from each feature")
})

# --- the S4 route: lipidomics ---------------------------------------------------------------------------------------------

kit303LipidObject <- function(batch = FALSE) {
    set.seed(303002L)
    p <- 60L
    design <- data.frame(Sample_ID = sprintf("S%02d", 1:12), group = rep(c("A", "B"), each = 6L), stringsAsFactors = FALSE)
    if (batch) design$batch <- rep(c("x", "y"), 6L)
    f <- stats::residuals(stats::lm(stats::rnorm(12L) ~ factor(design$group)))
    f <- f / sqrt(mean(f^2))
    tables <- lapply(c(pos = "pos", neg = "neg"), function(assay) {
        effect <- c(rep(1, 6L), rep(-1, 6L), rep(0, p - 12L))
        y <- stats::rnorm(p, 20, 2) + outer(effect, as.numeric(design$group == "B")) + outer(stats::rnorm(p, sd = 0.6), f) +
            matrix(stats::rnorm(p * 12L, sd = 0.5), p)
        dimnames(y) <- list(sprintf("%s_f%03d", assay, seq_len(p)), design$Sample_ID)
        table <- tibble::as_tibble(as.data.frame(y, check.names = FALSE))
        table <- tibble::add_column(table, database_identifier = rownames(y), .before = 1L)
        tibble::add_column(table, name = rownames(y), .after = 1L)
    })
    methods::new("LipidomicsAssayData", lipid_data = tables, lipid_id_column = "database_identifier", annotation_id_column = "name",
        design_matrix = design, sample_id = "Sample_ID", group_id = "group", args = list())
}

kit303Contrasts <- function() data.frame(contrasts = "groupB-groupA", friendly_names = "B_vs_A", stringsAsFactors = FALSE)

test_that("KIT-303: the legacy lipidomics DA after RUV-III-C takes k from the object, reports it, and equals the closed-form test", {
    object <- kit303LipidObject()
    ctrl <- lapply(c(pos = "pos", neg = "neg"), function(a) sprintf("%s_f%03d", a, 1:60))
    corrected <- kit303Quiet(ruvIII_C_Varying(object, ruv_grouping_variable = "group", ruv_number_k = list(pos = 1L, neg = 1L), ctrl = ctrl))
    expect_identical(ruvRecordedK(corrected@args, "pos"), 1L)
    result <- kit303Quiet(runLipidsDA(corrected, kit303Contrasts(), "~ 0 + group", 0.05, 0, FALSE, FALSE))
    expect_identical(result$ruv_df_adjustment$pos$k_apply, 1L)
    expect_identical(result$ruv_df_adjustment$neg$status, "applied")
    # the p-value of one assay equals the same test called with the removed factor given
    samples <- corrected@design_matrix$Sample_ID
    values <- as.matrix(as.data.frame(corrected@lipid_data$pos[, samples], check.names = FALSE))
    rownames(values) <- corrected@lipid_data$pos$database_identifier
    direct <- kit303Quiet(runTestsContrastsLipidDA(values, "groupB-groupA", corrected@design_matrix, "~ 0 + group", "Sample_ID",
        eBayes_trend = FALSE, eBayes_robust = FALSE, group_id = "group", technical_replicate_id = NULL, ruv_removed_k = 1L))
    long <- result$da_lipids_long
    long <- long[long$assay == "pos", ]
    expect_equal(unname(long$P.Value[match(rownames(direct$results[[1L]]), long$lipid_id)]), unname(direct$results[[1L]]$P.Value), tolerance = 1e-10)
    # without a RUV step recorded nothing is adjusted and nothing is reported
    plain <- kit303Quiet(runLipidsDA(object, kit303Contrasts(), "~ 0 + group", 0.05, 0, FALSE, FALSE))
    expect_null(plain$ruv_df_adjustment)
})

test_that("KIT-303 e1: the lipidomics legacy DA after RUV-III-C is refused when the formula has a batch term (not swallowed as a failed assay)", {
    object <- kit303LipidObject(batch = TRUE)
    ctrl <- lapply(c(pos = "pos", neg = "neg"), function(a) sprintf("%s_f%03d", a, 1:60))
    corrected <- kit303Quiet(ruvIII_C_Varying(object, ruv_grouping_variable = "group", ruv_number_k = list(pos = 1L, neg = 1L), ctrl = ctrl))
    expect_error(kit303Quiet(runLipidsDA(corrected, kit303Contrasts(), "~ 0 + group + batch", 0.05, 0, FALSE, FALSE)),
        class = "ruv_legacy_formula_outside_replicate_sets")
    # the same formula without a RUV step is tested as it always was
    expect_error(kit303Quiet(runLipidsDA(object, kit303Contrasts(), "~ 0 + group + batch", 0.05, 0, FALSE, FALSE)), NA)
})
