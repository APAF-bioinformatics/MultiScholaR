# KIT-303 K303I-01 (implementation audit): the legacy test reads the correction RUV-III-C APPLIED from the fixed key
# `args$ruv_correction_applied`, not from the configuration's [ruvIII_C_Varying] section (a default of 5 that no step updates) and not
# from the caller-named key (`ruvIII_C_VaryingFn`, the alias the GUI and DIA paths use). Cases (a) to (e) of the audit, criterion 8(b)
# (equal to the stage-2 prototype to 1e-10 with missing values) and the limpa correction branch (K303I-05).

kit303aQuiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

# A classic proteomics fixture: 300 proteins, 6 + 6 samples, one unwanted factor, 2 % missing; the object is created the way the app
# creates it: `args` is the configuration list, whose [ruvIII_C_Varying] section holds the default k of 5.
kit303aFixture <- function(seed = 303101L, proteins = 300L, per_group = 6L, missing = 0.02) {
    set.seed(seed)
    groups <- rep(c("control", "treated"), each = per_group)
    n <- length(groups)
    mu <- stats::rnorm(proteins, 22, 2)
    effect <- numeric(proteins)
    effect[sample.int(proteins, 60L)] <- 1
    w <- stats::residuals(stats::lm(stats::rnorm(n) ~ factor(groups)))
    w <- w / stats::sd(w)
    x <- matrix(mu, proteins, n) + outer(effect, as.numeric(groups == "treated")) + outer(stats::rnorm(proteins, 0, 0.7), w) +
        matrix(stats::rnorm(proteins * n, sd = 0.5), proteins, n)
    if (missing > 0) x[stats::runif(length(x)) < missing] <- NA_real_
    dimnames(x) <- list(sprintf("PG_%05d", seq_len(proteins)), sprintf("run_%03d", seq_len(n)))
    design <- data.frame(Run = colnames(x), group = groups, replicates = seq_len(n), tech_rep_group = paste0("u", seq_len(n)),
        stringsAsFactors = FALSE)
    list(x = x, design = design)
}

kit303aObject <- function(fixture, extra_args = list()) {
    x <- fixture$x
    quant <- as.data.frame(c(list(Protein.Group = rownames(x)), as.data.frame(x)), check.names = FALSE, stringsAsFactors = FALSE)
    config <- list(globalParameters = list(workflow_type = "LFQ"),
        ruvIII_C_Varying = list(ruv_number_k = 5L, ruv_grouping_variable = "group", ctrl = NULL))
    methods::new("ProteinQuantitativeData", protein_quant_table = quant, protein_id_column = "Protein.Group",
        protein_id_table = data.frame(Protein.Group = rownames(x), stringsAsFactors = FALSE), design_matrix = fixture$design,
        sample_id = "Run", group_id = "group", technical_replicate_id = "tech_rep_group", args = c(config, extra_args))
}

kit303aDa <- function(object, formula = "~ 0 + group") {
    messages <- character()
    result <- NULL
    withCallingHandlers(
        utils::capture.output(result <- suppressWarnings(differentialAbundanceAnalysis(object,
            contrasts_tbl = data.frame(contrasts = "treated_vs_control=grouptreated-groupcontrol", stringsAsFactors = FALSE),
            formula_string = formula, da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE,
            args_row_id = "Protein.Group", qvalue_column = "fdr_qvalue", raw_pvalue_column = "raw_pvalue"))),
        message = function(m) {
            messages <<- c(messages, conditionMessage(m))
            invokeRestart("muffleMessage")
        })
    list(result = result, messages = messages, p = result$contrasts_results$results[[1L]]$raw_pvalue,
        ids = rownames(result$contrasts_results$results[[1L]]))
}

# runTestsContrasts on the object's table with the removed factors given: what the DA must equal
kit303aDirect <- function(object, k) {
    table <- object@protein_quant_table
    x <- as.matrix(table[, object@design_matrix$Run, drop = FALSE])
    rownames(x) <- table$Protein.Group
    dm <- object@design_matrix
    rownames(dm) <- dm$Run
    value <- kit303aQuiet(runTestsContrasts(x, contrast_strings = "grouptreated-groupcontrol", design_matrix = dm,
        formula_string = "~ 0 + group", weights = NA, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE,
        group_id = "group", technical_replicate_id = "tech_rep_group", ruv_removed_k = k))
    table <- value$results[[1L]]
    stats::setNames(table$raw_pvalue, rownames(table))
}

kit303aAppStep <- function(object, k) {
    norm_data <- new.env(parent = emptyenv())
    norm_data$best_k <- k
    norm_data$control_genes_index <- stats::setNames(rep(TRUE, nrow(object@protein_quant_table)), object@protein_quant_table$Protein.Group)
    applyProtNormRuvCorrectionStep(object, norm_data, function() "group", captureCheckpointFn = function(...) NULL,
        messageFn = function(...) NULL)
}

test_that("KIT-303 (a): the app's RUV step (the alias path) at best_k 2 on a config-listed object: the DA adjusts by 2, not by the config's 5", {
    object <- kit303aObject(kit303aFixture())
    corrected <- kit303aQuiet(kit303aAppStep(object, 2L))
    expect_identical(ruvRecordedK(corrected@args), 2L)
    expect_identical(ruvRecordedK(object@args), 0L)   # the config's 5 is not a record
    da <- kit303aDa(corrected)
    expect_true(any(grepl("allows for the 2 unwanted factors removed from each feature", da$messages)))
    expect_equal(da$p, unname(kit303aDirect(corrected, 2L)[da$ids]), tolerance = 1e-10)
    expect_false(isTRUE(all.equal(da$p, unname(kit303aDirect(corrected, 5L)[da$ids]), tolerance = 1e-6)))
})

test_that("KIT-303 (b): RUV skipped on the same object: no adjustment, no refusal, identical to the unadjusted test", {
    object <- kit303aObject(kit303aFixture())
    da <- kit303aDa(object)
    expect_false(any(grepl("allows for the", da$messages)))
    expect_equal(da$p, unname(kit303aDirect(object, 0L)[da$ids]), tolerance = 1e-10)
    # a term outside the groups is not refused when no RUV step ran (a measured covariate: `replicates`, which numbers
    # every sample once here, is a label since VAL-1259 and would leave no comparison to estimate)
    object@design_matrix$age <- c(31, 45, 52, 38, 60, 41, 33, 47, 55, 36, 62, 43, 29, 58, 44, 50)[seq_len(nrow(object@design_matrix))]
    expect_error(kit303aDa(object, "~ 0 + group + age"), NA)
})

test_that("KIT-303 (c): called through an alias (as the GUI and DIA paths do), the applied k is still recorded and read", {
    object <- kit303aObject(kit303aFixture())
    alias <- ruvIII_C_Varying
    ctrl <- stats::setNames(rep(TRUE, nrow(object@protein_quant_table)), object@protein_quant_table$Protein.Group)
    corrected <- kit303aQuiet(alias(object, ruv_grouping_variable = "group", ruv_number_k = 2L, ctrl = ctrl))
    expect_identical(corrected@args$ruvIII_C_Varying$ruv_number_k, 5L)     # the config's default, untouched
    expect_identical(ruvRecordedK(corrected@args), 2L)
    expect_identical(corrected@args$ruv_correction_applied$grouping, "group")
})

kit303aLipidObject <- function(config = TRUE, batch = FALSE) {
    set.seed(303102L)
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
    args <- if (config) list(ruvIII_C_Varying = list(ruv_number_k = 5L, ruv_grouping_variable = "group")) else list()
    methods::new("LipidomicsAssayData", lipid_data = tables, lipid_id_column = "database_identifier", annotation_id_column = "name",
        design_matrix = design, sample_id = "Sample_ID", group_id = "group", args = args)
}

kit303aContrasts <- function() data.frame(contrasts = "groupB-groupA", friendly_names = "B_vs_A", stringsAsFactors = FALSE)

test_that("KIT-303 (d): lipid objects with the app's configuration list: RUV off gives no adjustment and no refusal; Manual k = 1 gives 1", {
    object <- kit303aLipidObject(batch = TRUE)
    off <- kit303aQuiet(runLipidsDA(object, kit303aContrasts(), "~ 0 + group + batch", 0.05, 0, FALSE, FALSE))
    expect_null(off$ruv_df_adjustment)
    ctrl <- lapply(c(pos = "pos", neg = "neg"), function(a) sprintf("%s_f%03d", a, 1:60))
    manual <- kit303aQuiet(ruvIII_C_Varying(kit303aLipidObject(), ruv_grouping_variable = "group",
        ruv_number_k = list(pos = 1L, neg = 1L), ctrl = ctrl))
    expect_identical(ruvRecordedK(manual@args, "pos"), 1L)
    on <- kit303aQuiet(runLipidsDA(manual, kit303aContrasts(), "~ 0 + group", 0.05, 0, FALSE, FALSE))
    expect_identical(on$ruv_df_adjustment$pos$k_apply, 1L)
    expect_identical(on$ruv_df_adjustment$neg$k_apply, 1L)
    # an assay left uncorrected is not adjusted (its k is 0)
    expect_identical(ruvRecordedK(list(ruv_correction_applied = list(k = list(pos = 1L), grouping = "group")), "neg"), 0L)
})

test_that("KIT-303 (e): a re-run of normalisation from the pre-RUV state carries no stale record, and a re-run on a corrected object overwrites it", {
    object <- kit303aObject(kit303aFixture())
    first <- kit303aQuiet(kit303aAppStep(object, 2L))
    second <- kit303aQuiet(kit303aAppStep(object, 1L))
    expect_identical(ruvRecordedK(first@args), 2L)
    expect_identical(ruvRecordedK(second@args), 1L)
    expect_identical(ruvRecordedK(object@args), 0L)
    again <- kit303aQuiet(kit303aAppStep(first, 1L))
    expect_identical(ruvRecordedK(again@args), 1L)
    da <- kit303aDa(second)
    expect_true(any(grepl("allows for the 1 unwanted factor removed from each feature", da$messages)))
})

# --- criterion 8(b): equal to the stage-2 prototype to 1e-10, with missing values --------------------------------------------

test_that("KIT-303 8(b): the package's adjusted test equals the stage-2 prototype (lmFit hook, untestable rows filtered) to 1e-10 with missing values", {
    set.seed(303103L)
    n_features <- 400L
    group <- factor(rep(c("A", "B"), each = 6L))
    X <- stats::model.matrix(~ 0 + group)
    Y <- matrix(stats::rnorm(n_features * 12L), n_features, dimnames = list(sprintf("f%03d", seq_len(n_features)), sprintf("S%02d", 1:12)))
    Y <- Y * exp(stats::rnorm(n_features, 0, 0.5))
    Y[1:40, 7:12] <- Y[1:40, 7:12] + 1
    Y[stats::runif(length(Y)) < 0.25] <- NA_real_
    Y[5L, c(1:5, 7:11)] <- NA_real_
    dm <- data.frame(Sample_ID = colnames(Y), group = as.character(group), stringsAsFactors = FALSE)
    rownames(dm) <- dm$Sample_ID
    k <- 2L
    has_both <- rowSums(is.finite(Y[, 1:6])) > 0 & rowSums(is.finite(Y[, 7:12])) > 0
    n_groups <- (rowSums(is.finite(Y[, 1:6])) > 0) + (rowSums(is.finite(Y[, 7:12])) > 0)
    d <- rowSums(is.finite(Y)) - n_groups
    keep <- is.finite(d) & d - k >= 1 & rowSums(is.finite(Y)) > 0
    original <- limma::lmFit
    prototype <- function(fit) {
        d <- fit$df.residual
        bad <- !is.finite(d) | d - k < 1
        ok <- !bad
        fit$sigma[ok] <- fit$sigma[ok] * sqrt(d[ok] / (d[ok] - k))
        fit$df.residual[ok] <- d[ok] - k
        fit$sigma[bad] <- NaN
        fit$df.residual[bad] <- 0
        fit
    }
    args <- list(contrast_strings = "groupB-groupA", design_matrix = dm, formula_string = "~ 0 + group", weights = NA,
        treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE, group_id = "group", technical_replicate_id = "replicates")
    package <- kit303aQuiet(do.call(runTestsContrasts, c(list(Y), args, list(ruv_removed_k = k))))
    reference <- testthat::with_mocked_bindings(
        kit303aQuiet(do.call(runTestsContrasts, c(list(Y[keep, , drop = FALSE]), args, list(ruv_removed_k = 0L)))),
        lmFit = function(...) prototype(original(...)), .package = "limma")
    p_pkg <- package$results[[1L]]
    p_ref <- reference$results[[1L]]
    common <- intersect(rownames(p_pkg), rownames(p_ref))
    expect_gt(length(common), 100L)
    expect_equal(p_pkg[common, "raw_pvalue"], p_ref[common, "raw_pvalue"], tolerance = 1e-10)
    # the features the prototype leaves out are listed as not tested by the package
    expect_true(all(setdiff(rownames(Y)[rowSums(is.finite(Y)) > 0], rownames(Y)[keep]) %in%
        c(package$features_without_values, rownames(p_pkg)[is.na(p_pkg$raw_pvalue)])))
})

# --- K303I-05: the limpa correction branch, end to end -----------------------------------------------------------------------

test_that("KIT-303 K303I-05: limpa's correction mode reads k from the RUV record, adjusts, warns; the other modes are unchanged", {
    skip_if_not_installed("limpa")
    set.seed(303104L)
    proteins <- 150L
    fixture <- kit303aFixture(proteins = proteins, missing = 0)
    E <- fixture$x
    E[] <- E + stats::rnorm(length(E), sd = 0.3) * exp(stats::rnorm(proteins, 0, 0.4))
    se <- matrix(stats::runif(proteins * ncol(E), 0.2, 0.6), proteins, ncol(E), dimnames = dimnames(E))   # varying: dpcDE's trend needs it
    nobs <- matrix(4L, proteins, ncol(E), dimnames = dimnames(E))
    elist <- methods::new("EList", list(E = E, other = list(standard.error = se, n.observations = nobs)))
    base_args <- list(limpa_dpc_quant_results = list(quantified_elist = elist))
    design <- fixture$design
    rownames(design) <- design$Run
    fixture$design <- design
    corrected <- kit303aObject(fixture, c(base_args, list(ruvCovariates = list(ruv_mode = "correction", k = 2L, ruv_grouping_variable = "group"))))
    corrected@protein_quant_table <- kit303aObject(fixture)@protein_quant_table
    da <- kit303aDa(corrected)
    expect_true(any(grepl("WARNING - the correction mode", da$messages)))
    expect_true(any(grepl("allows for the 2 unwanted factors removed from each feature", da$messages)))
    # the prototype: dpcDE, the adjustment written inline, the package's converter
    model <- stats::model.matrix(~ 0 + group, design)
    fit <- limpa::dpcDE(elist[, rownames(model)], model, plot = FALSE, block = NULL)
    d <- fit$df.residual
    fit$sigma <- fit$sigma * sqrt(d / (d - 2L))
    fit$df.residual <- d - 2L
    reference <- kit303aQuiet(convertDpcDAToStandardFormat(dpc_fit = fit, contrast_strings = "treated_vs_control=grouptreated-groupcontrol",
        design_matrix = model, eBayes_trend = TRUE, eBayes_robust = TRUE))
    table <- reference$results[[1L]]
    expect_equal(da$p, unname(table$raw_pvalue[match(da$ids, rownames(table))]), tolerance = 1e-10)
    # no RUV record: the same object is not adjusted and says nothing
    plain <- kit303aObject(fixture, base_args)
    da_plain <- kit303aDa(plain)
    expect_false(any(grepl("allows for the|WARNING - the correction mode", da_plain$messages)))
})
