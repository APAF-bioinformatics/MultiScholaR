# KIT-327 (ledger VAL-770): the figure of the estimated RUV factors against the study design. Parts A and B: the
# statistic of a factor against a design column and D6's new elements (T1 to T4), the routes' after-stage product and the
# RUV QC tab's output (T5), the figure (T8), the analysis record (T9) and the guards (G). Synthetic data only.
# On base (the branch point with this file) every test but the guards fails: `ruvDiagDesignColumns`, D6's `design`,
# `design_values` and `limit`, the run's `association` and `setting`, and `plotRuvFactorsDesign` are absent there. The tests
# named "guard" hold on both. T6, T7 (file and composite; part C) and T10, T11 (reports; part D) are not here yet.

k327Texts <- function() omicGuiRuvTexts("proteins")

k327Quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

# Numbers masked: what is left of a sentence is its template with the names.
k327Masked <- function(sentences) gsub("[0-9][0-9,.]*", "#", sentences)

# Twelve samples in two groups of six, as the design builders save them: a batch that crosses the groups, the replicate
# number 1 to 6 in each group, the technical-replicate column `<group>_<replicates>`.
k327Design <- function(groups = c("A", "B")) {
    group <- rep(groups, each = 12L / length(groups))
    replicates <- rep(seq_len(12L / length(groups)), length(groups))
    data.frame(Run = sprintf("s%02d", 1:12), group = group, factor1 = NA_character_, factor2 = NA_character_, factor3 = NA_character_,
        batch = c("b1", "b1", "b1", "b2", "b2", "b2", "b2", "b2", "b2", "b1", "b1", "b1"), replicates = replicates,
        tech_reps = NA_integer_, tech_rep_group = paste(group, replicates, sep = "_"), stringsAsFactors = FALSE)
}

k327Factors <- function(design, k = 2L, seed = 327L, names = paste0("W", seq_len(k))) {
    set.seed(seed)
    matrix(stats::rnorm(nrow(design) * k), ncol = k, dimnames = list(design$Run, names))
}

# D6 of a run's factors on a design, as `computeRuvDiagnosticsOfRun` builds it.
k327D6 <- function(W, design, association = NULL, setting = NULL, technical = FALSE, group_column = "group", recorded = NULL) {
    read <- ruvDiagDesign(design, group_column)
    ruvDiagD6(W[read$keep, , drop = FALSE], read$group, read$batch, read$declaration, recorded = recorded,
        columns = ruvDiagDesignColumns(design, group_column, read$keep, "Run", "tech_rep_group", colnames(W),
            technical_replicates = technical),
        association = association, setting = setting)
}

k327Row <- function(d6, column) d6$design[d6$design$column == column, , drop = FALSE]

k327Layers <- function(plot, class) which(vapply(plot$layers, function(layer) inherits(layer$geom, class), logical(1)))

test_that("T1 the association of a factor with a design column: labels by the indicators' R squared, numbers by the absolute correlation, each with its reference", {
    design <- k327Design()
    design$factor1 <- rep(c("x", "y", "z"), 4L)
    design$run_order <- c(5, 12, 1, 8, 3, 10, 7, 2, 11, 4, 9, 6)
    W <- k327Factors(design)
    d6 <- k327D6(W, design)
    expect_identical(d6$design$column, c("group", "batch", "replicates", "tech_rep_group", "factor1", "run_order"))
    expect_identical(dimnames(d6$design_values), list(c("1", "2"), d6$design$column))
    # the group row is UVR-070's value, unchanged
    expect_identical(unname(d6$design_values[, "group"]), ruvFactorGroupAssociations(W, design$group))
    expect_identical(unname(d6$design_values[, "group"]), d6$factors$group)
    by_lm <- function(labels) vapply(1:2, function(j) sqrt(summary(stats::lm(W[, j] ~ factor(labels)))$r.squared), numeric(1))
    expect_equal(unname(d6$design_values[, "factor1"]), by_lm(design$factor1), tolerance = 1e-12)
    expect_equal(unname(d6$design_values[, "replicates"]), by_lm(design$replicates), tolerance = 1e-12)
    expect_equal(unname(d6$design_values[, "run_order"]), abs(as.numeric(stats::cor(W, design$run_order))), tolerance = 1e-12)
    # the batch row is D6's existing batch value
    expect_true(d6$batch_declared)
    expect_identical(unname(d6$design_values[, "batch"]), d6$factors$batch)
    expect_identical(k327Row(d6, "batch")$reference, d6$factors$batch_reference[[1L]])
    # the reference of a labels column: D6's existing reference, which estimates the Beta quantile
    for (column in c("batch", "replicates", "factor1")) {
        row <- k327Row(d6, column)
        expect_identical(row$kind, "labels", info = column)
        expect_identical(row$reference, ruvDesignCorrelationReference(as.character(design[[column]]), 1L), info = column)
        expect_lt(abs(row$reference - sqrt(stats::qbeta(0.95, (row$levels - 1) / 2, (12 - row$levels) / 2))), 0.02)
        expect_identical(row$residual_df, 12L - row$levels, info = column)
    }
    # the reference of a numbers column: exact, and what fixed-seed random directions give
    numbers <- k327Row(d6, "run_order")
    expect_identical(list(numbers$kind, numbers$levels, numbers$residual_df, numbers$status), list("numbers", 12L, 10L, "ok"))
    expect_identical(numbers$reference, sqrt(stats::qbeta(0.95, 1 / 2, (12 - 2) / 2)))
    set.seed(20261208L)
    drawn <- vapply(seq_len(2000L), function(i) abs(stats::cor(stats::rnorm(12L), design$run_order)), numeric(1))
    expect_lt(abs(numbers$reference - unname(stats::quantile(drawn, 0.95))), 0.02)
    # the groups have no chance reference here
    expect_identical(d6$design$reference[[1L]], NA_real_)
    expect_identical(d6$design$kind[[1L]], "labels")
})

test_that("T2 planted structure: the column a factor follows has the largest value and is above its reference", {
    # (i) a declared batch crossing the groups; factor 1 is the batch contrast plus small noise, factor 2 is random
    design <- k327Design()
    set.seed(3271L)
    W <- cbind(W1 = (design$batch == "b2") + stats::rnorm(12L, sd = 0.05), W2 = stats::rnorm(12L))
    rownames(W) <- design$Run
    d6 <- k327D6(W, design)
    values <- d6$design_values["1", ]
    expect_identical(names(which.max(values)), "batch")
    expect_gt(values[["batch"]], k327Row(d6, "batch")$reference)
    expect_lt(values[["group"]], 0.2)
    # (ii) the sepsis layout in synthetic form: two media, replicate n of both prepared together, factor 1 follows the
    # replicate number
    sepsis <- k327Design(c("RPMI", "Sera"))
    sepsis$batch <- NA_character_
    set.seed(3272L)
    W <- cbind(W1 = c(-2.5, -1.5, -0.5, 0.5, 1.5, 2.5)[sepsis$replicates] + stats::rnorm(12L, sd = 0.05), W2 = stats::rnorm(12L))
    rownames(W) <- sepsis$Run
    d6 <- k327D6(W, sepsis)
    expect_identical(d6$design$column, c("group", "replicates", "tech_rep_group"))
    replicates <- k327Row(d6, "replicates")
    expect_identical(list(replicates$kind, replicates$levels, replicates$status), list("labels", 6L, "ok"))
    values <- d6$design_values["1", ]
    expect_identical(names(which.max(values)), "replicates")
    expect_gt(values[["replicates"]], replicates$reference)
    expect_lt(values[["group"]], 0.1)
    unit <- k327Row(d6, "tech_rep_group")
    expect_identical(list(unit$status, unit$reason_code, unit$levels), list("not_computable", "too_many_values", 12L))
    expect_true(all(is.na(d6$design_values[, "tech_rep_group"])))
    # (iii) a supplied run order, read as numbers; factor 1 is a linear drift
    ordered <- k327Design()
    ordered$run_order <- c(5, 12, 1, 8, 3, 10, 7, 2, 11, 4, 9, 6)
    set.seed(3273L)
    W <- cbind(W1 = 0.3 * ordered$run_order + stats::rnorm(12L, sd = 0.2), W2 = stats::rnorm(12L))
    rownames(W) <- ordered$Run
    d6 <- k327D6(W, ordered)
    expect_identical(k327Row(d6, "run_order")$kind, "numbers")
    expect_identical(names(which.max(d6$design_values["1", ])), "run_order")
    expect_gt(d6$design_values[["1", "run_order"]], k327Row(d6, "run_order")$reference)
})

test_that("T3 edge cases of the columns: which are listed, which are not computable and why, numbers or labels, and the columns left out", {
    design <- k327Design()
    W <- k327Factors(design)
    base_d6 <- k327D6(W, design)
    # absent and all-empty columns are not listed; the sample column and `tech_reps` never are
    expect_identical(base_d6$design$column, c("group", "batch", "replicates", "tech_rep_group"))
    blank <- design
    blank$factor2 <- ""
    blank$tech_reps <- 1L
    expect_identical(k327D6(W, blank)$design$column, base_d6$design$column)
    expect_identical(k327D6(W, design[setdiff(names(design), c("factor1", "factor2", "factor3"))])$design$column, base_d6$design$column)
    # missing for some samples; one value; too many values (a different value for every sample; n - L = 1)
    cases <- design
    cases$factor1 <- c(NA, rep(c("x", "y"), length.out = 11L))
    cases$factor2 <- "same"
    cases$plate <- sprintf("p%02d", 1:12)
    cases$pair <- c("q01", sprintf("q%02d", 1:11))
    d6 <- k327D6(W, cases)
    expect_identical(d6$design$column, c("group", "batch", "replicates", "tech_rep_group", "factor1", "factor2", "plate", "pair"))
    reasons <- stats::setNames(d6$design$reason_code, d6$design$column)
    expect_identical(reasons[c("factor1", "factor2", "plate", "pair", "tech_rep_group")],
        c(factor1 = "missing_values", factor2 = "one_value", plate = "too_many_values", pair = "too_many_values",
            tech_rep_group = "too_many_values"))
    expect_identical(d6$design$status == "ok", is.na(d6$design$reason_code))
    expect_true(all(is.na(d6$design_values[, d6$design$status != "ok"])))
    expect_true(all(is.na(d6$design$reference[d6$design$status != "ok"])))
    expect_identical(k327Row(d6, "pair")$residual_df, 1L)
    expect_type(d6$design$levels, "integer")
    expect_identical(stats::setNames(d6$design$levels, d6$design$column)[c("group", "batch", "replicates", "plate", "pair", "factor2")],
        c(group = 2L, batch = 2L, replicates = 6L, plate = 12L, pair = 11L, factor2 = 1L))
    # a declared batch with fewer than 2 residual degrees of freedom: no number in the grid; D6's own batch value stays
    crowded <- design
    crowded$batch <- c("b01", sprintf("b%02d", 1:11))
    d6 <- k327D6(W, crowded)
    expect_true(d6$batch_declared)
    expect_identical(k327Row(d6, "batch")$reason_code, "too_many_values")
    expect_true(all(is.na(d6$design_values[, "batch"])))
    expect_identical(d6$factors$batch, ruvFactorGroupAssociations(W, crowded$batch))
    # numbers or labels: every value a finite number and more than half of the samples' values distinct
    rule <- design
    rule$six <- rep(c(1, 2, 3, 4, 5, 6), 2L)
    rule$seven <- c(1, 2, 3, 4, 5, 6, 7, 1, 2, 3, 4, 5)
    rule$mixed <- c(sprintf("%d", 1:11), "eleven")
    rule$plate_code <- rep(1:3, 4L)
    d6 <- k327D6(W, rule)
    kinds <- stats::setNames(d6$design$kind, d6$design$column)
    expect_identical(kinds[c("six", "seven", "mixed", "plate_code", "replicates")],
        c(six = "labels", seven = "numbers", mixed = "labels", plate_code = "labels", replicates = "labels"))
    expect_equal(unname(d6$design_values[, "seven"]), abs(as.numeric(stats::cor(W, rule$seven))), tolerance = 1e-12)
    expect_identical(unname(d6$design_values[, "six"]), ruvFactorGroupAssociations(W, rule$six))
    # the run's own factors are left out: the classic and the transcriptomics names, a stale column of an earlier run, and
    # a column named as a column of the factor matrix
    own <- design
    own$W1 <- W[, 1L]
    own$W2 <- W[, 2L]
    own$W_1 <- W[, 1L]
    own$W_2 <- W[, 2L]
    own$W_3 <- stats::rnorm(12L)
    own$estimated_a <- W[, 1L]
    named <- W
    colnames(named) <- c("estimated_a", "estimated_b")
    expect_identical(k327D6(named, own)$design$column, base_d6$design$column)
    expect_identical(k327D6(W, own)$design$column, c(base_d6$design$column, "estimated_a"))
    # the group is read from the group slot, whatever its name; a column named `group` is then a column like any other
    slot <- design
    names(slot)[names(slot) == "group"] <- "condition"
    slot$group <- rep(c("u", "v", "w"), 4L)
    d6 <- k327D6(W, slot, group_column = "condition")
    expect_identical(d6$design$column[c(1L, length(d6$design$column))], c("condition", "group"))
    expect_identical(unname(d6$design_values[, "condition"]), ruvFactorGroupAssociations(W, design$group))
    expect_identical(k327Row(d6, "group")$levels, 3L)
    expect_false(is.na(k327Row(d6, "group")$reference))
    # a labels column whose every value lies in one group is computed and marked
    nested <- design
    nested$unit <- paste(nested$group, rep(c(1, 1, 2, 2, 3, 3), 2L))
    d6 <- k327D6(W, nested)
    within <- stats::setNames(d6$design$within_group, d6$design$column)
    expect_identical(within[c("group", "batch", "replicates", "unit")], c(group = FALSE, batch = FALSE, replicates = FALSE, unit = TRUE))
    expect_identical(k327Row(d6, "unit")$status, "ok")
    # no factor, one group
    read <- ruvDiagDesign(design, "group")
    columns <- ruvDiagDesignColumns(design, "group", read$keep, "Run", "tech_rep_group")
    expect_identical(ruvDiagD6(matrix(0, 12L, 0L), design$group, columns = columns), list(status = "no_terms"))
    expect_identical(ruvDiagD6(W, rep("A", 12L), columns = columns), list(status = "not_computable", reason_code = "one_group"))
    # technical replicates: the values are the same; of the references only the batch keeps its own
    technical <- k327D6(W, rule, technical = TRUE)
    plain <- k327D6(W, rule)
    expect_identical(technical$design_values, plain$design_values)
    expect_identical(technical$design$column[!is.na(technical$design$reference)], "batch")
    expect_identical(k327Row(technical, "batch")$reference, k327Row(plain, "batch")$reference)
})

test_that("T3 a legacy run that kept its factors has D6 and no D7; one that kept none has neither; two assays give two independent values", {
    design <- k327Design()
    W <- k327Factors(design)
    legacy <- list(status = "legacy_option")
    expect_identical(computeRuvDiagnosticsOfRun("cheap", list(legacy = TRUE), design, "group"), list(d6 = legacy, d7 = legacy))
    kept <- computeRuvDiagnosticsOfRun("cheap", list(legacy = TRUE, terms = W, setting = list(omic = "dia_limpa", earlier_approach = TRUE)),
        design, "group", sample_column = "Run", technical_column = "tech_rep_group")
    expect_identical(kept$d7, legacy)
    expect_identical(kept$d6$status, "ok")
    expect_identical(kept$d6$design$column, c("group", "batch", "replicates", "tech_rep_group"))
    expect_identical(kept$d6$limit[c("outcome", "earlier_approach")], list(outcome = "not_recorded", earlier_approach = TRUE))
    expect_identical(computeRuvDiagnosticsOfRun("shuffle", list(legacy = TRUE, terms = W), design, "group"), list(d8 = legacy))
    # the product of two assays: each assay's D6 from its own factors
    set.seed(3274L)
    values <- matrix(stats::rnorm(60 * 12), 60, 12, dimnames = list(sprintf("F%03d", 1:60), design$Run))
    assay <- function(seed) list(values = values, design = design, units = NULL,
        run = list(legacy = FALSE, terms = k327Factors(design, 1L, seed), test_values = values, all_features = FALSE, supplied = FALSE, k = 1L))
    product <- buildRuvDiagnosticsProduct("after", "cheap", list(scale = "log2_median", group_column = "group", sample_column = "Run",
        technical_replicate_column = "tech_rep_group", assays = list(pos = assay(1L), neg = assay(2L))))
    for (name in c("pos", "neg")) {
        d6 <- product$assays[[name]]$d6
        expect_identical(d6$design$column, c("group", "batch", "replicates", "tech_rep_group"), info = name)
        own <- k327Factors(design, 1L, if (identical(name, "pos")) 1L else 2L)
        expect_identical(unname(d6$design_values[, "replicates"]), ruvFactorGroupAssociations(own, design$replicates), info = name)
    }
    expect_false(identical(product$assays$pos$d6$design_values, product$assays$neg$d6$design_values))
})

test_that("T4 the limit is the recorded one: a line exactly where the check has a threshold, and one sentence per outcome whatever the values", {
    texts <- k327Texts()
    design <- k327Design()
    set.seed(3275L)
    apart <- stats::residuals(stats::lm(stats::rnorm(12L) ~ factor(design$group)))
    below <- matrix(apart, ncol = 1L, dimnames = list(design$Run, "W1"))
    above <- matrix(apart + 3 * (design$group == "B"), ncol = 1L, dimnames = list(design$Run, "W1"))
    lines <- function(d6) {
        panel <- ruvFactorsDesignPanels(d6, texts)$groups
        at <- k327Layers(panel, "GeomHline")
        list(count = length(at), at = if (length(at)) ggplot2::ggplot_build(panel)$data[[at[[1L]]]]$yintercept)
    }
    thresholds <- ruvGroupAssociationThresholds()
    for (row in seq_len(nrow(thresholds))) {
        limit <- thresholds[row, ]
        info <- paste(limit$omic, limit$ruv_design, limit$ruv_k_rule)
        setting <- list(omic = limit$omic, ruv_design = limit$ruv_design, ruv_k_rule = limit$ruv_k_rule)
        sentences <- list()
        for (outcome in c("detectable", "not_detectable")) {
            W <- if (identical(outcome, "detectable")) above else below
            check <- ruvGroupAssociationCheck(W, design$group, limit$omic, limit$ruv_design, limit$ruv_k_rule)
            expect_identical(check$ruv_group_association_outcome, outcome, info = info)
            d6 <- k327D6(W, design, association = check, setting = setting)
            expect_identical(d6$limit[c("threshold", "outcome", "basis", "source", "earlier_approach")],
                list(threshold = limit$threshold, outcome = outcome, basis = check$ruv_group_association_basis,
                    source = check$ruv_group_association_source, earlier_approach = FALSE), info = info)
            expect_identical(d6$limit$setting, setting, info = info)
            expect_identical(lines(d6), list(count = 1L, at = limit$threshold), info = info)
            expect_identical(ruvFactorsDesignLimitSentence(d6, texts),
                sprintf(texts[["factors_design_limit"]], formatRuvDiagnosticNumber(limit$threshold, "correlation")), info = info)
            sentences[[outcome]] <- c(ruvFactorsDesignSentences(d6, texts), ruvFactorsDesignLimitSentence(d6, texts))
        }
        # the figure's own sentences are the same words above and below the limit
        expect_identical(k327Masked(sentences$detectable), k327Masked(sentences$not_detectable), info = info)
    }
    # a typed k equal to the estimated number has the estimated number's line
    typed <- ruvGroupAssociationCheck(above, design$group, "proteomics", "groups_all_features", "user", 1L, 1L)
    d6 <- k327D6(above, design, association = typed, setting = list(omic = "proteomics", ruv_design = "groups_all_features", ruv_k_rule = "user"))
    expect_identical(d6$limit[c("threshold", "basis")], list(threshold = thresholds$threshold[[1L]], basis = "typed_k_equals_estimated_number"))
    expect_identical(lines(d6)$count, 1L)
    # no limit validated: no line, and the sentence names the omic, the approach and the rule by their labels, never an id
    none <- list(
        list(omic = "dia_limpa", ruv_design = "groups_all_features", rule = "num_sv_be", k = NA_integer_, estimate = NA_integer_, check_design = NA_character_),
        list(omic = "proteomics", ruv_design = "groups_all_features", rule = "user", k = 2L, estimate = 1L),
        list(omic = "proteomics", ruv_design = "groups_all_features", rule = "user", k = 1L, estimate = NA_integer_),
        list(omic = "lipidomics", ruv_design = "technical_replicates", rule = "num_sv_be", k = NA_integer_, estimate = NA_integer_),
        list(omic = "transcriptomics", ruv_design = "groups_all_features_batch", rule = "num_sv_be", k = NA_integer_, estimate = NA_integer_))
    for (case in none) {
        info <- paste(case$omic, case$ruv_design, case$rule, case$k)
        check <- ruvGroupAssociationCheck(above, design$group, case$omic, case$check_design %||% case$ruv_design, case$rule, case$k, case$estimate)
        expect_identical(check$ruv_group_association_outcome, "no_limit", info = info)
        d6 <- k327D6(above, design, association = check, setting = list(omic = case$omic, ruv_design = case$ruv_design, ruv_k_rule = case$rule))
        expect_identical(d6$limit[c("threshold", "outcome")], list(threshold = NA_real_, outcome = "no_limit"), info = info)
        expect_identical(lines(d6)$count, 0L, info = info)
        labels <- c(texts[[paste0("factors_design_omic_", case$omic)]], texts[[paste0("factors_design_approach_", case$ruv_design)]],
            texts[[paste0("result_rule_", case$rule)]])
        expect_length(labels, 3L)
        sentence <- ruvFactorsDesignLimitSentence(d6, texts)
        expect_identical(sentence, sprintf(texts[["factors_design_no_limit"]], paste(labels, collapse = ", ")), info = info)
        for (id in c(case$omic[grepl("_", case$omic)], case$ruv_design, case$rule[grepl("_", case$rule)])) {
            expect_false(grepl(id, sentence, fixed = TRUE), info = paste(info, id))
        }
    }
    # no recorded check: not "no limit validated". On a run of the approach of earlier versions the panel's own sentence.
    no_limit_words <- k327Masked(sub("%s", "", texts[["factors_design_no_limit"]], fixed = TRUE))
    unrecorded <- k327D6(above, design, setting = list(omic = "transcriptomics", earlier_approach = FALSE))
    expect_identical(unrecorded$limit[c("threshold", "outcome", "earlier_approach")],
        list(threshold = NA_real_, outcome = "not_recorded", earlier_approach = FALSE))
    expect_identical(unrecorded$limit$setting, list(omic = "transcriptomics", ruv_design = NA_character_, ruv_k_rule = NA_character_))
    expect_identical(ruvFactorsDesignLimitSentence(unrecorded, texts), texts[["factors_design_not_recorded"]])
    expect_identical(lines(unrecorded)$count, 0L)
    earlier <- k327D6(above, design, setting = list(omic = "transcriptomics", earlier_approach = TRUE))
    expect_identical(earlier$limit[c("outcome", "earlier_approach")], list(outcome = "not_recorded", earlier_approach = TRUE))
    expect_identical(ruvFactorsDesignLimitSentence(earlier, texts), texts[["association_legacy"]])
    expect_identical(lines(earlier)$count, 0L)
    # a product saved before this ticket has no `limit`
    older <- unrecorded
    older$limit <- NULL
    expect_identical(ruvFactorsDesignLimitSentence(older, texts), texts[["factors_design_not_recorded"]])
    expect_identical(lines(older)$count, 0L)
    for (sentence in c(texts[["factors_design_not_recorded"]], texts[["association_legacy"]], texts[["factors_design_not_computed"]])) {
        expect_false(identical(k327Masked(sentence), no_limit_words))
        expect_false(grepl("No detection limit was validated", sentence, fixed = TRUE))
    }
    # the check ran and could not be computed: its outcome is copied, with its own sentence
    uncomputed <- ruvGroupAssociationCheck(above, design$group[-1L], "proteomics", "groups_all_features", "num_sv_be")
    expect_identical(uncomputed$ruv_group_association_outcome, "not_computed")
    d6 <- k327D6(above, design, association = uncomputed, setting = list(omic = "proteomics", ruv_design = "groups_all_features", ruv_k_rule = "num_sv_be"))
    expect_identical(d6$limit[c("threshold", "outcome")], list(threshold = NA_real_, outcome = "not_computed"))
    expect_identical(ruvFactorsDesignLimitSentence(d6, texts), texts[["factors_design_not_computed"]])
    expect_identical(lines(d6)$count, 0L)
    # every omic, approach and rule id a route can record has a label in its texts table
    tables <- list(proteomics = omicNormRuvRunTable("proteomics"), dia_limpa = omicNormRuvRunTable("proteomics", "DIA_LIMPA"),
        transcriptomics = omicNormRuvRunTable("transcriptomics"), lipidomics = omicNormRuvRunTable("lipidomics"),
        metabolomics = omicNormRuvRunTable("metabolomics"))
    for (omic in names(tables)) {
        table_texts <- tables[[omic]]$texts
        ids <- vapply(tables[[omic]]$options, `[[`, character(1), "id")
        labels <- vapply(tables[[omic]]$options, `[[`, character(1), "label")
        expect_true(nzchar(table_texts[[paste0("factors_design_omic_", omic)]]), info = omic)
        expect_identical(unname(table_texts[paste0("factors_design_approach_", ids)]), labels, info = omic)
        expect_true(all(paste0("result_rule_", RUV_K_RULES) %in% names(table_texts)), info = omic)
    }
})

# ---- T5: the routes. Each cell runs the route's RUV step on a small synthetic state, asks for the after stage as the tab
# does and reads D6 of the product: the columns it reads, the limit against what the step recorded, and the tab's output.

# The columns D6 reads of a design table, by the rule of the ticket's section 3.1 (written out here, not called).
k327ExpectedColumns <- function(design, group_column, sample_column, technical_column, factor_names) {
    listed <- names(design)[vapply(names(design), function(name) {
        values <- trimws(as.character(design[[name]]))
        any(!is.na(values) & nzchar(values))
    }, logical(1))]
    left_out <- c(sample_column, "tech_reps", factor_names, grep("^W_?[0-9]+$", names(design), value = TRUE))
    first <- c(group_column, "batch", "replicates", technical_column, "factor1", "factor2", "factor3")
    setdiff(c(intersect(first, listed), setdiff(listed, first)), left_out)
}

# What every cell holds of D6: status ok, exactly the expected columns with no factor among them, the limit, and the
# RUV QC tab's output drawing the figure with its alternative text.
k327ExpectRoute <- function(d6, expected_columns, recorded, earlier_approach, texts, info) {
    expect_identical(d6$status, "ok", info = info)
    expect_identical(d6$design$column, expected_columns, info = info)
    expect_false(any(grepl("^W_?[0-9]+$", d6$design$column)), info = info)
    expect_identical(dim(d6$design_values), c(d6$k, length(expected_columns)), info = info)
    expect_identical(d6$limit$earlier_approach, earlier_approach, info = info)
    if (is.null(recorded)) {
        expect_identical(d6$limit[c("threshold", "outcome")], list(threshold = NA_real_, outcome = "not_recorded"), info = info)
    } else {
        outcome <- as.character(unlist(recorded$ruv_group_association_outcome))
        expect_identical(d6$limit$outcome, outcome, info = info)
        expect_identical(d6$limit$threshold, if (outcome %in% c("detectable", "not_detectable")) {
            as.numeric(unlist(recorded$ruv_group_association_threshold))
        } else {
            NA_real_
        }, info = info)
        expect_equal(max(d6$factors$group), as.numeric(unlist(recorded$ruv_group_association)), tolerance = 1e-12, info = info)
    }
    state <- list(after = list(cheap = list(assays = list(assay = list(d6 = d6)), scale = list(name = "as_normalised"))))
    design <- list(enabled = TRUE, tables = list(first = list(texts = texts)))
    server <- function(input, output, session) {
        normData <- shiny::reactiveValues(ruv_diagnostics = state)
        registerOmicNormRuvDiagnosticsOutputs(input, output, session, normData, design, 1L)
    }
    shiny::testServer(server, {
        expect_true(nzchar(output$ruv_factors_design_assay1$src), info = info)
        expect_identical(output$ruv_factors_design_assay1$alt, ruvFactorsDesignAltText(d6, texts), info = info)
        expect_match(as.character(output$ruv_factors_design_text_assay1$html), htmltools::htmlEscape(ruvFactorsDesignLimitSentence(d6, texts)),
            fixed = TRUE, info = info)
    })
}

k327ProtRequest <- function(manager, part = "cheap") {
    display <- k327Quiet(withWorkflowStateScope(manager, function() computeWorkflowDiaRuvDiagnosticsAction(manager,
        list(operation = "normalization-ruv-diagnostics", parameters = list(stage = "after", part = part),
            input_references = list(state = getWorkflowStateReference(manager))), NULL)$display))
    if (!is.null(display$message)) stop(display$message)
    acceptRuvDiagnosticsProduct(manager, display)
}

test_that("T5.1 classic proteomics, groups_all_features: D6 holds the design's columns without W1..Wk and the step's recorded limit", {
    skip_if_not_installed("sva")
    manager <- newDIAStateAdapter(newWorkflowEntityStore(withr::local_tempdir(), "kit-327-classic", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager))
    manager$.context$reference_states <- TRUE
    setDIAStepProvenance(manager, "design_builder")
    manager$saveState("protein_replicate_filtered", makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small")), list(), "source")
    start <- getWorkflowStateReference(manager)
    parameters <- list(norm_method = "quantile", ruv_mode = "manual", auto_percentage_min = NULL, auto_percentage_max = NULL,
        separation_metric = NULL, k_penalty_weight = NULL, adaptive_k_penalty = NULL, ruv_percentage = 50, ruv_k = 1, grouping = "group",
        ruv_design = "groups_all_features", ruv_k_rule = "user", ruv_k_seed = NULL)
    run <- k327Quiet(withDIAStateScope(manager, function() {
        run <- computeDIAReferenceNormalization(manager, start, parameters)
        commit <- diaNormalizationCommit(manager, parameters, run)
        commitWorkflowReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
        run
    }))
    after <- k327ProtRequest(manager)
    d6 <- after$assays$proteins$d6
    object <- withDIAStateScope(manager, function() readWorkflowExecutionComponents(manager, getWorkflowStateReference(manager)))
    expect_true("W1" %in% names(object@design_matrix))
    entered <- withDIAStateScope(manager, function() readWorkflowExecutionComponents(manager, start))
    recorded <- run$value$ruv_result$ruv_group_association
    expect_false(is.null(recorded))
    k327ExpectRoute(d6, k327ExpectedColumns(as.data.frame(entered@design_matrix), entered@group_id, entered@sample_id,
        entered@technical_replicate_id, "W1"), recorded, FALSE,
        omicNormRuvRunTable("proteomics")$texts, "classic")
    expect_identical(d6$limit$setting, list(omic = "proteomics", ruv_design = "groups_all_features", ruv_k_rule = "user"))
    if (d6$limit$outcome %in% c("detectable", "not_detectable")) expect_equal(d6$limit$threshold, 0.058077853)
    expect_true(all(c("group", "batch", "replicates", "tech_rep_group") %in% d6$design$column))
})

# DIA with limpa: a simulated data set of 200 proteins in two groups of six with one planted factor, quantified by limpa
# and saved as the state the RUV covariates step enters (the simulation of test-dia-limpa-ruv-rules.R, copied file-locally).
k327LimpaStore <- function(env = parent.frame()) {
    set.seed(3276L)
    proteins <- 200L
    sim <- limpa::simProteinDataSet(n.peptides = proteins * 4L, n.groups = 2L, samples.per.group = 6L, peptides.per.protein = 4L,
        mu.range = c(2, 10), prop.de = 0, dpc.slope = 0.7, prop.missing = 0.25)
    y <- sim$other$E.complete
    protein_of <- match(sim$genes$Protein, unique(sim$genes$Protein))
    group_index <- sim$targets$Group
    delta <- numeric(proteins)
    delta[sample.int(proteins, 40L)] <- rep(c(1, -1), each = 20L)
    term <- outer(delta, c(-0.5, 0.5)[group_index]) +
        sqrt(0.27) * matrix(stats::rnorm(proteins), proteins) %*% t(matrix(stats::rnorm(ncol(y)), ncol(y)))
    y <- y + term[protein_of, , drop = FALSE]
    probability <- stats::plogis(sim$dpc[[1L]] + y * sim$dpc[[2L]], lower.tail = FALSE)
    y[stats::rbinom(length(y), prob = probability, size = 1L) == 1L] <- NA
    design <- data.frame(Run = sprintf("run_%03d", seq_len(ncol(y))), group = c("A", "B")[group_index],
        replicates = stats::ave(group_index, group_index, FUN = seq_along), stringsAsFactors = FALSE)
    design$tech_rep_group <- paste(design$group, design$replicates, sep = "_")
    dimnames(y) <- list(paste(sim$genes$Protein, rownames(y), sep = "%"), design$Run)
    object <- methods::new("PeptideQuantitativeData")
    object@peptide_data <- data.frame(Protein.Ids = sim$genes$Protein, Stripped.Sequence = rownames(sim$other$E.complete), stringsAsFactors = FALSE)
    object@peptide_matrix <- y
    object@protein_id_column <- "Protein.Ids"
    object@peptide_sequence_column <- "Stripped.Sequence"
    object@is_logged_data <- TRUE
    object@design_matrix <- design
    object@sample_id <- "Run"
    object@group_id <- "group"
    object@technical_replicate_id <- "tech_rep_group"
    object@args <- list(globalParameters = list(workflow_type = "DIA_LIMPA"))
    counts <- tibble::tibble(Protein.Ids = unique(sim$genes$Protein), peptide_count = 4L, peptidoform_count = 4L)
    quantified <- k327Quiet(proteinMissingValueImputationLimpa(object, dpc_slope = 0.8, verbose = FALSE, chunk = 1000, engine = "limpa",
        peptide_summary = counts))
    manager <- newDIAStateAdapter(newWorkflowEntityStore(withr::local_tempdir(.local_envir = env), "kit-327-limpa", "DIA"),
        WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager), envir = env)
    manager$.context$reference_states <- TRUE
    manager$saveState("correlation_filtered", quantified, list(), "fixture")
    manager$setWorkflowType("DIA_LIMPA")
    list(manager = manager, quantified = quantified)
}

k327LimpaRun <- function(manager, parameters) {
    start <- getWorkflowStateReference(manager)
    k327Quiet(withDIAStateScope(manager, function() {
        run <- computeDIAReferenceRuvCovariates(manager, start, parameters)
        commit <- diaRuvCovariatesCommit(manager, parameters, run)
        commitDIAReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
        run
    }))
}

k327LimpaColumns <- function(quantified) {
    k327ExpectedColumns(as.data.frame(quantified@design_matrix), quantified@group_id, quantified@sample_id, quantified@technical_replicate_id,
        NULL)
}

test_that("T5.2 DIA with limpa under the declared rules: the figure's value with the recorded check, which has no limit", {
    skip_if_not_installed("sva")
    skip_if_not_installed("limpa")
    fixture <- k327LimpaStore()
    ids <- sort(as.character(fixture$quantified@protein_quant_table[[fixture$quantified@protein_id_column]]))
    listed <- ids[seq(1L, length(ids), by = 2L)]
    run <- k327LimpaRun(fixture$manager, resolveDIARuvCovariatesParameters(list(), "group", ruv_control_rule = "supplied_list",
        ruv_control_ids = listed, ruv_k_rule = "user", ruv_k = 1))
    expect_false(is.null(run$value$ruv_control_rule))
    recorded <- run$value$ruv_result$ruv_group_association
    expect_identical(recorded$ruv_group_association_outcome, "no_limit")
    d6 <- k327ProtRequest(fixture$manager)$assays$proteins$d6
    texts <- omicNormRuvRunTable("proteomics", "DIA_LIMPA")$texts
    k327ExpectRoute(d6, k327LimpaColumns(fixture$quantified), recorded, FALSE, texts, "limpa declared")
    expect_identical(d6$limit$setting, list(omic = "dia_limpa", ruv_design = "supplied_controls", ruv_k_rule = "user"))
    expect_identical(ruvFactorsDesignLimitSentence(d6, texts), sprintf(texts[["factors_design_no_limit"]],
        paste(c(texts[["factors_design_omic_dia_limpa"]], texts[["factors_design_approach_supplied_controls"]], texts[["result_rule_user"]]),
            collapse = ", ")))
})

test_that("T5.3 T5.4 DIA with limpa, the earlier option: both modes keep their factors and record no check; the sentence under the group panel is the panel's own", {
    skip_if_not_installed("sva")
    skip_if_not_installed("limpa")
    texts <- omicNormRuvRunTable("proteomics", "DIA_LIMPA")$texts
    for (mode in c("covariates", "correction")) {
        fixture <- k327LimpaStore()
        run <- k327LimpaRun(fixture$manager, resolveDIARuvCovariatesParameters(list(), "group", mode))
        expect_null(run$value$ruv_control_rule, info = mode)
        expect_null(run$value$ruv_result$ruv_group_association, info = mode)
        expect_true(is.matrix(run$value$W) && ncol(run$value$W) > 0L, info = mode)
        after <- k327ProtRequest(fixture$manager)
        d6 <- after$assays$proteins$d6
        k327ExpectRoute(d6, k327LimpaColumns(fixture$quantified), NULL, TRUE, texts, paste("limpa earlier", mode))
        expect_identical(d6$k, ncol(run$value$W), info = mode)
        # the panel prints `association_legacy` for this run (`diaRuvDesignResult` gives a result of the earlier approach)
        panel <- diaRuvDesignResult(run$value, NULL)
        expect_true(isTRUE(panel$legacy), info = mode)
        expect_match(as.character(omicNormRuvResultTags(panel, list(), texts)), htmltools::htmlEscape(texts[["association_legacy"]]),
            fixed = TRUE, info = mode)
        expect_identical(ruvFactorsDesignLimitSentence(d6, texts), texts[["association_legacy"]], info = mode)
        # D7 and D8 stay as they were: none in correction mode (the test reads corrected values)
        expect_identical(identical(after$assays$proteins$d7$status, "legacy_option"), identical(mode, "correction"), info = mode)
        if (identical(mode, "correction")) {
            expect_identical(k327ProtRequest(fixture$manager, "shuffle")$assays$proteins$d8, list(status = "legacy_option"))
        }
    }
})

k327TrxOwner <- function(env = parent.frame()) {
    skipWithoutTrxDeclReference()
    corpus <- new.env(parent = globalenv())
    sys.source(file.path(trxDeclRoot(), "tools/profiling/kit_omics_corpus.R"), corpus)
    dir <- withr::local_tempdir(.local_envir = env)
    corpus$writeKitTrxCorpus(dir, corpus$kitOmicsRecipe("trx_screen", 3L))
    fixture <- trxDeclarationsOwner(withr::local_tempdir(.local_envir = env), dir)
    withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
    k327Quiet(runTrxReferenceExpressionFilter(fixture$owner, list()))
    commitWorkflowOmicsStoreStep(fixture$owner, "trx_qc_finalize", "trx_qc_complete", list(), "QC processing complete - ready for normalization")
    fixture
}

k327OmicsRequest <- function(binding, owner, operation) {
    display <- k327Quiet(runWorkflowOmicsPublicationInProcess(binding, owner, operation, list(stage = "after", part = "cheap", offset = 0), list()))
    if (!is.null(display$message)) stop(display$message)
    acceptRuvDiagnosticsProduct(owner, display)
}

test_that("T5.5 T5.6 transcriptomics: a declared design has the recorded limit, the earlier RUV grid records none; the factors W_1..W_k are no columns", {
    texts <- omicNormRuvRunTable("transcriptomics")$texts
    binding <- omicsDeclarationBindings()$transcriptomics
    for (route in c("declared", "earlier")) {
        fixture <- k327TrxOwner()
        owner <- fixture$owner
        if (identical(route, "declared")) {
            k327Quiet(runTrxReferenceRuvs(owner, NULL, list(), design_parameters = trxRuvDesignParameters("groups_all_features", 2L, "user")))
        } else {
            k327Quiet(runTrxReferenceRuvs(owner, trxRuvGridParameters(), fixture$workflow$config_list))
        }
        corrected <- getWorkflowStateReference(owner)
        ruvs <- withWorkflowStateScope(owner, function() trxStateRuvs(owner, corrected))
        state <- withWorkflowStateScope(owner, function() readWorkflowOmicsState(binding, owner, corrected))
        design <- as.data.frame(state@design_matrix)
        factor_names <- colnames(as.matrix(ruvs$W))
        expect_true(length(factor_names) > 0L && all(factor_names %in% names(design)), info = route)
        expect_true(all(grepl("^W_[0-9]+$", factor_names)), info = route)
        d6 <- k327OmicsRequest(binding, owner, "trx_ruv_diagnostics")$assays$genes$d6
        declared <- identical(route, "declared")
        recorded <- if (declared) ruvs$outcomes[ruvGroupAssociationRecordFields]
        expect_identical(is.null(ruvs$outcomes$ruv_group_association_outcome), !declared, info = route)
        k327ExpectRoute(d6, k327ExpectedColumns(design, state@group_id, state@sample_id, state@technical_replicate_id, factor_names),
            recorded, !declared, texts, paste("transcriptomics", route))
        expect_identical(d6$k, length(factor_names), info = route)
        if (declared) {
            expect_identical(d6$limit$setting, list(omic = "transcriptomics", ruv_design = "groups_all_features", ruv_k_rule = "user"))
            if (d6$limit$outcome %in% c("detectable", "not_detectable")) expect_equal(d6$limit$threshold, 0.038965628)
        } else {
            # the panel prints `association_legacy` for this run (`trxRuvDesignResult` gives a result of the earlier approach)
            grid <- withWorkflowStateScope(owner, function() trxProductValue(owner, ruvs$grid))
            expect_true(isTRUE(trxRuvDesignResult(grid, ruvs$outcomes)$legacy))
            expect_identical(ruvFactorsDesignLimitSentence(d6, texts), texts[["association_legacy"]])
        }
    }
})

# Lipidomics and metabolomics: assays of 120 features on twelve samples, with a batch and the replicate number in the design.
k327AssayTables <- function(assays, seed = 327L, p = 120L, id = "database_identifier", annotation = "name") {
    set.seed(seed)
    design <- data.frame(Sample_ID = sprintf("S%02d", 1:12), group = rep(c("A", "B"), each = 6L),
        batch = c("b1", "b1", "b1", "b2", "b2", "b2", "b2", "b2", "b2", "b1", "b1", "b1"), replicates = rep(1:6, 2L), stringsAsFactors = FALSE)
    f <- stats::residuals(stats::lm(stats::rnorm(12L) ~ factor(design$group)))
    f <- f / sqrt(mean(f^2))
    tables <- lapply(stats::setNames(nm = assays), function(assay) {
        effect <- c(rep(1, 5L), rep(-1, 5L), rep(0, p - 10L))
        y <- stats::rnorm(p, 20, 2) + outer(effect, as.numeric(design$group == "B")) + outer(stats::rnorm(p, sd = 0.6), f) +
            matrix(stats::rnorm(p * 12L, sd = 0.5), p)
        dimnames(y) <- list(sprintf("%s_f%03d", assay, seq_len(p)), design$Sample_ID)
        table <- tibble::as_tibble(as.data.frame(y, check.names = FALSE))
        stats::setNames(cbind(data.frame(rownames(y), rownames(y), stringsAsFactors = FALSE), table), c(id, annotation, colnames(y))) |>
            tibble::as_tibble()
    })
    list(tables = tables, design = design)
}

k327LipidObject <- function() {
    data <- k327AssayTables(c("pos", "neg"))
    methods::new("LipidomicsAssayData", lipid_data = data$tables, lipid_id_column = "database_identifier",
        annotation_id_column = "name", design_matrix = data$design, sample_id = "Sample_ID", group_id = "group", args = list())
}

k327MetabObject <- function(assays) {
    data <- k327AssayTables(assays, id = "Metabolite", annotation = "Ontology")
    methods::new("MetaboliteAssayData", metabolite_data = data$tables, design_matrix = data$design, metabolite_id_column = "Metabolite",
        annotation_id_column = "Ontology", sample_id = "Sample_ID", group_id = "group", database_identifier_type = "Unknown",
        internal_standard_regex = "^IS_", args = list())
}

test_that("T5.7 lipidomics, per assay: each assay's D6 holds the design's columns and that assay's recorded check", {
    skip_if_not_installed("sva")
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    object <- k327LipidObject()
    fixture <- lipidDeclarationsOwner(withr::local_tempdir(), object = object)
    owner <- fixture$owner
    withr::defer(closeDIAStateAdapter(owner))
    binding <- omicsDeclarationBindings()$lipidomics
    k327Quiet(runWorkflowOmicsReferenceRuv(binding, owner, list(ruv_design = "groups_all_features", ruv_grouping_variable = "group",
        ruv_k = 1L, ruv_k_rule = "user", ruv_k_seed = NULL), fixture$workflow$config_list))
    state <- readWorkflowOmicsState(binding, owner, getWorkflowStateReference(owner))
    after <- k327OmicsRequest(binding, owner, "lipid_ruv_diagnostics")
    texts <- omicNormRuvRunTable("lipidomics")$texts
    expect_identical(names(after$assays), c("pos", "neg"))
    for (assay in names(after$assays)) {
        d6 <- after$assays[[assay]]$d6
        recorded <- state@args$ruv_factors[[assay]]$ruv_group_association
        k327ExpectRoute(d6, k327ExpectedColumns(as.data.frame(state@design_matrix), state@group_id, state@sample_id,
            state@technical_replicate_id, NULL), recorded, FALSE, texts, paste("lipidomics", assay))
        expect_true(all(c("group", "batch", "replicates") %in% d6$design$column), info = assay)
        expect_identical(d6$limit$setting, list(omic = "lipidomics", ruv_design = "groups_all_features", ruv_k_rule = "user"), info = assay)
        if (d6$limit$outcome %in% c("detectable", "not_detectable")) expect_equal(d6$limit$threshold, 0.088611623)
        W <- state@args$ruv_factors[[assay]]$W[object@design_matrix$Sample_ID, , drop = FALSE]
        expect_equal(unname(d6$design_values[, "replicates"]), ruvFactorGroupAssociations(W, object@design_matrix$replicates), tolerance = 1e-12)
        expect_identical(d6$design$kind[match(c("group", "batch", "replicates"), d6$design$column)], c("labels", "labels", "labels"), info = assay)
    }
    expect_false(identical(after$assays$pos$d6$design_values, after$assays$neg$d6$design_values))
})

test_that("T5.8 T5.9 metabolomics, one assay and two: one value per assay, each with its own recorded check and its own output", {
    skip_if_not_installed("sva")
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    binding <- omicsDeclarationBindings()$metabolomics
    texts <- omicNormRuvRunTable("metabolomics")$texts
    for (assays in list("LCMS_Pos", c("LCMS_Pos", "GCMS"))) {
        info <- paste(assays, collapse = "+")
        object <- k327MetabObject(assays)
        fixture <- metabDeclarationsOwner(withr::local_tempdir(), object = object)
        owner <- fixture$owner
        withr::defer(closeDIAStateAdapter(owner))
        k327Quiet(runWorkflowOmicsReferenceRuv(binding, owner, list(ruv_design = "groups_all_features", ruv_grouping_variable = "group",
            ruv_k = 1L, ruv_k_rule = "user", ruv_k_seed = NULL), fixture$workflow$config_list))
        state <- readWorkflowOmicsState(binding, owner, getWorkflowStateReference(owner))
        after <- k327OmicsRequest(binding, owner, "metab_ruv_diagnostics")
        expect_identical(names(after$assays), assays, info = info)
        design <- as.data.frame(state@design_matrix)
        for (assay in assays) {
            d6 <- after$assays[[assay]]$d6
            k327ExpectRoute(d6, k327ExpectedColumns(design, state@group_id, state@sample_id, state@technical_replicate_id, NULL),
                state@args$ruv_factors[[assay]]$ruv_group_association, FALSE, texts, paste("metabolomics", info, assay))
            expect_identical(d6$limit$setting, list(omic = "metabolomics", ruv_design = "groups_all_features", ruv_k_rule = "user"), info = info)
        }
        if (length(assays) > 1L) {
            expect_false(identical(after$assays[[1L]]$d6$design_values, after$assays[[2L]]$d6$design_values))
            # two assay rows: two outputs, each from its own assay
            state_view <- list(after = list(cheap = after))
            tables <- list(enabled = TRUE, tables = list(first = list(texts = texts)))
            server <- function(input, output, session) {
                normData <- shiny::reactiveValues(ruv_diagnostics = state_view)
                registerOmicNormRuvDiagnosticsOutputs(input, output, session, normData, tables, 2L)
            }
            shiny::testServer(server, {
                for (slot in 1:2) {
                    expect_identical(output[[sprintf("ruv_factors_design_assay%d", slot)]]$alt,
                        ruvFactorsDesignAltText(after$assays[[slot]]$d6, texts))
                }
                expect_false(identical(output$ruv_factors_design_assay1$alt, output$ruv_factors_design_assay2$alt))
            })
        }
    }
})

test_that("T8 the figure: three panels, a fixed fill scale, every number through the formatter, the references as one dashed layer that does not depend on the factors", {
    texts <- k327Texts()
    design <- k327Design(c("A", "B", "C"))
    design$batch <- rep(c("b1", "b2"), 6L)
    design$run_order <- c(5, 12, 1, 8, 3, 10, 7, 2, 11, 4, 9, 6)
    design$unit <- paste(design$group, rep(c(1, 1, 2, 2), 3L))
    W <- k327Factors(design)
    d6 <- k327D6(W, design)
    drawn <- c("group", "batch", "replicates", "run_order", "unit")
    expect_identical(d6$design$column[d6$design$status == "ok"], drawn)
    panels <- ruvFactorsDesignPanels(d6, texts)
    expect_identical(names(panels), c("values", "groups", "columns"))
    expect_false(any(vapply(panels, is.null, logical(1))))
    expect_identical(gsub("\n", " ", c(panels$values$labels$title, panels$groups$labels$title, panels$columns$labels$title), fixed = TRUE),
        unname(c(texts[["factors_design_panel_values"]], texts[["factors_design_panel_groups"]], texts[["factors_design_panel_columns"]])))
    figure <- plotRuvFactorsDesign(d6, texts)
    expect_s3_class(figure, "patchwork")
    expect_identical(figure$patches$annotation$title, texts[["factors_design_title"]])
    expect_no_error(patchwork::patchworkGrob(figure))
    # the fill is on a fixed scale 0 to 1
    expect_identical(panels$columns$scales$get_scales("fill")$limits, c(0, 1))
    built <- ggplot2::ggplot_build(panels$columns)
    cells <- built$data[[k327Layers(panels$columns, "GeomText")]]
    cells <- cells[order(cells$x, -cells$y), , drop = FALSE]
    expect_identical(nrow(cells), 2L * length(drawn))
    expect_identical(cells$label, vapply(as.vector(d6$design_values[, drawn]), formatRuvDiagnosticNumber, character(1), type = "correlation"))
    bars <- ggplot2::ggplot_build(panels$groups)$data[[k327Layers(panels$groups, "GeomText")[[1L]]]]
    expect_identical(bars$label, vapply(d6$factors$group, formatRuvDiagnosticNumber, character(1), type = "correlation"))
    expect_identical(panels$groups$scales$get_scales("y")$limits, c(0, 1))
    # one dashed layer: one segment per factor and referenced column, none on the group column (the first)
    dashed <- k327Layers(panels$columns, "GeomSegment")
    expect_length(dashed, 1L)
    segments <- built$data[[dashed]]
    referenced <- which(!is.na(d6$design$reference[match(drawn, d6$design$column)]))
    expect_identical(referenced, 2:5)
    expect_identical(nrow(segments), 2L * length(referenced))
    expect_identical(sort(unique(round(segments$x + 0.45))), as.numeric(referenced))
    expect_true(all(segments$linetype == "dashed"))
    other <- k327D6(k327Factors(design, seed = 99L), design)
    expect_false(identical(other$design_values, d6$design_values))
    other_panel <- ruvFactorsDesignPanels(other, texts)$columns
    expect_identical(ggplot2::ggplot_build(other_panel)$data[[k327Layers(other_panel, "GeomSegment")]], segments)
    # the column names carry the reference's number, the numbers mark and the dagger of a column within the groups
    axis <- panels$columns$scales$get_scales("x")$labels
    expect_identical(axis[[1L]], "group")
    expect_identical(axis[[2L]], paste0("batch\n", sprintf(texts[["factors_design_reference"]],
        formatRuvDiagnosticNumber(d6$design$reference[[2L]], "correlation"))))
    expect_match(axis[[4L]], texts[["factors_design_as_numbers"]], fixed = TRUE)
    expect_match(axis[[5L]], "†", fixed = TRUE)
    # no chance value of the groups in any drawn or alternative text: the references named are those of the other columns
    alt <- ruvFactorsDesignAltText(d6, texts)
    sentences <- ruvFactorsDesignSentences(d6, texts)
    shown <- c(alt, sentences, axis, panels$groups$labels$caption, figure$patches$annotation$caption)
    expect_false(any(grepl("unrelated to your groups", shown, fixed = TRUE)))
    reference_words <- sub("%s.*$", "", texts[["factors_design_reference"]])
    expect_false(grepl(paste0("group: ", reference_words), alt, fixed = TRUE))
    expect_identical(lengths(regmatches(alt, gregexpr(reference_words, alt, fixed = TRUE))), length(referenced))
    # the alternative text holds every number drawn
    for (number in c(cells$label, bars$label, vapply(d6$design$reference[!is.na(d6$design$reference)], formatRuvDiagnosticNumber, character(1),
        type = "correlation"))) {
        expect_match(alt, number, fixed = TRUE)
    }
    # the sentences: the limit's, the reading, the reference's help, the interpretation, the footnote and what is not shown
    expect_identical(sentences[1:4], unname(c(texts[["factors_design_not_recorded"]], texts[["factors_design_reading"]],
        texts[["factors_design_reference_help"]], texts[["factors_design_interpretation"]])))
    expect_true(texts[["factors_design_footnote"]] %in% sentences)
    expect_true(sprintf(texts[["factors_design_not_shown"]], "tech_rep_group", texts[["factors_design_reason_too_many_values"]]) %in% sentences)
    # no computable column other than the groups: two panels and the sentence naming what is not shown
    bare <- design[c("Run", "group", "tech_rep_group")]
    two <- k327D6(W, bare)
    expect_null(ruvFactorsDesignPanels(two, texts)$columns)
    expect_no_error(patchwork::patchworkGrob(plotRuvFactorsDesign(two, texts)))
    expect_match(plotRuvFactorsDesign(two, texts)$patches$annotation$caption, "Not shown: tech_rep_group", fixed = TRUE)
    # a product saved before this ticket (no `design`, no `limit`) draws the first two panels
    older <- d6[setdiff(names(d6), c("design", "design_values", "limit"))]
    expect_null(ruvFactorsDesignPanels(older, texts)$columns)
    expect_no_error(patchwork::patchworkGrob(plotRuvFactorsDesign(older, texts)))
    # more than 12 computable columns: the first 12 and the count of the rest
    wide <- design
    for (i in 1:11) wide[[sprintf("extra%02d", i)]] <- rep(c("p", "q", "r"), 4L)[order(stats::runif(12L))]
    many <- k327D6(W, wide)
    expect_identical(sum(many$design$status == "ok"), 16L)
    expect_identical(ruvFactorsDesignShown(many), list(rows = which(many$design$status == "ok")[1:12], more = 4L))
    expect_true(sprintf(texts[["factors_design_more_columns"]], "4") %in% ruvFactorsDesignSentences(many, texts))
    # the size is a fixed function of the factors and the drawn columns; D6's block and the tab's slot take their height from it
    size <- ruvFactorsDesignSize(d6)
    expect_equal(size$width, 4.5 + 3.5 + 2 + 1.1 * 5, tolerance = 1e-12)
    expect_identical(size[c("height", "dpi")], list(height = 4.5, dpi = 150L))
    expect_identical(ruvFactorsDesignSize(two)$width, 8)
    expect_identical(ruvFactorsDesignSize(k327D6(k327Factors(design, 4L), design))$height, 4.5 + 0.6 * 2)
    view <- list(d6 = list(value = d6, stage = "after", scale = "as_normalised", technical_replicates = FALSE, assay = "proteins"))
    tags <- as.character(ruvDiagnosticsAssayTags(view, shiny::NS("norm"), 1L, texts))
    expect_match(tags, sprintf("height:%dpx", as.integer(round(96 * size$height))), fixed = TRUE)
    expect_s3_class(plotRuvDiagnostic("d6", view$d6, texts), "patchwork")
    slots <- as.character(shiny::tagList(omicNormRuvFactorsDesignSlots(shiny::NS("norm"), 2L)))
    expect_identical(regmatches(slots, gregexpr("norm-ruv_factors_design_assay[0-9]+", slots))[[1L]],
        c("norm-ruv_factors_design_assay1", "norm-ruv_factors_design_assay2"))
    # the tab's slot sits above the check's table, in every omic
    for (omic in c("proteomics", "transcriptomics", "lipidomics", "metabolomics")) {
        html <- as.character(htmltools::renderTags(mod_omic_norm_ui("norm", omicGuiConfig(omic)$norm))$html)
        at <- c(regexpr("norm-ruv_factors_design_assay1", html, fixed = TRUE), regexpr("norm-ruv_design_association_table", html, fixed = TRUE))
        expect_true(all(at > 0L) && at[[1L]] < at[[2L]], info = omic)
    }
    # without a figure the tab says why, in one sentence
    expect_identical(ruvFactorsDesignSentences(list(status = "no_terms"), texts), unname(texts[["factors_design_no_factor"]]))
    expect_identical(ruvFactorsDesignSentences(list(status = "legacy_option"), texts), unname(texts[["factors_design_not_kept"]]))
    expect_identical(ruvFactorsDesignSentences(list(status = "not_computable", reason_code = "one_group"), texts),
        unname(texts[["factors_design_one_group"]]))
    expect_identical(ruvFactorsDesignSentences(NULL, texts), character(0))
})

test_that("T9 the record keeps the design's rows, the values and the limit as numbers, counts and names, without sample values or label values", {
    design <- k327Design()
    design$run_order <- c(5, 12, 1, 8, 3, 10, 7, 2, 11, 4, 9, 6)
    set.seed(3279L)
    values <- matrix(stats::rnorm(60 * 12), 60, 12, dimnames = list(sprintf("F%03d", 1:60), design$Run))
    W <- k327Factors(design)
    check <- ruvGroupAssociationCheck(W, design$group, "proteomics", "groups_all_features", "num_sv_be")
    product <- buildRuvDiagnosticsProduct("after", "cheap", list(scale = "log2_median", group_column = "group", sample_column = "Run",
        technical_replicate_column = "tech_rep_group", assays = list(proteins = list(values = values, design = design, units = NULL,
            run = list(legacy = FALSE, terms = W, test_values = values, all_features = FALSE, supplied = FALSE, k = 2L, association = check,
                setting = list(omic = "proteomics", ruv_design = "groups_all_features", ruv_k_rule = "num_sv_be", earlier_approach = FALSE))))))
    expect_identical(product$schema, RUV_DIAGNOSTICS_SCHEMA)
    d6 <- product$assays$proteins$d6
    section <- ruvDiagnosticsRecordSection(product)
    recorded <- section$assays$proteins$d6
    expect_true(all(c("design", "design_values", "limit") %in% names(recorded)))
    expect_identical(intersect(names(recorded), c("samples", "scores", "group", "labels")), character(0))
    expect_identical(recorded$design, as.list(d6$design))
    expect_identical(recorded$design_values, list(rows = c("1", "2"), columns = d6$design$column,
        values = list(unname(d6$design_values[1L, ]), unname(d6$design_values[2L, ]))))
    expect_identical(recorded$limit, d6$limit)
    expect_identical(recorded$limit$setting, list(omic = "proteomics", ruv_design = "groups_all_features", ruv_k_rule = "num_sv_be"))
    expect_identical(recorded$limit$threshold, check$ruv_group_association_threshold)
    # no sample name and no label value of the design is in the record's D6
    words <- unlist(rapply(recorded, as.character, classes = "character", how = "list"), use.names = FALSE)
    labels <- unique(unlist(lapply(design[c("Run", "group", "batch", "tech_rep_group")], as.character), use.names = FALSE))
    expect_identical(intersect(words, labels), character(0))
    # JSON round trip at full precision
    json <- jsonlite::toJSON(section, auto_unbox = TRUE, digits = I(17), null = "null", na = "null")
    leaves <- function(x) {
        numbers <- rapply(x, function(value) as.numeric(value), classes = c("numeric", "integer"), how = "unlist")
        sort(unname(numbers[is.finite(numbers)]))
    }
    expect_identical(leaves(jsonlite::fromJSON(json, simplifyVector = FALSE)), leaves(section))
    # the workbook's sheet lists them
    rows <- workflowRuvDiagnosticsRows(list(ruv_diagnostics = list(after = list(cheap = section))))
    fields <- rows$field[rows$diagnostic %in% "d6"]
    expect_true(all(c("limit.outcome", "limit.setting.omic", "limit.setting.ruv_design", "limit.setting.ruv_k_rule") %in% fields))
    expect_true(any(startsWith(fields, "design.column")) && any(startsWith(fields, "design.reference")) &&
        any(startsWith(fields, "design_values.values")))
})

test_that("G guard: the check's record fields, its thresholds and the panel's existing sentences are as they were", {
    expect_identical(RUV_DESIGN_RECORD_FIELDS, c("ruv_design", "ruv_replicate_structure", "ruv_grouping_variable", "ruv_k_rule", "ruv_k_typed",
        "ruv_k", "ruv_k_estimate", "ruv_k_seed", "ruv_k_permutations", "ruv_control_rule", "ruv_control_list_sha256", "ruv_control_list_count",
        "ruv_control_list_found", "ruv_control_count", "ruv_first_pass_rule", "ruv_da_method", "ruv_se_method", "ruv_test_method",
        "ruv_batch_column", "ruv_batch_levels"))
    expect_identical(ruvGroupAssociationRecordFields, c("ruv_group_association", "ruv_group_association_threshold", "ruv_group_association_flag",
        "ruv_group_association_outcome", "ruv_group_association_source", "ruv_group_association_basis", "ruv_group_association_fdp_0",
        "ruv_group_association_fdp_03", "ruv_group_association_fdp_06", "ruv_group_association_uncorrected_06",
        "ruv_group_association_reference")) # VAL-833 (KIT-340): the reference beside the check, for the wording only
    thresholds <- ruvGroupAssociationThresholds()
    expect_identical(thresholds[c("omic", "ruv_design", "ruv_k_rule", "threshold")], data.frame(
        omic = c("proteomics", "proteomics", "proteomics", "transcriptomics", "lipidomics", "metabolomics", "lipidomics", "metabolomics"),
        ruv_design = c("groups_all_features", "supplied_controls", "first_pass_nulls", "groups_all_features", "groups_all_features",
            "groups_all_features", "supplied_controls", "supplied_controls"),
        ruv_k_rule = c("num_sv_be", "num_sv_be", "sweep_bounded", "num_sv_be", "num_sv_be", "num_sv_be", "num_sv_be", "num_sv_be"),
        threshold = c(0.058077853, 0.070068989, 0.16376377, 0.038965628, 0.088611623, 0.088611623, 0.19494193, 0.19494193),
        stringsAsFactors = FALSE))
    texts <- k327Texts()
    expect_identical(texts[c("diag_d6", "diag_d6_batch", "diag_d6_joint")], c(
        diag_d6 = "Factor %s against your groups: %s (a factor unrelated to your groups: at most %s in 95 of 100).",
        diag_d6_batch = "Factor %s against your batch: %s (a factor unrelated to your batch: at most %s in 95 of 100).",
        diag_d6_joint = "All %s factors together: %s (unrelated factors: at most %s)."))
    expect_identical(texts[c("association_detectable", "association_not_detectable", "association_no_limit", "association_typed_k_equals",
        "association_not_measured", "association_dia_limpa", "association_legacy", "association_column")], c(
        association_detectable = paste("An estimated unwanted factor is associated with your groups (%s; values above %s",
            "are detectable for this approach). In simulation, this approach's false discovery proportion at a 5%% target",
            "was %s with no association, %s at 0.3 and %s at 0.6. Without correction it was %s at 0.6."),
        association_not_detectable = paste("No association between the estimated unwanted factors and your groups was",
            "detectable (largest %s; detection limit %s)."),
        association_no_limit = paste("Largest association of an estimated unwanted factor with your groups: %s. No detection",
            "limit has been established for this approach with this rule for the number of factors."),
        association_typed_k_equals = paste("Your number of factors equals the estimated number, so the detection limit of the",
            "estimated number applies."),
        association_not_measured = "not measured",
        association_dia_limpa = paste("Largest association of an estimated unwanted factor with your groups: %s. In DIA with",
            "limpa no detection limit has been established: in simulation a candidate limit was exceeded in 86%% of data",
            "sets at an association of 0.6 and in only 37%% at 0.3, so only strong associations would be detectable."),
        association_legacy = paste("No detection limit exists for the approach of earlier versions: the association of its",
            "factors with your groups does not show this condition, so it is not checked."),
        association_column = "Unwanted factors and your groups"))
})

test_that("G guard: D6's existing elements are the statistics they were, with or without the design's columns", {
    design <- k327Design()
    W <- k327Factors(design)
    declaration <- omicBatchDeclaration(design, "group")
    d6 <- ruvDiagD6(W, design$group, design$batch, declaration)
    reference <- function(labels, k) ruvDesignCorrelationReference(labels, k, draws = 2000L, level = 0.95)
    expect_identical(d6$factors, data.frame(factor = 1:2, group = ruvFactorGroupAssociations(W, design$group),
        group_reference = reference(design$group, 1L), batch = ruvFactorGroupAssociations(W, design$batch),
        batch_reference = reference(design$batch, 1L)))
    expect_identical(d6$joint, ruvFactorDesignCorrelation(W, design$group))
    expect_identical(d6$joint_reference, reference(design$group, 2L))
    expect_identical(d6$reference, list(seed = 20261204L, draws = 2000L, level = 0.95))
    expect_identical(d6[c("status", "k", "groups", "association_source", "batch_declared", "first_pass_check")],
        list(status = "ok", k = 2L, groups = 2L, association_source = "computed", batch_declared = TRUE, first_pass_check = FALSE))
    # with the columns read (absent on base, where the call is the one above), the existing elements are identical
    existing <- c("status", "k", "groups", "association_source", "batch_declared", "factors", "joint", "joint_reference", "first_pass_check",
        "reference", "samples", "scores", "group", "labels")
    expect_identical(names(d6)[seq_along(existing)], existing)
    with_columns <- if (exists("ruvDiagDesignColumns", mode = "function")) k327D6(W, design) else d6
    expect_identical(with_columns[existing], d6[existing])
})

test_that("G guard: no pre-selection, availability rule, warning or refusal reads this ticket's functions", {
    ticket <- c("ruvDiagDesignColumns", "ruvDiagD6Design", "ruvDiagD6Limit", "ruvFactorsDesignShown", "ruvFactorsDesignSize",
        "ruvFactorsDesignLimitSentence", "ruvFactorsDesignColumnNotes", "ruvFactorsDesignSentences", "ruvFactorsDesignAltText",
        "ruvFactorsDesignPanels", "plotRuvFactorsDesign", "ruvFactorsDesignPixels", "ruvFactorsDesignNumber", "omicNormRuvFactorsDesignSlots")
    # the only callers: D6 and its run, the diagnostics' plot, tags and outputs, and the RUV QC tab's slots
    allowed <- c(ticket, "ruvDiagD6", "computeRuvDiagnosticsOfRun", "plotRuvDiagnostic", "ruvDiagnosticsAssayTags",
        "registerOmicNormRuvDiagnosticsOutputs", "omicNormRuvKDiagnosticSlots",
        # parts C and D: the figure's value for its file, the file's writers and the transcriptomics composite action
        "ruvFactorsDesignValue", "writeRuvFactorsDesignFigure", "drawDiaRuvFactorsDesignFigure", "computeWorkflowTrxCompositeFigureAction")
    namespace <- asNamespace("MultiScholaR")
    callers <- Filter(function(name) {
        value <- get(name, envir = namespace)
        is.function(value) && !is.primitive(value) && any(ticket %in% all.names(body(value)))
    }, ls(namespace, all.names = TRUE))
    expect_identical(setdiff(callers, allowed), character(0))
    for (name in c("omicNormRuvMarkTable", "omicNormRuvAvailabilityKey")) {
        expect_true(is.function(get(name, envir = namespace)), info = name)
        expect_false(name %in% callers, info = name)
    }
})

# ---- T6, T7 and the run without factors (parts C and D; VAL-774, VAL-821): the figure's file, the composite's row, the
# composite's identity and the own-files lists, per route. Each cell reads the functions the route's publication and
# worker call. The figure's value is made by a reader of its own per route (the factors, the design rows and the
# recorded check); the cells hold it equal to D6 of the after-stage product on every drawn element.

k327Drawn <- c("status", "k", "factors", "design", "design_values", "limit", "scores", "group")
k327Sha <- function(path) digest::digest(file = path, algo = "sha256")
k327Image <- function(path, height = 20L, width = 30L, shade = 0.5) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    png::writePNG(array(shade, c(height, width, 3L)), path)
    path
}
# The file a writer leaves equals the one writer applied to the product's D6, and has the size function's size.
k327ExpectFile <- function(path, d6, texts, info) {
    expect_true(file.exists(path), info = info)
    reference <- withr::local_tempfile(fileext = ".png")
    expect_identical(writeRuvFactorsDesignFigure(d6, texts, reference), reference, info = info)
    expect_identical(k327Sha(path), k327Sha(reference), info = info)
    size <- ruvFactorsDesignSize(d6)
    pixels <- dim(png::readPNG(path, native = TRUE))
    expect_lte(abs(pixels[[1L]] - size$height * size$dpi), 1, label = paste(info, "height in pixels"))
    expect_lte(abs(pixels[[2L]] - size$width * size$dpi), 1, label = paste(info, "width in pixels"))
}
k327ProtStageImages <- function(qc) {
    for (stage in c("pre_norm", "post_norm", "ruv_corrected")) for (kind in c("pca", "density", "rle", "correlation")) {
        k327Image(file.path(qc, sprintf("%s_%s.png", stage, kind)))
    }
    invisible(qc)
}
# T5.1's run
k327ClassicParameters <- function() list(norm_method = "quantile", ruv_mode = "manual", auto_percentage_min = NULL, auto_percentage_max = NULL,
    separation_metric = NULL, k_penalty_weight = NULL, adaptive_k_penalty = NULL, ruv_percentage = 50, ruv_k = 1, grouping = "group",
    ruv_design = "groups_all_features", ruv_k_rule = "user", ruv_k_seed = NULL)
k327ClassicRun <- function(parameters, technical = TRUE, env = parent.frame()) {
    manager <- newDIAStateAdapter(newWorkflowEntityStore(withr::local_tempdir(.local_envir = env), "kit-327-classic-files", "DIA"),
        WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager), envir = env)
    manager$.context$reference_states <- TRUE
    setDIAStepProvenance(manager, "design_builder")
    object <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small"))
    if (!technical) object@design_matrix$tech_rep_group <- as.character(object@design_matrix$Run)
    manager$saveState("protein_replicate_filtered", object, list(), "source")
    start <- getWorkflowStateReference(manager)
    run <- k327Quiet(withDIAStateScope(manager, function() {
        run <- computeDIAReferenceNormalization(manager, start, parameters)
        commit <- diaNormalizationCommit(manager, parameters, run)
        commitWorkflowReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
        run
    }))
    list(manager = manager, run = run)
}

test_that("T6 proteomics composite: the factor figure is one row across the full width (panel n) at its own shape, every other row keeps its height, and without it the layout is as before", {
    qc <- k327ProtStageImages(withr::local_tempdir())
    quiet <- function(...) NULL
    before <- resolveProtNormCompositeFigureInputs("manual", qc)
    expect_identical(names(before), c("ncol", "plotFiles", "rowLabels", "columnLabels"))
    built_before <- generateProtNormCompositeFromFiles(before$plotFiles, before$ncol, before$rowLabels, before$columnLabels, messageFn = quiet)
    expect_equal(c(built_before$width, built_before$height), c(13, 26))
    weights_before <- built_before$plot$patches$layout$heights
    expect_equal(weights_before, c(0.2, rep(c(0.1, 1), 4L), 0.1, 0.75))
    # an empty list of full-width rows is the call of before
    built_empty <- generateProtNormCompositeFromFiles(before$plotFiles, before$ncol, before$rowLabels, before$columnLabels, messageFn = quiet,
        fullRows = list())
    expect_equal(built_empty[c("width", "height")], built_before[c("width", "height")])
    expect_equal(built_empty$plot$patches$layout$heights, weights_before)

    factors <- k327Image(file.path(qc, "ruv_factors_design.png"), height = 60L, width = 130L)
    inputs <- resolveProtNormCompositeFigureInputs("manual", qc)
    expect_identical(inputs[names(before)], before)
    expect_identical(inputs$fullRows, list(ruv_factors_design = list(file = factors, label = "n)")))
    built <- generateProtNormCompositeFromFiles(inputs$plotFiles, inputs$ncol, inputs$rowLabels, inputs$columnLabels, messageFn = quiet,
        fullRows = inputs$fullRows)
    image_height <- 13 * 60 / 130
    expect_equal(built$width, 13)
    expect_equal(built$height, 26 + 0.1 * 26 / sum(weights_before) + image_height)
    weights <- built$plot$patches$layout$heights
    expect_identical(length(weights), length(weights_before) + 2L)
    inches <- weights / sum(weights) * built$height
    # every row of before keeps its height in inches (the old formula would shrink each by about a tenth)
    expect_equal(inches[seq_along(weights_before)], weights_before / sum(weights_before) * 26, tolerance = 1e-9)
    # the new row is as high as the image at the figure's width
    expect_equal(inches[[length(inches)]], image_height, tolerance = 1e-9)

    # no row without a RUV column, without a folder, or without the file
    expect_null(resolveProtNormCompositeFigureInputs("skip", qc)$fullRows)
    expect_null(resolveProtNormCompositeFigureInputs("manual", NULL)$fullRows)
    # DIA with limpa: panel n also where the layout has no panel m (no canonical-correlation image)
    limpa <- resolveDiaLimpaCompositeFigureInputs("covariates", qc, "none")
    expect_null(limpa$rowLabels$cancor)
    expect_identical(limpa$fullRows, list(ruv_factors_design = list(file = factors, label = "n)")))
    expect_null(resolveDiaLimpaCompositeFigureInputs("skip", qc, "none")$fullRows)

    # the generator is called as before for a layout without the row, and with the row where there is one
    calls <- list()
    record <- function(...) {
        calls[[length(calls) + 1L]] <<- names(list(...))
        NULL
    }
    generateProtNormCompositeQcFigure("manual", qc, "proteomics", generateCompositeFn = record, messageFn = quiet)
    generateProtNormCompositeQcFigure("skip", qc, "proteomics", generateCompositeFn = record, messageFn = quiet)
    expect_identical(calls, list(c("plotFiles", "ncol", "rowLabels", "columnLabels", "fullRows"), c("plotFiles", "ncol", "rowLabels", "columnLabels")))

    # the list of replaced panels names panel n when the factor figure is a placeholder
    k327Image(file.path(qc, "proteomics_composite_QC_figure.png"))
    expect_null(writeProtNormCompositePlaceholders("manual", qc, "proteomics"))
    writeLines("the figure could not be drawn", paste0(factors, ".placeholder"))
    listed <- writeProtNormCompositePlaceholders("manual", qc, "proteomics")
    expect_identical(readLines(listed), "n\truv_factors_design")
})

test_that("T6.1 classic proteomics: the figure's value equals the product's D6, its file is that value drawn, and the composite's identity follows the file", {
    skip_if_not_installed("sva")
    fixture <- k327ClassicRun(k327ClassicParameters())
    manager <- fixture$manager
    saved <- fixture$run$value
    d6 <- k327ProtRequest(manager)$assays$proteins$d6
    expect_identical(d6$status, "ok")
    figure <- withDIAStateScope(manager, function() diaRuvFactorsDesignValue(manager, saved))
    expect_equal(figure[k327Drawn], d6[k327Drawn])
    texts <- omicNormRuvRunTable("proteomics")$texts
    qc <- k327ProtStageImages(withr::local_tempdir())
    path <- drawDiaRuvFactorsDesignFigure(qc, function() figure, texts)
    expect_identical(path, file.path(qc, "ruv_factors_design.png"))
    k327ExpectFile(path, d6, texts, "classic")
    expect_false(file.exists(paste0(path, ".placeholder")))

    # the identity of the composite: equal for equal factor figures, different for different ones, and without the
    # figure what it was before (the stage images alone)
    identities <- function(mode = "manual") withDIAStateScope(manager, function() diaCompositeFigureIdentities(manager, fixture$run$reference,
        mode, qc))
    with_figure <- identities()
    expect_identical(identities(), with_figure)
    skip_with <- identities("skip")
    kept <- withr::local_tempfile(fileext = ".png")
    file.copy(path, kept)
    k327Image(path, height = 60L, width = 130L)
    other_figure <- identities()
    expect_false(identical(other_figure$png, with_figure$png))
    file.copy(kept, path, overwrite = TRUE)
    expect_identical(identities(), with_figure)
    unlink(path)
    without <- identities()
    expect_false(identical(without$png, with_figure$png))
    expect_identical(identities("skip"), skip_with)
    stages <- sort(list.files(qc, pattern = "^(pre_norm|post_norm|ruv_corrected)_(pca|density|rle|correlation)[.]png$"), method = "radix")
    images <- stats::setNames(vapply(file.path(qc, stages), k327Sha, ""), stages)
    expect_identical(without$png, newSavedWorkflowScientificIdentity(fixture$run$reference$entity_id, "dia-composite-qc-figure-v1",
        digest::digest(list(ruv_mode = "manual", images = images), algo = "sha256"), "png", manager$.context$software))

    # a value that is not drawn leaves no file and no marker of that name
    k327Image(path)
    writeLines("stale", paste0(path, ".placeholder"))
    expect_null(drawDiaRuvFactorsDesignFigure(qc, function() list(status = "no_terms"), texts))
    expect_false(any(file.exists(paste0(path, c("", ".placeholder")))))
    # a reader that fails costs the figure only
    expect_null(k327Quiet(drawDiaRuvFactorsDesignFigure(qc, function() stop("unreadable"), texts)))
    expect_false(file.exists(path))
})

test_that("T6.2 DIA with limpa: the figure's value equals the product's D6 under a declared rule and in correction mode, and its file is that value drawn", {
    skip_if_not_installed("sva")
    skip_if_not_installed("limpa")
    texts <- omicNormRuvRunTable("proteomics", "DIA_LIMPA")$texts
    for (route in c("declared", "correction")) {
        fixture <- k327LimpaStore()
        manager <- fixture$manager
        parameters <- if (identical(route, "declared")) {
            ids <- sort(as.character(fixture$quantified@protein_quant_table[[fixture$quantified@protein_id_column]]))
            resolveDIARuvCovariatesParameters(list(), "group", ruv_control_rule = "supplied_list",
                ruv_control_ids = ids[seq(1L, length(ids), by = 2L)], ruv_k_rule = "user", ruv_k = 1)
        } else {
            resolveDIARuvCovariatesParameters(list(), "group", "correction")
        }
        run <- k327LimpaRun(manager, parameters)
        d6 <- k327ProtRequest(manager)$assays$proteins$d6
        expect_identical(d6$status, "ok", info = route)
        figure <- withDIAStateScope(manager, function() diaLimpaRuvFactorsDesignValue(manager, run$value))
        expect_equal(figure[k327Drawn], d6[k327Drawn], info = route)
        qc <- withr::local_tempdir()
        path <- drawDiaRuvFactorsDesignFigure(qc, function() figure, texts)
        k327ExpectFile(path, d6, texts, paste("limpa", route))
        if (identical(route, "declared")) {
            # a product without factors has no figure
            none <- withDIAStateScope(manager, function() diaLimpaRuvFactorsDesignValue(manager, list(W = matrix(0, 12L, 0L))))
            expect_identical(none, list(status = "no_terms"))
        }
    }
})

test_that("T6.3 transcriptomics: the composite action writes the factor figure and stacks it below the grid; a run without factors writes the grid alone", {
    texts <- omicNormRuvRunTable("transcriptomics")$texts
    binding <- omicsDeclarationBindings()$transcriptomics
    ratio <- function(path) {
        pixels <- dim(png::readPNG(path, native = TRUE))
        pixels[[1L]] / pixels[[2L]]
    }
    for (route in c("declared", "none")) {
        fixture <- k327TrxOwner()
        owner <- fixture$owner
        k327Quiet(runTrxReferenceRuvs(owner, NULL, list(), design_parameters = if (identical(route, "declared")) {
            trxRuvDesignParameters("groups_all_features", 2L, "user")
        } else {
            trxRuvDesignParameters("none")
        }))
        corrected <- getWorkflowStateReference(owner)
        d6 <- k327OmicsRequest(binding, owner, "trx_ruv_diagnostics")$assays$genes$d6
        figure <- withWorkflowStateScope(owner, function() trxRuvFactorsDesignValue(owner, readWorkflowOmicsState(binding, owner, corrected),
            trxStateRuvs(owner, corrected)))
        display <- k327Quiet(runWorkflowOmicsPublicationInProcess(binding, owner, "trx_composite_figure",
            list(figure = "normalization_comparison"), fixture$paths))
        expect_true(isTRUE(display$saved), info = paste(route, display$message))
        graphs <- fixture$paths$publication_graphs_dir
        grid <- file.path(graphs, "normalization_comparison_grid.png")
        factors <- file.path(graphs, "ruv_factors_design.png")
        expect_true(file.exists(grid), info = route)
        if (identical(route, "declared")) {
            expect_identical(d6$status, "ok")
            expect_equal(figure[k327Drawn], d6[k327Drawn])
            k327ExpectFile(factors, d6, texts, "transcriptomics")
            expect_equal(ratio(grid), (9 + ruvFactorsDesignSize(d6)$height) / 15, tolerance = 0.01)
            # each of the two figures is placed whole: the drawn table holds the upper figure's title and caption and the
            # factor figure's title (read from the drawn table, not from the object)
            upper <- ggplot2::ggplot() + ggplot2::labs(title = "The grid's title", caption = "Top Row: PCA Plots. Bottom Row: RLE Plots.")
            stacked <- patchwork::wrap_plots(list(patchwork::wrap_elements(full = upper),
                patchwork::wrap_elements(full = plotRuvFactorsDesign(d6, texts))), ncol = 1L, heights = c(9, ruvFactorsDesignSize(d6)$height))
            labels <- function(grob) c(if (is.character(grob$label)) grob$label,
                unlist(lapply(c(unclass(grob$grobs), unclass(grob$children)), labels)))
            drawn <- labels(patchwork::patchworkGrob(stacked))
            for (text in c("The grid's title", "Top Row: PCA Plots. Bottom Row: RLE Plots.", texts[["factors_design_title"]])) {
                expect_true(any(grepl(text, drawn, fixed = TRUE)), info = text)
            }
        } else {
            # VAL-821: a run without factors says so in the tab and writes no figure and no third row
            expect_identical(d6, list(status = "no_terms"))
            expect_identical(figure, list(status = "no_terms"))
            expect_false(file.exists(factors))
            expect_equal(ratio(grid), 9 / 15, tolerance = 0.01)
            expect_identical(ruvFactorsDesignSentences(d6, texts), unname(texts[["factors_design_no_factor"]]))
        }
    }
    expect_true("ruv_factors_design.png" %in% basename(omicNormOwnFiles(binding, list(publication_graphs_dir = "graphs"))))
})

test_that("T6.4 lipidomics and metabolomics: one file per assay with factors, equal to the product's D6 drawn; each assay's row is directly below its own rows", {
    skip_if_not_installed("sva")
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    cases <- list(lipidomics = list(object = k327LipidObject(), owner = lipidDeclarationsOwner, operation = "lipid_ruv_diagnostics",
        assays = c("pos", "neg")),
        metabolomics = list(object = k327MetabObject(c("LCMS_Pos", "GCMS")), owner = metabDeclarationsOwner,
            operation = "metab_ruv_diagnostics", assays = c("LCMS_Pos", "GCMS")))
    for (omic in names(cases)) {
        case <- cases[[omic]]
        fixture <- case$owner(withr::local_tempdir(), object = case$object)
        owner <- fixture$owner
        withr::defer(closeDIAStateAdapter(owner))
        binding <- omicsDeclarationBindings()[[omic]]
        texts <- omicNormRuvRunTable(omic)$texts
        k327Quiet(runWorkflowOmicsReferenceRuv(binding, owner, list(ruv_design = "groups_all_features", ruv_grouping_variable = "group",
            ruv_k = 1L, ruv_k_rule = "user", ruv_k_seed = NULL), fixture$workflow$config_list))
        state <- readWorkflowOmicsState(binding, owner, getWorkflowStateReference(owner))
        after <- k327OmicsRequest(binding, owner, case$operation)
        values <- omicsRuvFactorsDesignValues(state, omic)
        expect_identical(names(values), case$assays, info = omic)
        qc <- withr::local_tempdir()
        # only the RUV-corrected stage writes the figures
        expect_identical(writeOmicsRuvFactorsDesignFigures(state, qc, "post_norm", omic), character())
        expect_identical(list.files(qc), character(), info = omic)
        written <- writeOmicsRuvFactorsDesignFigures(state, qc, "ruv_corrected", omic)
        safe <- gsub("[^A-Za-z0-9]", "_", tolower(case$assays))
        expect_identical(written, file.path(qc, paste0(safe, "_ruv_factors_design.png")), info = omic)
        for (assay in case$assays) {
            d6 <- after$assays[[assay]]$d6
            expect_equal(values[[assay]][k327Drawn], d6[k327Drawn], info = paste(omic, assay))
            k327ExpectFile(file.path(qc, ruvFactorsDesignFileName(assay)), d6, texts, paste(omic, assay))
        }
        # the own-files list of the tab names each assay's figure
        own <- omicNormOwnFiles(binding, stats::setNames(list(qc), binding$qc_dir_role), case$assays)
        expect_true(all(written %in% own), info = omic)
        # a state of an option that keeps no factors has no figure, and a value that is not drawn removes an earlier file
        undeclared <- state
        undeclared@args$ruvFactorsDeclaration <- NULL
        expect_identical(omicsRuvFactorsDesignValues(undeclared, omic), list(), info = omic)
        expect_null(writeRuvFactorsDesignFigure(list(status = "no_terms"), texts, written[[1L]]))
        expect_false(file.exists(written[[1L]]), info = omic)

        # the composite's layout: with both files, each assay's row directly below its own four rows
        k327Image(written[[1L]], height = 60L, width = 130L)
        for (name in safe) for (stage in c("pre_norm", "post_norm", "ruv_corrected")) for (kind in c("pca", "density", "rle", "correlation")) {
            k327Image(file.path(qc, sprintf("%s_%s_%s.png", name, stage, kind)))
        }
        captured <- NULL
        layout <- writeWorkflowOmicsNormComposite(qc, case$assays, "manual", omic, generateCompositeFn = function(...) {
            captured <<- list(...)
            NULL
        })
        expect_identical(names(layout$fullRows), paste0(safe, "_ruv_factors_design"), info = omic)
        expect_identical(unname(vapply(layout$fullRows, function(row) row$after, "")), paste0(safe, "_correlation"), info = omic)
        expect_identical(unname(vapply(layout$fullRows, function(row) row$file, "")), written, info = omic)
        expect_identical(captured$fullRows, layout$fullRows, info = omic)
        first <- png::readPNG(written[[1L]], native = TRUE)
        second <- png::readPNG(written[[2L]], native = TRUE)
        built <- k327Quiet(omicsNormCompositeFromFiles(layout$allPlotFiles, 3, layout$allRowLabels, layout$columnLabels, fullRows = layout$fullRows))
        weights <- built$plot$patches$layout$heights
        row <- function(pixels) 3 * dim(pixels)[[1L]] / dim(pixels)[[2L]] / 0.7
        expect_equal(weights, c(0.2, rep(c(0.1, 1), 4L), 0.1, row(first), rep(c(0.1, 1), 4L), 0.1, row(second)), info = omic)
        expect_equal(built$height, (13 / 3) * 0.7 * sum(weights), info = omic)
        # a full-width row is as high as its image at the figure's width; a stage row is as high as before
        expect_equal(row(first) / sum(weights) * built$height, 13 * 60 / 130, info = omic)
        # without the files: the call, the layout and the size of before
        unlink(written)
        captured <- NULL
        plain <- writeWorkflowOmicsNormComposite(qc, case$assays, "manual", omic, generateCompositeFn = function(...) {
            captured <<- list(...)
            NULL
        })
        expect_null(plain$fullRows, info = omic)
        expect_identical(length(captured), 4L, info = omic)
        expect_identical(plain[c("allPlotFiles", "columnLabels")], layout[c("allPlotFiles", "columnLabels")], info = omic)
        # the panel letters run on without the rows (a to x), and with them each factor row takes the next letter (m and z)
        expect_identical(unlist(plain$allRowLabels, use.names = FALSE), paste0(letters[1:24], ")"), info = omic)
        expect_identical(unlist(layout$allRowLabels, use.names = FALSE), paste0(letters[c(1:12, 14:25)], ")"), info = omic)
        expect_identical(unname(vapply(layout$fullRows, function(row) row$label, "")), c("m)", "z)"), info = omic)
        built_plain <- k327Quiet(omicsNormCompositeFromFiles(plain$allPlotFiles, 3, plain$allRowLabels, plain$columnLabels))
        expect_equal(built_plain$plot$patches$layout$heights, c(0.2, rep(c(0.1, 1), 8L)), info = omic)
        expect_equal(built_plain$height, (13 / 3) * 0.7 * 9, info = omic)
        # no RUV column: no row, whatever the folder holds
        k327Image(file.path(qc, ruvFactorsDesignFileName(case$assays[[1L]])))
        expect_null(writeWorkflowOmicsNormComposite(qc, case$assays, "skip", omic, generateCompositeFn = function(...) NULL)$fullRows, info = omic)
    }
})

test_that("T7 a later run removes the figure of an earlier one: the own-files lists of every route name it, with its marker on proteomics", {
    plant <- function(dir) {
        files <- file.path(dir, paste0("ruv_factors_design.png", c("", ".placeholder")))
        k327Image(files[[1L]])
        writeLines("note", files[[2L]])
        files
    }
    # classic proteomics: a normalisation removes it, a correlation step does not
    qc <- withr::local_tempdir()
    files <- plant(qc)
    k327Quiet(removeProtNormOwnFiles(list(protein_qc_dir = qc), "correlation"))
    expect_true(all(file.exists(files)))
    k327Quiet(removeProtNormOwnFiles(list(protein_qc_dir = qc), "normalization"))
    expect_false(any(file.exists(files)))
    # DIA with limpa: a RUV covariates run removes it when it starts
    files <- plant(qc)
    k327Quiet(removeDiaLimpaRuvMarkers(list(protein_qc_dir = qc)))
    expect_false(any(file.exists(files)))
    # DIA with limpa: a table that no longer carries the RUV result (a correlation filter after a RUV step, Skip RUV)
    # loses it, and the figure rebuilt with two columns has no such row
    files <- plant(qc)
    source <- withr::local_tempdir()
    saveRDS(list(), file.path(source, "ruv_optimization_results.RDS"))
    k327Quiet(removeProtNormLeftoverRuvResults(list(source_dir = source, protein_qc_dir = qc)))
    expect_false(any(file.exists(c(files, file.path(source, "ruv_optimization_results.RDS")))))
    expect_null(resolveDiaLimpaCompositeFigureInputs("skip", qc, "none")$fullRows)
    # as before for paths without a QC folder or without any folder
    saveRDS(list(), file.path(source, "ruv_optimization_results.RDS"))
    k327Quiet(removeProtNormLeftoverRuvResults(list(source_dir = source)))
    expect_false(file.exists(file.path(source, "ruv_optimization_results.RDS")))
    expect_identical(removeProtNormLeftoverRuvResults(list()), character())
    # the session export lists the figure
    expect_true(any(grepl("ruvFactorsDesignFileName()", deparse(collectDIANativeGuiFiles), fixed = TRUE)))
})

test_that("VAL-821 a classic run without RUV factors: the tab says no factor was estimated; no figure, no marker and no composite row", {
    skip_if_not_installed("sva")
    skip_if_not_installed("limma")
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    parameters <- list(norm_method = "quantile", ruv_mode = "skip", auto_percentage_min = NULL, auto_percentage_max = NULL,
        separation_metric = NULL, k_penalty_weight = NULL, adaptive_k_penalty = NULL, ruv_percentage = 50, ruv_k = 1, grouping = "group",
        ruv_design = "none", ruv_k_rule = NULL, ruv_k_seed = NULL)
    # the run of KIT-316's T13 (a design without technical replicates)
    fixture <- k327ClassicRun(parameters, technical = FALSE)
    manager <- fixture$manager
    texts <- omicNormRuvRunTable("proteomics")$texts
    d6 <- k327ProtRequest(manager)$assays$proteins$d6
    expect_identical(d6, list(status = "no_terms"))
    expect_identical(ruvFactorsDesignSentences(d6, texts), unname(texts[["factors_design_no_factor"]]))
    expect_identical(withDIAStateScope(manager, function() diaRuvFactorsDesignValue(manager, fixture$run$value)), list(status = "no_terms"))
    qc <- k327ProtStageImages(withr::local_tempdir())
    expect_null(drawDiaRuvFactorsDesignFigure(qc, function() d6, texts))
    expect_false(any(file.exists(file.path(qc, paste0("ruv_factors_design.png", c("", ".placeholder"))))))
    expect_null(resolveProtNormCompositeFigureInputs(parameters$ruv_mode, qc)$fullRows)
    expect_null(writeRuvFactorsDesignFigure(d6, texts, file.path(qc, "ruv_factors_design.png")))
})
