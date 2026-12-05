# KIT-314 Part B, lipidomics and metabolomics (VAL-561): the two batch designs (`batch_in_model`, `groups_all_features_batch`). The
# batch is the design's `batch` column, carried in the DA model as a fixed term beside the groups, never as a W column; the factors of
# the combined design are limited by the rank of [groups, batch]; a feature that loses estimability of a contrast under the batch
# is not tested and is listed. The panel offers the options only with test features on and a declared batch, and the Skip
# pre-selection of both omics is unchanged.

kit314OmicsQuiet <- function(expr) {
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

# Two assays, two groups of six crossing two batches (every batch holds three of each group), a batch step and one factor, no
# missing values; `seen_only` names a feature of the first assay observed only in the given samples.
kit314OmicsFixture <- function(seed = 3141L, features = 40L, batch = NULL, seen_only = NULL) {
    set.seed(seed)
    design <- data.frame(Sample_ID = sprintf("S%02d", 1:12), group = rep(c("A", "B"), each = 6L),
        batch = rep(c("b1", "b2"), 6L), stringsAsFactors = FALSE)
    if (!is.null(batch)) design$batch <- batch
    n <- nrow(design)
    step <- as.numeric(design$batch == "b2")
    f <- stats::rnorm(n)
    assays <- lapply(c(pos = "pos", neg = "neg"), function(assay) {
        y <- stats::rnorm(features, 20, 2) + outer(c(rep(1, 6L), rep(0, features - 6L)), as.numeric(design$group == "B")) +
            outer(stats::rnorm(features, sd = 0.8), step) + outer(stats::rnorm(features, sd = 0.5), f) +
            matrix(stats::rnorm(features * n, sd = 0.4), features)
        dimnames(y) <- list(sprintf("%s_f%03d", assay, seq_len(features)), design$Sample_ID)
        y
    })
    if (!is.null(seen_only)) assays$pos[1L, setdiff(design$Sample_ID, seen_only)] <- NA_real_
    list(design = design, assays = assays, contrasts_tbl = data.frame(contrasts = "groupB-groupA", friendly_names = "B vs A", stringsAsFactors = FALSE))
}
kit314OmicsTable <- function(m) {
    table <- tibble::as_tibble(as.data.frame(m, check.names = FALSE))
    table <- tibble::add_column(table, database_identifier = rownames(m), .before = 1L)
    tibble::add_column(table, name = rownames(m), .after = 1L)
}
kit314OmicsObject <- function(omic, fixture, design = fixture$design) {
    mats <- fixture$assays
    if (identical(omic, "lipid")) {
        methods::new("LipidomicsAssayData", lipid_data = lapply(mats, kit314OmicsTable), lipid_id_column = "database_identifier",
            annotation_id_column = "name", design_matrix = design, sample_id = "Sample_ID", group_id = "group", args = list())
    } else {
        methods::new("MetaboliteAssayData", metabolite_data = lapply(mats, kit314OmicsTable), metabolite_id_column = "database_identifier",
            annotation_id_column = "name", design_matrix = design, sample_id = "Sample_ID", group_id = "group", args = list())
    }
}
kit314OmicsDa <- function(omic, object, fixture, factors) {
    run <- if (identical(omic, "lipid")) runLipidsDA else runMetabolitesDA
    kit314OmicsQuiet(run(object, fixture$contrasts_tbl, "~ 0 + group", 0.05, 0, TRUE, TRUE, ruv_factors = factors))
}
kit314OmicsLong <- function(omic, da) if (identical(omic, "lipid")) da$da_lipids_long else da$da_metabolites_long
kit314OmicsNoFactors <- function(fixture) lapply(stats::setNames(names(fixture$assays), names(fixture$assays)), function(assay)
    list(assay = assay, status = "none", W = NULL, not_tested = character(), ruv_batch_column = "batch"))
kit314OmicsBatch <- c("batch_in_model", "groups_all_features_batch")

test_that("T3/T7 lipidomics and metabolomics tables carry the two batch rows; the panel offers them only with test features on and a declared batch; groups_all_features stays pre-selected (VAL-643)", {
    declaration <- omicBatchDeclaration(kit314OmicsFixture()$design, "group")
    for (features in c("lipids", "metabolites")) {
        table <- omicGuiRuvTableFeature(features)
        ids <- vapply(table$options, `[[`, "", "id")
        expect_true(all(kit314OmicsBatch %in% ids), label = features)
        expect_identical(table$selected, "groups_all_features")
        for (setting in list(NULL, FALSE)) {
            withr::local_options(MultiScholaR.ruv_design_panel = setting)
            marked <- omicNormRuvMarkTable(table, technical = FALSE, batch = declaration)
            expect_false(any(kit314OmicsBatch %in% vapply(marked$options, `[[`, "", "id")), label = paste(features, format(setting)))
            expect_identical(marked$selected, "groups_all_features")
        }
        withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
        marked <- omicNormRuvMarkTable(table, technical = FALSE, batch = declaration)
        expect_true(all(kit314OmicsBatch %in% vapply(marked$options, `[[`, "", "id")), label = features)
        expect_identical(marked$selected, "groups_all_features")
        expect_identical(marked$recommended, "groups_all_features")
        expect_false(any(kit314OmicsBatch %in% vapply(omicNormRuvMarkTable(table, technical = FALSE, batch = NULL)$options, `[[`, "", "id")))
    }
})

test_that("T8 a held supplied list closes both batch options with the reason", {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    declaration <- omicBatchDeclaration(kit314OmicsFixture()$design, "group")
    for (features in c("lipids", "metabolites")) {
        marked <- omicNormRuvMarkTable(omicGuiRuvTableFeature(features), technical = FALSE, batch = declaration, controls = TRUE)
        for (option in Filter(\(option) option$id %in% kit314OmicsBatch, marked$options)) expect_false(is.null(option$unavailable_now), label = option$id)
    }
})

test_that("T6 the combined design's factors: the batch is declared on the record, W is not the batch, k is limited by rank([groups, batch])", {
    skip_if_not_installed("ruv")
    fixture <- kit314OmicsFixture()
    for (omic in c("lipid", "metab")) {
        object <- kit314OmicsObject(omic, fixture)
        run <- kit314OmicsQuiet(runOmicsRuvFactors(object, "groups_all_features", 1L, "user", ruv_batch_column = "batch"))
        expect_identical(run$parameters$ruv_batch_column, "batch")
        for (assay in names(fixture$assays)) {
            record <- run$factors[[assay]]
            expect_identical(record$ruv_batch_column, "batch")
            expect_identical(record$status, "ok")
            expect_identical(colnames(record$W), "W1")
            expect_lt(abs(stats::cor(record$W[, 1L], as.numeric(fixture$design$batch == "b2"))), 0.999)
        }
        # today's design: no batch field anywhere
        plain <- kit314OmicsQuiet(runOmicsRuvFactors(object, "groups_all_features", 1L, "user"))
        expect_null(plain$parameters$ruv_batch_column)
        expect_false("ruv_batch_column" %in% names(plain$factors$pos))
        # k = 9 is within n - groups - 1 but above n - rank([groups, batch]) - 1 = 8
        expect_error(kit314OmicsQuiet(runOmicsRuvFactors(object, "groups_all_features", 9L, "user", ruv_batch_column = "batch")),
            class = "ruv_k_above_limit")
        undeclared <- kit314OmicsObject(omic, fixture, fixture$design[, setdiff(names(fixture$design), "batch")])
        expect_error(runOmicsRuvFactors(undeclared, "groups_all_features", 1L, "user", ruv_batch_column = "batch"), class = "prot_ruv_batch_not_estimable")
        aliased <- fixture$design
        aliased$batch <- aliased$group
        expect_error(runOmicsRuvFactors(kit314OmicsObject(omic, fixture, aliased), "groups_all_features", 1L, "user", ruv_batch_column = "batch"),
            class = "prot_ruv_batch_not_estimable")
    }
})

test_that("T6 the DA model holds the batch term by value, with and without the factors, in both feature classes", {
    skip_if_not_installed("ruv")
    fixture <- kit314OmicsFixture()
    for (omic in c("lipid", "metab")) {
        object <- kit314OmicsObject(omic, fixture)
        id <- if (identical(omic, "lipid")) "lipid_id" else "metabolite_id"
        run <- kit314OmicsQuiet(runOmicsRuvFactors(object, "groups_all_features", 1L, "user", ruv_batch_column = "batch"))
        for (variant in c("combined", "alone")) {
            factors <- if (identical(variant, "combined")) run$factors else kit314OmicsNoFactors(fixture)
            long <- kit314OmicsLong(omic, kit314OmicsDa(omic, object, fixture, factors))
            for (assay in names(fixture$assays)) {
                got <- long[long$assay == assay, ]
                data <- data.frame(group = factor(fixture$design$group), batch = factor(fixture$design$batch))
                if (identical(variant, "combined")) data$W1 <- unname(run$factors[[assay]]$W[fixture$design$Sample_ID, "W1"])
                formula <- if (identical(variant, "combined")) y ~ 0 + group + W1 + batch else y ~ 0 + group + batch
                for (feature in utils::head(got[[id]], 5L)) {
                    data$y <- fixture$assays[[assay]][feature, fixture$design$Sample_ID]
                    coefficients <- stats::coef(stats::lm(formula, data))
                    expect_equal(got$logFC[got[[id]] == feature], unname(coefficients["groupB"] - coefficients["groupA"]), tolerance = 1e-8,
                        label = paste(omic, variant, assay, feature))
                }
            }
        }
    }
})

test_that("T6 a feature that loses estimability of the contrast under the batch is not tested and is listed; the others are", {
    skip_if_not_installed("ruv")
    # observed only in group A batch b1 (S01, S03, S05) and group B batch b2 (S08, S10, S12): the group difference is the batch's
    fixture <- kit314OmicsFixture(seen_only = c("S01", "S03", "S05", "S08", "S10", "S12"))
    for (omic in c("lipid", "metab")) {
        object <- kit314OmicsObject(omic, fixture)
        id <- if (identical(omic, "lipid")) "lipid_id" else "metabolite_id"
        da <- kit314OmicsDa(omic, object, fixture, kit314OmicsNoFactors(fixture))
        long <- kit314OmicsLong(omic, da)
        expect_identical(da$ruv_features_not_tested$pos$batch_not_estimable, "pos_f001", info = omic)
        expect_false("pos_f001" %in% long[[id]], info = omic)
        expect_true("pos_f002" %in% long[[id]], info = omic)
        expect_identical(da$ruv_features_not_tested$neg$batch_not_estimable, character(), info = omic)
    }
})

test_that("T6 the DA input names the batch once after W, refuses an undeclared batch, and leaves a record without a batch as it was", {
    fixture <- kit314OmicsFixture()
    values <- fixture$assays$pos
    design <- fixture$design
    w <- matrix(stats::rnorm(12L), 12L, 1L, dimnames = list(design$Sample_ID, "W1"))
    both <- applyOmicsRuvFactorsToDaInput(values, design, "~ 0 + group", "Sample_ID", list(assay = "pos", status = "ok", W = w,
        not_tested = character(), ruv_batch_column = "batch"), "pos", "group", NULL, "groupB-groupA")
    expect_identical(both$formula_string, "~ 0 + group + W1 + batch")
    alone <- applyOmicsRuvFactorsToDaInput(values, design, "~ 0 + group", "Sample_ID", kit314OmicsNoFactors(fixture)$pos, "pos", "group", NULL, "groupB-groupA")
    expect_identical(alone$formula_string, "~ 0 + group + batch")
    again <- applyOmicsRuvFactorsToDaInput(values, design, "~ 0 + group + batch", "Sample_ID", kit314OmicsNoFactors(fixture)$pos, "pos", "group", NULL, "groupB-groupA")
    expect_identical(again$formula_string, "~ 0 + group + batch")
    expect_error(applyOmicsRuvFactorsToDaInput(values, design[, setdiff(names(design), "batch")], "~ 0 + group", "Sample_ID",
        kit314OmicsNoFactors(fixture)$pos, "pos", "group", NULL, "groupB-groupA"))
    plain <- applyOmicsRuvFactorsToDaInput(values, design, "~ 0 + group", "Sample_ID", list(assay = "pos", status = "ok", W = w, not_tested = character()), "pos", "group")
    expect_identical(plain$formula_string, "~ 0 + group + W1")
    expect_identical(names(plain$not_tested), c("supplied_controls", "not_estimable"))
})

test_that("T6 the request runs the variant that declares ruv_batch_column for the two batch designs only; the legacy declaration refuses it", {
    entry <- workflowOperationEntry("lipid_ruv")
    base <- list(ruv_grouping_variable = "group", ruv_k_rule = "num_sv_be")
    chosen <- function(design) workflowRequestOperation(NULL, entry, NULL, c(base, list(ruv_design = design)))$declaration$parameters
    expect_true("ruv_batch_column" %in% chosen("batch_in_model"))
    expect_true("ruv_batch_column" %in% chosen("groups_all_features_batch"))
    expect_false("ruv_batch_column" %in% chosen("groups_all_features"))
    expect_false("ruv_batch_column" %in% chosen("none"))
    expect_error(assertOmicsLegacyRuvParameters(list(ruv_batch_column = "batch")), class = "workflow_execution_invalid")
    expect_error(omicsRuvDesignOperation(lipidomicsDeclarationBinding, batch = FALSE)$kernel(NULL, list(ruv_design = "batch_in_model", ruv_batch_column = "batch"), NULL),
        class = "workflow_execution_invalid")
})

test_that("T6 the batch parameter reaches the step's request, and the DA method names the batch variants", {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    choice <- list(ruv_design = "batch_in_model", legacy = FALSE, ruv_k_rule = NULL, ruv_k = NULL, ruv_k_seed = NULL, ruv_control_ids = NULL,
        ruv_batch_column = "batch")
    settings <- omicNormApplyRuvDesign(list(ruv_mode = "skip", ruv_parameters = list()), choice, "group")
    expect_identical(settings$ruv_parameters$ruv_batch_column, "batch")
    step <- omicsRuvStep(lipidomicsDeclarationBinding, settings$ruv_parameters)
    expect_identical(step$parameters$ruv_batch_column, "batch")
    other <- omicNormApplyRuvDesign(list(ruv_mode = "skip", ruv_parameters = list()), utils::modifyList(choice, list(ruv_design = "none", ruv_batch_column = NULL)), "group")
    expect_null(other$ruv_parameters$ruv_batch_column)
    expect_false("ruv_batch_column" %in% names(omicsRuvStep(lipidomicsDeclarationBinding, other$ruv_parameters)$parameters))
    expect_identical(workflowRuvDaMethodOfArgs(list(ruvFactorsDeclaration = list(k = list(pos = 1L), ruv_batch_column = "batch"))), "limma_ruv_factors_batch_exact_se")
    expect_identical(workflowRuvDaMethodOfArgs(list(ruvFactorsDeclaration = list(k = list(pos = 0L), ruv_batch_column = "batch"))), "limma_ruv_batch")
    expect_identical(workflowRuvDaMethodOfArgs(list(ruvFactorsDeclaration = list(k = list(pos = 1L)))), "limma_ruv_factors_exact_se")
    expect_identical(ruvDesignDaMethods("limma_ruv_batch")[["se"]], "contrasts_fit")
    expect_identical(ruvDesignDaMethods("limma_ruv_factors_batch_exact_se")[["se"]], "exact_per_comparison")
})
