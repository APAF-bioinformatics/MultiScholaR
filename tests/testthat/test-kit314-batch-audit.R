# KIT-314 audit repairs (AUDIT-KIT-314-impl-20261205): F3 a batch coded as numbers (plates 1, 2, 3) is a factor in every model the batch options
# build, F4 the record field `ruv_batch_levels`, F5 the three T6 tests the audit named (classic batch alone against a hand fit, a 0.9.1 record read
# back from stored JSON with its summary text, a batch step replayed), F10 the combined option's technical-replicate rule follows its parent,
# F11 an estimated k above the batch limit refuses.

test_that("load smoke: the package loads with the audit repairs in place", {
    for (name in c("ruvBatchFactorDesign", "ruvBatchLevelsText", "omicBatchDeclaration", "runOmicsRuvFactors", "trxDaFit", "runProtRuvModelContrasts")) {
        expect_true(is.function(get(name)), info = name)
    }
})

# Twelve samples, two groups of six, three batches crossing the groups (two of each group in every batch); `coded` gives the batch as numbers,
# as text, or as text with trailing blanks.
kit314nDesign <- function(coded = c("numeric", "text", "blank")) {
    coded <- match.arg(coded)
    batch <- rep(1:3, length.out = 12L)
    design <- data.frame(Run = sprintf("run_%03d", 1:12), group = rep(c("control", "treated"), each = 6L), replicates = 1:12,
        tech_rep_group = paste0("u", 1:12), stringsAsFactors = FALSE)
    design$batch <- switch(coded, numeric = batch, text = paste0("b", batch), blank = paste0("b", batch, " "))
    rownames(design) <- design$Run
    design
}
kit314nMatrix <- function(features = 80L, seed = 20261206L) {
    set.seed(seed)
    design <- kit314nDesign("text")
    step <- c(0, 1.2, 2.5)[rep(1:3, length.out = 12L)]
    x <- matrix(stats::rnorm(features, 22, 2), features, 12L) + outer(c(rep(1, 10), rep(0, features - 10L)), as.numeric(design$group == "treated")) +
        outer(stats::rnorm(features, sd = 0.7), step) + matrix(stats::rnorm(features * 12L, sd = 0.4), features)
    dimnames(x) <- list(sprintf("PG_%05d", seq_len(features)), design$Run)
    x
}
kit314nHand <- function(x, design) {
    frame <- data.frame(group = design$group, bf = factor(trimws(as.character(design$batch))))
    model <- stats::model.matrix(~ 0 + group + bf, frame)
    fit <- limma::contrasts.fit(limma::lmFit(x, model), limma::makeContrasts(contrasts = "grouptreated-groupcontrol", levels = colnames(model)))
    list(logFC = fit$coefficients[, 1L], rank = qr(model)$rank)
}
kit314nQuiet <- function(expr) suppressWarnings(suppressMessages(expr))

test_that("F3 the helper reads the batch as a factor of trimmed labels, and the levels text names them", {
    for (coded in c("numeric", "text", "blank")) {
        design <- kit314nDesign(coded)
        fixed <- ruvBatchFactorDesign(design, "batch")
        expect_true(is.factor(fixed$batch), info = coded)
        expect_identical(nlevels(fixed$batch), 3L, info = coded)
        expect_identical(qr(stats::model.matrix(~ 0 + group + batch, fixed))$rank, 4L, info = coded)
    }
    expect_identical(ruvBatchLevelsText(kit314nDesign("numeric")), "1;2;3")
    expect_identical(ruvBatchLevelsText(kit314nDesign("blank")), "b1;b2;b3")
    expect_identical(omicBatchDeclaration(kit314nDesign("numeric"), "group")$residual_df, 8L)
})

test_that("F3/F5 classic: the batch alone in the model fits the batch as levels (numeric = text = a hand fit), and its df is the declaration's", {
    x <- kit314nMatrix()
    contrast <- "grouptreated-groupcontrol"
    run <- function(design) {
        value <- kit314nQuiet(runProtRuvModelContrasts(x, contrast, design, "~ 0 + group + batch", treat_lfc_cutoff = NA, eBayes_trend = TRUE,
            eBayes_robust = TRUE, group_id = "group", exact = FALSE, batch_column = "batch"))
        list(table = value$results[[1L]], df = unique(value$fit.eb$df.residual))
    }
    numeric <- run(kit314nDesign("numeric"))
    text <- run(kit314nDesign("text"))
    blank <- run(kit314nDesign("blank"))
    hand <- kit314nHand(x, kit314nDesign("text"))
    expect_equal(numeric$table$logFC, text$table$logFC, tolerance = 1e-12)
    expect_equal(numeric$table$raw_pvalue, text$table$raw_pvalue, tolerance = 1e-12)
    expect_equal(blank$table$logFC, text$table$logFC, tolerance = 1e-12)
    expect_equal(unname(text$table$logFC[match(names(hand$logFC), rownames(text$table))]), unname(hand$logFC), tolerance = 1e-10)
    declaration <- omicBatchDeclaration(kit314nDesign("numeric"), "group")
    expect_identical(numeric$df, declaration$residual_df)
    expect_identical(declaration$residual_df, 12L - hand$rank)
    # the k limit counts the same model
    expect_identical(ruvFactorCountLimit(12L, 2L, 2L, 100L, batch_residual_df = declaration$residual_df)$k_max, 7L)
})

test_that("F3 limpa: the dpcDE model holds the batch as levels when the design stores it as numbers", {
    skip_if_not_installed("limpa")
    x <- kit314nMatrix()
    ids <- rownames(x)
    run <- function(design) {
        quant <- as.data.frame(c(list(Protein.Group = ids), as.data.frame(x)), check.names = FALSE, stringsAsFactors = FALSE)
        nobs <- matrix(2L, nrow(x), ncol(x), dimnames = dimnames(x))
        elist <- methods::new("EList", list(E = x, genes = data.frame(NPrec = rep(2L, length(ids)), PropObs = rep(1, length(ids)), row.names = ids),
            other = list(standard.error = matrix(0.2, nrow(x), ncol(x), dimnames = dimnames(x)), n.observations = nobs)))
        object <- methods::new("ProteinQuantitativeData", protein_quant_table = quant, protein_id_column = "Protein.Group",
            protein_id_table = data.frame(Protein.Group = ids, stringsAsFactors = FALSE), design_matrix = design, sample_id = "Run",
            group_id = "group", technical_replicate_id = "tech_rep_group",
            args = list(limpa_dpc_quant_results = list(quantified_elist = elist, standard_errors = elist$other$standard.error, n_observations = nobs),
                ruvCovariates = list(k = 0L, ruv_mode = "none", ruv_k_rule = NA_character_, ruv_batch_column = "batch")))
        testthat::local_mocked_bindings(dpcDE = function(y, design, plot = TRUE, ...) limma::lmFit(y$E, design), .package = "limpa")
        result <- NULL
        utils::capture.output(result <- kit314nQuiet(differentialAbundanceAnalysis(object,
            contrasts_tbl = data.frame(contrasts = "treated_vs_control=grouptreated-groupcontrol", stringsAsFactors = FALSE),
            formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE,
            args_row_id = "Protein.Group", qvalue_column = "fdr_qvalue", raw_pvalue_column = "raw_pvalue")))
        result$contrasts_results_table
    }
    numeric <- run(kit314nDesign("numeric"))
    text <- run(kit314nDesign("text"))
    hand <- kit314nHand(x, kit314nDesign("text"))
    expect_equal(numeric$logFC, text$logFC, tolerance = 1e-12)
    expect_equal(unname(text$logFC[match(names(hand$logFC), text$Protein.Group)]), unname(hand$logFC), tolerance = 1e-10)
})

test_that("F3 transcriptomics: the edgeR model holds the batch as levels when the design stores it as numbers", {
    skip_if_not_installed("edgeR")
    set.seed(20261207L)
    counts <- matrix(stats::rnbinom(100L * 12L, mu = 200, size = 20), 100L, 12L, dimnames = list(sprintf("G%04d", 1:100), sprintf("run_%03d", 1:12)))
    fit <- function(coded) {
        design <- kit314nDesign(coded)
        design$group <- factor(design$group, levels = c("control", "treated"))
        kit314nQuiet(trxDaFit(counts, data.frame(design, row.names = design$Run), "~ 0 + group + batch"))
    }
    numeric <- fit("numeric")
    text <- fit("text")
    expect_identical(ncol(numeric$design), 4L)
    expect_identical(colnames(numeric$design), colnames(text$design))
    expect_equal(unname(numeric$coefficients), unname(text$coefficients), tolerance = 1e-10)
    expect_identical(ncol(numeric$design), 12L - omicBatchDeclaration(kit314nDesign("numeric"), "group")$residual_df)
})

kit314nOmicsObject <- function(omic, design) {
    x <- kit314nMatrix()
    mats <- lapply(c(pos = "pos", neg = "neg"), function(assay) {
        m <- x
        rownames(m) <- sub("PG_", paste0(assay, "_f"), rownames(m))
        m
    })
    table <- function(m) {
        t <- tibble::as_tibble(as.data.frame(m, check.names = FALSE))
        t <- tibble::add_column(t, database_identifier = rownames(m), .before = 1L)
        tibble::add_column(t, name = rownames(m), .after = 1L)
    }
    if (identical(omic, "lipid")) {
        methods::new("LipidomicsAssayData", lipid_data = lapply(mats, table), lipid_id_column = "database_identifier", annotation_id_column = "name",
            design_matrix = design, sample_id = "Run", group_id = "group", args = list())
    } else {
        methods::new("MetaboliteAssayData", metabolite_data = lapply(mats, table), metabolite_id_column = "database_identifier",
            annotation_id_column = "name", design_matrix = design, sample_id = "Run", group_id = "group", args = list())
    }
}

test_that("F3 lipid and metab: the DA model holds the batch as levels (numeric = text), and the k limit counts that model", {
    skip_if_not_installed("ruv")
    contrasts <- data.frame(contrasts = "grouptreated-groupcontrol", friendly_names = "treated vs control", stringsAsFactors = FALSE)
    for (omic in c("lipid", "metab")) {
        run <- function(coded, k) {
            object <- kit314nOmicsObject(omic, kit314nDesign(coded))
            factors <- kit314nQuiet(runOmicsRuvFactors(object, "groups_all_features", k, "user", ruv_batch_column = "batch"))$factors
            da <- if (identical(omic, "lipid")) kit314nQuiet(runLipidsDA(object, contrasts, "~ 0 + group", 0.05, 0, TRUE, TRUE, ruv_factors = factors))$da_lipids_long else
                kit314nQuiet(runMetabolitesDA(object, contrasts, "~ 0 + group", 0.05, 0, TRUE, TRUE, ruv_factors = factors))$da_metabolites_long
            da$logFC[da$assay == "pos"]
        }
        numeric <- run("numeric", 1L)
        text <- run("text", 1L)
        expect_equal(numeric, text, tolerance = 1e-10, info = omic)
        # n - rank([groups, batch]) - 1 = 12 - 4 - 1 = 7: k = 8 is refused in either coding
        for (coded in c("numeric", "text")) {
            expect_error(kit314nQuiet(runOmicsRuvFactors(kit314nOmicsObject(omic, kit314nDesign(coded)), "groups_all_features", 8L, "user",
                ruv_batch_column = "batch")), class = "ruv_k_above_limit", info = paste(omic, coded))
            expect_identical(kit314nQuiet(runOmicsRuvFactors(kit314nOmicsObject(omic, kit314nDesign(coded)), "groups_all_features", 7L, "user",
                ruv_batch_column = "batch"))$factors$pos$status, "ok", info = paste(omic, coded))
        }
    }
})

test_that("F11 lipid and metab: an estimated k above the batch limit refuses the step, and the same k is not refused without the batch", {
    skip_if_not_installed("ruv")
    testthat::local_mocked_bindings(resolveRuvFactorCount = function(...) list(k = 9L, k_estimate = 9L, estimate = NULL, status = "ok"))
    for (omic in c("lipid", "metab")) {
        object <- kit314nOmicsObject(omic, kit314nDesign("text"))
        expect_error(kit314nQuiet(runOmicsRuvFactors(object, "groups_all_features", ruv_k_rule = "num_sv_be", ruv_batch_column = "batch")),
            class = "ruv_k_above_limit", info = omic)
        plain <- kit314nQuiet(runOmicsRuvFactors(object, "groups_all_features", ruv_k_rule = "num_sv_be"))
        expect_identical(plain$factors$pos$status, "ok", info = omic)
    }
})

test_that("F4/F5 the record field ruv_batch_levels: 0.9.1 and pre-levels records read it as NA from stored JSON, a batch record keeps it, and the summary text is as the record says", {
    expect_true("ruv_batch_levels" %in% RUV_DESIGN_RECORD_FIELDS)
    expect_identical(RUV_DESIGN_RECORD_FIELDS_091, setdiff(RUV_DESIGN_RECORD_FIELDS, c("ruv_batch_column", "ruv_batch_levels")))
    old <- ruvDesignRecordFields(ruv_design = "groups_all_features", ruv_k = 2L, ruv_k_rule = "user", ruv_replicate_structure = "group",
        ruv_grouping_variable = "group", ruv_control_rule = "all_features", ruv_da_method = "ruv_factors_exact_se_trend_robust")
    stored_old <- jsonlite::fromJSON(jsonlite::toJSON(as.list(old)[RUV_DESIGN_RECORD_FIELDS_091], auto_unbox = TRUE, na = "null"), simplifyVector = FALSE)
    stored_old <- lapply(stored_old, function(value) if (is.null(value)) NA else value)
    read <- ruvDesignRecordOutcomes(stored_old)
    expect_identical(names(read), RUV_DESIGN_RECORD_FIELDS)
    expect_true(is.na(read$ruv_batch_column))
    expect_true(is.na(read$ruv_batch_levels))
    batch <- ruvDesignRecordFields(ruv_design = "groups_all_features_batch", ruv_k = 1L, ruv_k_rule = "user", ruv_replicate_structure = "group",
        ruv_grouping_variable = "group", ruv_control_rule = "all_features", ruv_batch_column = "batch", ruv_batch_levels = "1;2;3",
        ruv_da_method = "ruv_factors_batch_exact_se_trend_robust")
    stored_batch <- jsonlite::fromJSON(jsonlite::toJSON(as.list(batch), auto_unbox = TRUE, na = "null"), simplifyVector = FALSE)
    stored_batch <- lapply(stored_batch, function(value) if (is.null(value)) NA else value)
    expect_identical(ruvDesignRecordOutcomes(stored_batch)$ruv_batch_levels, "1;2;3")
    expect_identical(ruvDesignRecordOutcomes(stored_batch)$ruv_batch_column, "batch")
    summary_of <- function(outcomes, design) workflowRuvDesignSummary(list(omic_type = "proteomics",
        steps = list(list(operation = "normalization-ruv", outcomes = c(outcomes, list(k = outcomes$ruv_k, ruv_applied = TRUE))))))
    old_summary <- summary_of(read, "groups_all_features")
    expect_false(is.null(old_summary))
    expect_true(any(grepl("all features as controls", old_summary$rows$value, fixed = TRUE)))
    batch_summary <- summary_of(ruvDesignRecordOutcomes(stored_batch), "groups_all_features_batch")
    expect_true(any(grepl("the batch", batch_summary$rows$value, fixed = TRUE)))
})

test_that("F5 a batch step is replayed: the recorded parameters, given back as a request, select the same variant and name the same parameters", {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    choice <- list(ruv_design = "groups_all_features_batch", legacy = FALSE, ruv_k_rule = "user", ruv_k = 1L, ruv_k_seed = 1L, ruv_control_ids = NULL,
        ruv_batch_column = "batch")
    settings <- omicNormApplyRuvDesign(list(ruv_mode = "skip", ruv_parameters = list()), choice, "group")
    step <- omicsRuvStep(lipidomicsDeclarationBinding, settings$ruv_parameters)
    expect_identical(step$parameters$ruv_batch_column, "batch")
    entry <- workflowOperationEntry("lipid_ruv")
    first <- workflowRequestOperation(NULL, entry, NULL, step$parameters)$declaration$parameters
    second <- workflowRequestOperation(NULL, entry, NULL, step$parameters[names(step$parameters) %in% first])$declaration$parameters
    expect_identical(first, second)
    expect_true("ruv_batch_column" %in% first)
    classic <- workflowOperationEntry("normalization-ruv")
    base <- list(norm_method = "cyclicloess", ruv_mode = "skip", grouping = "group", ruv_k_rule = "user", ruv_k_seed = 1L, ruv_design = "batch_in_model")
    recorded <- workflowRequestOperation(NULL, classic, NULL, base)$declaration$parameters
    expect_identical(workflowRequestOperation(NULL, classic, NULL, c(base, list(ruv_batch_column = "batch")))$declaration$parameters, recorded)
})

test_that("F10 the combined batch option closes on a design with technical replicates where its parent does, in limpa and lipid/metab", {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    declaration <- omicBatchDeclaration(kit314nDesign("text"), "group")
    for (table in list(omicGuiRuvTableDiaLimpa(), omicGuiRuvTableFeature("lipids"), omicGuiRuvTableFeature("metabolites"))) {
        marked <- omicNormRuvMarkTable(table, technical = TRUE, batch = declaration)
        reason <- function(id) Find(function(option) identical(option$id, id), marked$options)$unavailable_now
        expect_false(is.null(reason("groups_all_features")))
        expect_identical(reason("groups_all_features_batch"), reason("groups_all_features"))
        open <- omicNormRuvMarkTable(table, technical = FALSE, batch = declaration)
        expect_null(Find(function(option) identical(option$id, "groups_all_features_batch"), open$options)$unavailable_now)
    }
})

# KIT-316 defect: a declared batch column with fewer than two levels is "not applicable: one batch level", never an error.
test_that("a one-level batch is refused by the package in plain words and is not applicable in the harness", {
    one_level <- data.frame(Run = sprintf("run_%03d", 1:12), group = rep(c("A", "B"), each = 6L), batch = "b1", stringsAsFactors = FALSE)
    rownames(one_level) <- one_level$Run
    refusal <- tryCatch(assertProtRuvBatchEstimable(one_level, "group"), prot_ruv_batch_not_estimable = function(e) e)
    expect_s3_class(refusal, "prot_ruv_batch_not_estimable")
    expect_match(conditionMessage(refusal), "at least two different ones")

    common <- NULL
    for (candidate in c("docs/qa/workflow-execution/kit/kit-314/sim/k314_common.R",
        file.path("..", "..", "docs/qa/workflow-execution/kit/kit-314/sim/k314_common.R"),
        file.path("..", "..", "..", "docs/qa/workflow-execution/kit/kit-314/sim/k314_common.R"))) {
        if (file.exists(candidate)) { common <- candidate; break }
    }
    skip_if(is.null(common), "the harness file is not in this checkout")
    env <- new.env(parent = globalenv())
    sys.source(common, envir = env)
    setup <- env$k314Setup("BM", data.frame(Run = one_level$Run, group = one_level$group, stringsAsFactors = FALSE), rep("b1", 12L), 123L)
    expect_identical(setup$info$decl_class, "not_applicable_one_batch_level")
    expect_identical(setup$info$decl_levels, 1L)
    outcome <- tryCatch(env$k314GuardK(1L, setup), error = function(e) e)
    expect_s3_class(outcome, "k314_refusal")
    expect_match(conditionMessage(outcome), "not applicable: one batch level")
})
