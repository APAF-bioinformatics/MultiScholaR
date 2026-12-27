# KIT-320 (VAL-651 (3)): the batch alone in the model forms each comparison's standard error exactly per feature (decision M29's
# step, `ruvExactContrastsFit`), in classic proteomics, DIA with limpa and lipidomics/metabolomics. The RUV step that declares the
# batch writes `ruv_batch_se` into the state under the replay marker `ruv_batch_se`; a record made before replays under the earlier
# rule (contrasts.fit) and writes nothing. Synthetic data built here; no benchmark data.
#
# Oracle: `contrasts.fit` forms the estimate from each feature's own fit, which is exact; only `stdev.unscaled` (so SE, t, p) is
# approximate. Every by-value check therefore compares `stdev.unscaled` with the per-feature exact refit: `lmFit` on the
# `contrastAsCoef` design (the M29 oracle of test-prot-ruv-factors-in-model.R).

kit320Quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

# Twelve samples, two groups of six; three batches that cross the groups unevenly (the group and batch coefficients correlate).
kit320Design <- function() {
    data.frame(Run = sprintf("run_%02d", 1:12), group = rep(c("control", "treated"), each = 6L), replicates = 1:12,
        tech_rep_group = paste0("u", 1:12), batch = c("b1", "b1", "b2", "b2", "b3", "b3", "b1", "b2", "b2", "b3", "b3", "b3"),
        stringsAsFactors = FALSE)
}

# Samples left out of the first twelve features (one to three each), so that the observed design is unbalanced per feature.
kit320Missing <- list(1L, 3L, 5L, 8L, 10L, 12L, c(2L, 9L), c(4L, 11L), c(6L, 7L), c(1L, 12L), c(3L, 10L), c(5L, 8L, 9L))

kit320Matrix <- function(prefix = "PG", features = 40L, missing = TRUE, seed = 320L) {
    set.seed(seed)
    design <- kit320Design()
    x <- matrix(stats::rnorm(features, 22, 2), features, 12L) +
        outer(c(rep(1, 8L), rep(0, features - 8L)), as.numeric(design$group == "treated")) +
        outer(stats::rnorm(features, sd = 0.8), as.numeric(design$batch == "b3")) +
        matrix(stats::rnorm(features * 12L, 0, 0.4), features, 12L)
    dimnames(x) <- list(sprintf("%s_%03d", prefix, seq_len(features)), design$Run)
    if (missing) for (i in seq_along(kit320Missing)) x[i, kit320Missing[[i]]] <- NA_real_
    x
}

# The per-feature exact fit and contrasts.fit's approximation for the comparison, on the given model.
kit320Oracle <- function(x, design, formula, contrast, weights = NULL, id = "Run") {
    rownames(design) <- design[[id]]
    model <- stats::model.matrix(stats::as.formula(formula), design)
    contrast_matrix <- limma::makeContrasts(contrasts = contrast, levels = colnames(model))
    x <- x[, rownames(model), drop = FALSE]
    weights <- if (!is.null(weights)) weights[, rownames(model), drop = FALSE]
    list(exact = suppressWarnings(limma::lmFit(x, limma::contrastAsCoef(model, contrast_matrix)$design, weights = weights)),
        approximate = limma::contrasts.fit(suppressWarnings(limma::lmFit(x, model, weights = weights)), contrast_matrix))
}

kit320ClassicObject <- function(x, design = kit320Design()) {
    quant <- as.data.frame(c(list(Protein.Group = rownames(x)), as.data.frame(x)), check.names = FALSE, stringsAsFactors = FALSE)
    methods::new("ProteinQuantitativeData", protein_quant_table = quant, protein_id_column = "Protein.Group",
        protein_id_table = data.frame(Protein.Group = rownames(x), stringsAsFactors = FALSE), design_matrix = design,
        sample_id = "Run", group_id = "group", technical_replicate_id = "tech_rep_group",
        args = list(globalParameters = list(workflow_type = "LFQ")))
}

kit320ClassicDeclared <- function(x, earlier = FALSE) {
    declare <- function() declareProtRuvNoFactors(kit320ClassicObject(x), list(ruv_design = "batch_in_model", ruv_batch_column = "batch"))
    if (earlier) withr::with_options(list(MultiScholaR.ruv_batch_se = "contrasts_fit"), declare()) else declare()
}

kit320ProtDa <- function(object) {
    kit320Quiet(differentialAbundanceAnalysis(object,
        contrasts_tbl = data.frame(contrasts = "treated_vs_control=grouptreated-groupcontrol", stringsAsFactors = FALSE),
        formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE,
        args_row_id = "Protein.Group", qvalue_column = "fdr_qvalue", raw_pvalue_column = "raw_pvalue"))
}

kit320Contrast <- "grouptreated-groupcontrol"

test_that("T1 classic: the batch alone in the model gives each feature's exact standard error; logFC is as before", {
    x <- kit320Matrix()
    current <- kit320ProtDa(kit320ClassicDeclared(x))
    fit <- current$contrasts_results$fit.eb
    ids <- rownames(fit$stdev.unscaled)
    oracle <- kit320Oracle(x[ids, , drop = FALSE], kit320Design(), "~ 0 + group + batch", kit320Contrast)
    incomplete <- rowSums(is.na(x[ids, , drop = FALSE])) > 0
    expect_true(any(incomplete))
    # a fixture that stops discriminating fails loudly: contrasts.fit differs from the exact fit by at least 1 percent
    ratio <- oracle$approximate$stdev.unscaled[, 1L] / oracle$exact$stdev.unscaled[, 1L]
    expect_gte(max(abs(ratio[incomplete] - 1), na.rm = TRUE), 0.01)
    expect_equal(unname(fit$stdev.unscaled[, 1L]), unname(oracle$exact$stdev.unscaled[, 1L]), tolerance = 1e-10)
    # guard: the estimate is the same on both rules
    earlier <- kit320ProtDa(kit320ClassicDeclared(x, earlier = TRUE))
    expect_equal(unname(fit$coefficients[, 1L]), unname(earlier$contrasts_results$fit.eb$coefficients[ids, 1L]), tolerance = 1e-10)
})

test_that("T2 limpa: a batch-only state takes the exact step with real dpcDE weights (the M29 oracle), and dpcDE's sigma is invariant to the reparameterisation", {
    skip_if_not_installed("limpa")
    set.seed(3201L)
    design <- kit320Design()
    rownames(design) <- design$Run
    # real DPC-Quant output: 40 proteins of four precursors, values under a detection limit missing (MNAR), 12 samples
    proteins <- 40L
    protein <- rep(sprintf("PG_%03d", seq_len(proteins)), each = 4L)
    precursor <- matrix(stats::rnorm(proteins, 22, 2)[rep(seq_len(proteins), each = 4L)], length(protein), 12L) +
        outer(rep(c(rep(1, 8L), rep(0, proteins - 8L)), each = 4L), as.numeric(design$group == "treated")) +
        outer(rep(stats::rnorm(proteins, sd = 0.8), each = 4L), as.numeric(design$batch == "b3")) +
        matrix(stats::rnorm(length(protein) * 12L, 0, 0.5), length(protein), 12L)
    precursor[precursor < stats::quantile(precursor, 0.1)] <- NA_real_
    dimnames(precursor) <- list(paste(protein, rep(1:4, proteins), sep = "_"), design$Run)
    elist <- kit320Quiet(limpa::dpcQuant(precursor, protein))
    expect_false(anyNA(elist$E))
    x <- elist$E
    se <- elist$other$standard.error
    nobs <- elist$other$n.observations %||% matrix(2L, nrow(x), ncol(x), dimnames = dimnames(x))
    object <- function(covariates) {
        methods::new("ProteinQuantitativeData", protein_quant_table = as.data.frame(c(list(Protein.Group = rownames(x)), as.data.frame(x)),
            check.names = FALSE, stringsAsFactors = FALSE), protein_id_column = "Protein.Group",
            protein_id_table = data.frame(Protein.Group = rownames(x), stringsAsFactors = FALSE), design_matrix = design,
            sample_id = "Run", group_id = "group", technical_replicate_id = "tech_rep_group",
            args = list(limpa_dpc_quant_results = list(quantified_elist = elist, standard_errors = se, n_observations = nobs),
                ruvCovariates = covariates))
    }
    run <- function(object) kit320Quiet(differentialAbundanceAnalysis(object,
        contrasts_tbl = data.frame(contrasts = "treated_vs_control=grouptreated-groupcontrol", stringsAsFactors = FALSE),
        formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE,
        args_row_id = "Protein.Group", qvalue_column = "fdr_qvalue", raw_pvalue_column = "raw_pvalue"))
    base_state <- list(k = 0L, ruv_mode = "none", ruv_k_rule = NA_character_, ruv_batch_column = "batch")
    current <- run(object(c(base_state, list(ruv_batch_se = "exact_per_comparison"))))
    earlier <- run(object(base_state))
    # the oracle: the real dpcDE on the model and on the comparison's reparameterised design
    model <- stats::model.matrix(~ 0 + group + batch, design)
    contrast <- limma::makeContrasts(contrasts = kit320Contrast, levels = colnames(model))
    reparameterised <- limma::contrastAsCoef(model, contrast)$design
    fit_model <- kit320Quiet(limpa::dpcDE(elist, model, plot = FALSE))
    fit_exact <- kit320Quiet(limpa::dpcDE(elist, reparameterised, plot = FALSE))
    approximate <- limma::contrasts.fit(fit_model, contrast)
    # dpcDE's weights, trend and correlation do not depend on the parameterisation: sigma is the same
    expect_equal(unname(fit_model$sigma), unname(fit_exact$sigma), tolerance = 1e-8)
    fit <- current$contrasts_results$fit.eb
    ids <- rownames(fit$stdev.unscaled)
    ratio <- approximate$stdev.unscaled[ids, 1L] / fit_exact$stdev.unscaled[ids, 1L]
    expect_gte(max(abs(ratio - 1)), 0.01)
    expect_equal(unname(fit$stdev.unscaled[, 1L]), unname(fit_exact$stdev.unscaled[ids, 1L]), tolerance = 1e-10)
    # G1 (b): the estimate is the same, the standard error is not (every limpa protein carries weights)
    expect_equal(unname(fit$coefficients[, 1L]), unname(earlier$contrasts_results$fit.eb$coefficients[ids, 1L]), tolerance = 1e-10)
    expect_gt(max(abs(fit$stdev.unscaled[, 1L] / earlier$contrasts_results$fit.eb$stdev.unscaled[ids, 1L] - 1)), 1e-4)
})

kit320OmicsObject <- function(omic, x_by_assay, design) {
    tables <- lapply(x_by_assay, function(m) {
        table <- tibble::as_tibble(as.data.frame(m, check.names = FALSE))
        table <- tibble::add_column(table, database_identifier = rownames(m), .before = 1L)
        tibble::add_column(table, name = rownames(m), .after = 1L)
    })
    if (identical(omic, "lipid")) {
        methods::new("LipidomicsAssayData", lipid_data = tables, lipid_id_column = "database_identifier", annotation_id_column = "name",
            design_matrix = design, sample_id = "Sample_ID", group_id = "group", args = list())
    } else {
        methods::new("MetaboliteAssayData", metabolite_data = tables, metabolite_id_column = "database_identifier",
            annotation_id_column = "name", design_matrix = design, sample_id = "Sample_ID", group_id = "group", args = list())
    }
}

kit320OmicsDesign <- function() {
    design <- kit320Design()
    data.frame(Sample_ID = design$Run, group = rep(c("A", "B"), each = 6L), batch = design$batch, stringsAsFactors = FALSE)
}

kit320OmicsDa <- function(omic, object, factors) {
    run <- if (identical(omic, "lipid")) runLipidsDA else runMetabolitesDA
    kit320Quiet(run(object, data.frame(contrasts = "groupB-groupA", friendly_names = "B vs A", stringsAsFactors = FALSE), "~ 0 + group", 0.05, 0,
        TRUE, TRUE, ruv_factors = factors))
}

kit320Entry <- function(assay, field = TRUE, W = NULL) {
    c(list(assay = assay, status = if (is.null(W)) "none" else "ok", W = W, k = if (is.null(W)) 0L else ncol(W), not_tested = character(),
        ruv_batch_column = "batch"), if (field) list(ruv_batch_se = "exact_per_comparison"))
}

for (omic in c("lipid", "metab")) {
    test_that(paste("T3", omic, "an assay without W whose entry declares the batch takes the exact step; a mixed state tests each assay by its own entry"), {
        skip_if_not_installed("ruv")
        design <- kit320OmicsDesign()
        x_by_assay <- list(pos = kit320Matrix("pos", 40L, seed = 3202L), neg = kit320Matrix("neg", 40L, seed = 3203L))
        colnames(x_by_assay$pos) <- colnames(x_by_assay$neg) <- design$Sample_ID
        object <- kit320OmicsObject(omic, x_by_assay, design)
        check <- function(da, assay, formula, design_used) {
            fit <- da$contrasts_results[[assay]]$fit.eb
            ids <- rownames(fit$stdev.unscaled)
            oracle <- kit320Oracle(x_by_assay[[assay]][ids, , drop = FALSE], design_used, formula, "groupB-groupA", id = "Sample_ID")
            expect_equal(unname(fit$stdev.unscaled[, 1L]), unname(oracle$exact$stdev.unscaled[, 1L]), tolerance = 1e-10, label = assay)
            incomplete <- rowSums(is.na(x_by_assay[[assay]][ids, , drop = FALSE])) > 0
            ratio <- oracle$approximate$stdev.unscaled[, 1L] / oracle$exact$stdev.unscaled[, 1L]
            expect_gte(max(abs(ratio[incomplete] - 1), na.rm = TRUE), 0.01)
        }
        # every assay without W, the state's entries carry the field (the in-process route is given the state's records)
        da <- kit320OmicsDa(omic, object, list(pos = kit320Entry("pos"), neg = kit320Entry("neg")))
        for (assay in c("pos", "neg")) check(da, assay, "~ 0 + group + batch", design)
        # a mixed state: pos holds W (as M29), neg holds none and declares the batch
        w <- matrix(stats::rnorm(12L), 12L, 1L, dimnames = list(design$Sample_ID, "W1"))
        mixed <- kit320OmicsDa(omic, object, list(pos = kit320Entry("pos", field = FALSE, W = w), neg = kit320Entry("neg")))
        with_w <- design
        with_w$W1 <- w[, 1L]
        check(mixed, "pos", "~ 0 + group + W1 + batch", with_w)
        check(mixed, "neg", "~ 0 + group + batch", design)
        # entries without the field keep contrasts.fit (the earlier rule; the frozen simulators' route)
        earlier <- kit320OmicsDa(omic, object, list(pos = kit320Entry("pos", field = FALSE), neg = kit320Entry("neg", field = FALSE)))
        fit_earlier <- earlier$contrasts_results$neg$fit.eb
        oracle <- kit320Oracle(x_by_assay$neg[rownames(fit_earlier$stdev.unscaled), , drop = FALSE], design, "~ 0 + group + batch", "groupB-groupA",
            id = "Sample_ID")
        expect_equal(unname(fit_earlier$stdev.unscaled[, 1L]), unname(oracle$approximate$stdev.unscaled[, 1L]), tolerance = 1e-10)
        # G1 (a): complete features, the two rules agree within 1e-10
        complete <- rowSums(is.na(x_by_assay$neg[rownames(fit_earlier$stdev.unscaled), , drop = FALSE])) == 0
        expect_equal(unname(da$contrasts_results$neg$fit.eb$stdev.unscaled[complete, 1L]), unname(fit_earlier$stdev.unscaled[complete, 1L]), tolerance = 1e-10)
    })
}

# A long table in a canonical order (the KIT-201 pattern): columns by name, rows by every character column, no row names.
kit320Canon <- function(table) {
    table <- as.data.frame(table)
    table <- table[, sort(names(table)), drop = FALSE]
    keys <- names(table)[vapply(table, is.character, logical(1))]
    if (length(keys)) table <- table[do.call(order, unname(as.list(table[keys]))), , drop = FALSE]
    rownames(table) <- NULL
    table
}

# The DA's long tables of the head's accepted manifest, by contrast and assay.
kit320DaTables <- function(manager, long_table) withDIAStateScope(manager, function() {
    context <- manager$.context
    manifest <- resolveWorkflowStateValue(context, context$snapshot$da_results)
    out <- list()
    for (contrast in names(manifest$results)) {
        entry <- manifest$results[[contrast]]
        for (assay in names(entry$assays))
            out[[paste(contrast, assay)]] <- kit320Canon(materializeWorkflowTable(context, entry$assays[[assay]]$tables[[long_table]]))
    }
    out
})

# The in-file surrogate of the replay (the record made at the earlier rule; the base-built record is the runner request's half).
kit320Replay <- function(owner, source_dir, preconditions, paths = list(), env = parent.frame(), long_table = NULL) {
    json <- file.path(withr::local_tempdir(.local_envir = env), "analysis_record.json")
    writeWorkflowAnalysisRecord(owner, json)
    record <- jsonlite::read_json(json, simplifyVector = FALSE)
    harness <- new.env(parent = globalenv())
    sys.source(file.path(testthat::test_path("..", ".."), "tools", "profiling", "workflow_kit.R"), harness)
    api <- function(name) get(name, asNamespace("MultiScholaR"))
    copy <- withr::local_tempdir(.local_envir = env)
    stopifnot(system2("cp", c("-a", file.path(source_dir, "."), copy)) == 0L)
    store_root <- dirname(dirname(list.files(source_dir, "^store[.]json$", recursive = TRUE, all.files = TRUE, full.names = TRUE)[[1L]]))
    copy_root <- file.path(copy, substring(store_root, nchar(source_dir) + 2L))
    prepared <- harness$kitPrepareReplayProject(copy_root, preconditions, api)
    files <- list.files(source_dir, recursive = TRUE, full.names = TRUE)
    inputs <- Filter(function(input) is.character(input$basename) && any(basename(files) == input$basename), record$inputs)
    inputs <- stats::setNames(vapply(inputs, function(input) files[basename(files) == input$basename][[1L]], ""),
        vapply(inputs, function(input) input$role, ""))
    replay <- kit320Quiet(harness$kitReplayJourney(record, prepared, store_root, inputs, paths, withr::local_tempdir(.local_envir = env), api))
    # With `long_table`: the origin's DA tables and the replayed ones, read from the reopened prepared project.
    da <- NULL
    if (!is.null(long_table)) {
        identity <- readSavedStoreIdentity(file.path(prepared, ".workflow-entities", "store.json"))
        reopened <- newDIAStateAdapter(newWorkflowEntityStore(prepared, identity$project_id, identity$workflow_id), reopen = TRUE)
        on.exit(closeDIAStateAdapter(reopened), add = TRUE)
        da <- list(origin = kit320DaTables(owner, long_table), replayed = kit320DaTables(reopened, long_table))
    }
    list(record = record, replay = replay, da = da)
}

# A lipid or metabolite session owner on the batch fixture (two assays, features with missing values), the state before RUV.
kit320OwnerFixture <- function(omic, env = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = env)
    design <- kit320OmicsDesign()
    x_by_assay <- list(pos = kit320Matrix("pos", 40L, seed = 3202L), neg = kit320Matrix("neg", 40L, seed = 3203L))
    object <- kit320OmicsObject(if (identical(omic, "lipidomics")) "lipid" else "metab", x_by_assay, design)
    fixture <- if (identical(omic, "lipidomics")) lipidDeclarationsOwner(root, object = object) else metabDeclarationsOwner(root, object = object)
    withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
    fixture$object <- object
    fixture$contrasts <- data.frame(contrasts = "groupB-groupA", friendly_names = "B vs A", full_format = "B_vs_A=groupB-groupA",
        stringsAsFactors = FALSE)
    fixture
}

kit320BatchParameters <- list(ruv_design = "batch_in_model", ruv_grouping_variable = "group", ruv_k = NULL, ruv_k_rule = NULL, ruv_k_seed = NULL,
    ruv_batch_column = "batch")

# `expr` under the earlier rule (the option) or the current one.
kit320Under <- function(earlier, expr) if (earlier) withr::with_options(list(MultiScholaR.ruv_batch_se = "contrasts_fit"), expr) else expr

kit320DaSettings <- list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0)

# The RUV state's args as the DA kernel sees them: `ruv_factors` and `ruv_uncorrected_assays` are owned args entries
# (`args_as_owned`); the metadata record holds only their saved references.
kit320StateArgs <- function(fixture, binding) {
    reference <- fixture$owner$.context$snapshot$states[[paste0(binding$prefix, "_ruv_corrected")]]
    readWorkflowOmicsState(binding, fixture$owner, reference)@args
}

for (omic in c("lipidomics", "metabolomics")) {
    test_that(paste("I-01", omic, "the shipped declared route: RUV step, then DA, by value against the kernel under both rules"), {
        skip_if_not_installed("ruv")
        env <- environment()
        binding <- omicsDeclarationBindings()[[omic]]
        prefix <- binding$prefix
        long <- if (identical(omic, "lipidomics")) "da_lipids_long" else "da_metabolites_long"
        id <- if (identical(omic, "lipidomics")) "lipid_id" else "metabolite_id"
        key <- function(t) {
            t <- as.data.frame(t)[order(t$assay, t[[id]]), c("assay", id, "logFC", "P.Value", "fdr_qvalue")]
            rownames(t) <- NULL
            t
        }
        journey <- function(earlier) {
            fixture <- kit320OwnerFixture(omic, env)
            ruv <- kit320Quiet(kit320Under(earlier, runWorkflowOmicsReferenceRuv(binding, fixture$owner, kit320BatchParameters, list())))
            process <- kit320Quiet(runWorkflowOmicsReferenceDaAnalysis(binding, fixture$owner, ruv$reference, kit320DaSettings, fixture$contrasts))
            args <- kit320StateArgs(fixture, binding)
            kernel <- kit320Quiet(if (identical(omic, "lipidomics")) runLipidsDA(fixture$object, fixture$contrasts, "~ 0 + group", 0.05, 0,
                TRUE, TRUE, ruv_factors = args$ruv_factors) else runMetabolitesDA(fixture$object, fixture$contrasts, "~ 0 + group", 0.05, 0,
                TRUE, TRUE, ruv_factors = args$ruv_factors))
            list(process = process, args = args, kernel = kernel)
        }
        earlier <- journey(TRUE)
        current <- journey(FALSE)
        # (a) the method code; (b) the field on every assay entry of the hydrated state, none under the earlier rule (names, not `$`)
        expect_identical(workflowRuvDaMethodOfArgs(earlier$args), "limma_ruv_batch")
        expect_identical(workflowRuvDaMethodOfArgs(current$args), "limma_ruv_batch_exact_se")
        if (!is.null(current$process$model)) expect_identical(current$process$model$ruv_da_method, "limma_ruv_batch_exact_se")
        for (assay in names(current$args$ruv_factors)) {
            expect_false("ruv_batch_se" %in% names(earlier$args$ruv_factors[[assay]]), info = assay)
            expect_identical(current$args$ruv_factors[[assay]][["ruv_batch_se"]], "exact_per_comparison", info = assay)
        }
        expect_false("ruv_batch_se" %in% names(earlier$args$ruvFactorsDeclaration))
        # (c) the process route equals the kernel the in-process tests prove exact, under both rules
        for (state in list(earlier, current)) {
            expect_equal(key(state$process$results[[long]]), key(state$kernel[[long]]), tolerance = 1e-12)
        }
        # (d) the features with missing values change (exact against contrasts.fit); complete features agree
        a <- key(earlier$process$results[[long]])
        b <- key(current$process$results[[long]])
        incomplete <- a[[id]] %in% c(sprintf("pos_%03d", 1:12), sprintf("neg_%03d", 1:12))
        expect_true(any(incomplete))
        expect_gt(max(abs(b$P.Value[incomplete] / a$P.Value[incomplete] - 1), na.rm = TRUE), 1e-3)
        expect_equal(a$P.Value[!incomplete], b$P.Value[!incomplete], tolerance = 1e-10)
    })
}

for (omic in c("lipidomics", "metabolomics")) {
    test_that(paste("T4", omic, "a record made at the earlier rule (RUV and DA) replays bit-identical under the marker and writes no field; a new run records the row and the field"), {
        skip_if_not_installed("ruv")
        env <- environment()
        binding <- omicsDeclarationBindings()[[omic]]
        row_of <- function(record) {
            step <- Filter(function(step) identical(step$operation, paste0(binding$prefix, "_ruv")), record$steps)[[1L]]
            Filter(function(p) identical(p$name, "ruv_batch_se"), step$parameters)
        }
        made <- function(earlier) {
            fixture <- kit320OwnerFixture(omic, env)
            ruv <- kit320Quiet(kit320Under(earlier, runWorkflowOmicsReferenceRuv(binding, fixture$owner, kit320BatchParameters,
                fixture$workflow$config_list)))
            kit320Quiet(runWorkflowOmicsReferenceDaAnalysis(binding, fixture$owner, ruv$reference, kit320DaSettings, fixture$contrasts))
            fixture
        }
        # (1) made at the earlier rule, with its DA; (2) no row, no field (names, so that a NULL element would show)
        earlier <- made(TRUE)
        args <- kit320StateArgs(earlier, binding)
        expect_false("ruv_batch_se" %in% names(args$ruvFactorsDeclaration))
        for (assay in names(args$ruv_factors)) expect_false("ruv_batch_se" %in% names(args$ruv_factors[[assay]]), info = assay)
        history <- unlist(earlier$owner$.context$snapshot$state_history)
        expect_gt(length(history), 2L)
        # (3) replayed with no option set: the record's missing row sets the earlier token; (4) the replayed states, the DA's included,
        # are the made ones, so the replayed RUV state carries no field
        saved <- kit320Replay(earlier$owner, earlier$source_dir, history[1:2], earlier$paths, long_table = binding$long_table)
        expect_length(row_of(saved$record), 0L)
        expect_identical(saved$replay$states, history)
        expect_identical(as.character(saved$replay$mismatches), character())
        # (4b) the DA result tables of the replayed record are the made ones (the state fingerprints do not cover the DA)
        expect_gt(length(saved$da$origin), 0L)
        expect_identical(names(saved$da$replayed), names(saved$da$origin))
        expect_identical(saved$da$replayed, saved$da$origin)
        # (5) the same project made at the current rule records the row and the field
        current <- made(FALSE)
        expect_identical(kit320StateArgs(current, binding)$ruvFactorsDeclaration[["ruv_batch_se"]], "exact_per_comparison")
        written <- kit320Replay(current$owner, current$source_dir, unlist(current$owner$.context$snapshot$state_history)[1:2], current$paths,
            long_table = binding$long_table)
        expect_length(row_of(written$record), 1L)
        expect_identical(as.character(written$replay$mismatches), character())
        expect_identical(written$da$replayed, written$da$origin)
    })
}

test_that("T4 classic: a batch_in_model record made at the earlier rule replays to the same states and writes no field; a new run records the row", {
    skip_if_not_installed("sva")
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    env <- environment()
    made <- function(earlier) {
        object <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small"))
        # a batch that crosses the groups: within every group the samples alternate between the two batches
        object@design_matrix$batch <- stats::ave(seq_len(nrow(object@design_matrix)), object@design_matrix[[object@group_id]],
            FUN = function(i) rep(c("b1", "b2"), length.out = length(i)))
        parameters <- list(norm_method = "quantile", ruv_mode = "skip", auto_percentage_min = NULL, auto_percentage_max = NULL,
            separation_metric = NULL, k_penalty_weight = NULL, adaptive_k_penalty = NULL, ruv_percentage = NULL, ruv_k = NULL,
            grouping = "group", ruv_design = "batch_in_model", ruv_k_rule = "user", ruv_k_seed = NULL, ruv_batch_column = "batch")
        root <- withr::local_tempdir(.local_envir = env)
        manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "kit320-classic", "DIA"), WorkflowState$new(audit_enabled = FALSE))
        withr::defer(closeDIAStateAdapter(manager), envir = env)
        manager$.context$reference_states <- TRUE
        manager$setWorkflowType("DIA")
        setDIAStepProvenance(manager, "design_builder")
        manager$saveState("protein_replicate_filtered", object, list(), "fixture")
        kit320Quiet(kit320Under(earlier, withDIAStateScope(manager, function() {
            run <- computeDIAReferenceNormalization(manager, getDIAStateReference(manager), parameters)
            commit <- diaNormalizationCommit(manager, parameters, run)
            commitDIAReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
        })))
        list(manager = manager, root = root)
    }
    step_of <- function(record) Filter(function(step) identical(step$operation, "normalization-ruv"), record$steps)[[1L]]
    row_of <- function(step) Filter(function(p) identical(p$name, "ruv_batch_se"), step$parameters)
    earlier <- made(TRUE)
    saved <- kit320Replay(earlier$manager, earlier$root, c("initial", "protein_replicate_filtered"), list())
    expect_length(row_of(step_of(saved$record)), 0L)
    expect_identical(step_of(saved$record)$outcomes$ruv_da_method, "ruv_batch_trend_robust")
    expect_identical(saved$replay$states, unlist(earlier$manager$.context$snapshot$state_history))
    expect_identical(as.character(saved$replay$mismatches), character())
    current <- made(FALSE)
    written <- kit320Replay(current$manager, current$root, c("initial", "protein_replicate_filtered"), list())
    expect_length(row_of(step_of(written$record)), 1L)
    expect_identical(step_of(written$record)$outcomes$ruv_da_method, "ruv_batch_exact_se_trend_robust")
    expect_identical(as.character(written$replay$mismatches), character())
})

test_that("T5 the method codes, the marker and its helpers", {
    # classic and limpa: with the field the new code, without it the earlier code; factors keep their codes
    classic <- function(...) list(ruvCovariates = list(ruv_design = "batch_in_model", ruv_batch_column = "batch", k = 0L, ruv_mode = "none", ...))
    expect_identical(workflowRuvDaMethodOfArgs(classic(ruv_batch_se = "exact_per_comparison")), "ruv_batch_exact_se_trend_robust")
    expect_identical(workflowRuvDaMethodOfArgs(classic()), "ruv_batch_trend_robust")
    expect_identical(workflowRuvDaMethodOfArgs(list(ruvCovariates = list(ruv_design = "groups_all_features_batch", ruv_batch_column = "batch",
        k = 1L, ruv_mode = "covariates"))), "ruv_factors_batch_exact_se_trend_robust")
    limpa <- function(...) list(ruvCovariates = list(ruv_k_rule = NA_character_, ruv_batch_column = "batch", k = 0L, ruv_mode = "none", ...))
    expect_identical(workflowRuvDaMethodOfArgs(limpa(ruv_batch_se = "exact_per_comparison")), "dpcde_ruv_batch_exact_se")
    expect_identical(workflowRuvDaMethodOfArgs(limpa()), "dpcde_ruv_batch")
    # lipid/metab: the declaration's field; a state with W in every assay (no field) keeps its code
    omics <- function(k, ...) list(ruvFactorsDeclaration = c(list(k = k, ruv_batch_column = "batch"), list(...)))
    expect_identical(workflowRuvDaMethodOfArgs(omics(list(pos = 0L, neg = 0L), ruv_batch_se = "exact_per_comparison")), "limma_ruv_batch_exact_se")
    expect_identical(workflowRuvDaMethodOfArgs(omics(list(pos = 1L, neg = 0L), ruv_batch_se = "exact_per_comparison")), "limma_ruv_batch_exact_se")
    expect_identical(workflowRuvDaMethodOfArgs(omics(list(pos = 1L, neg = 1L))), "limma_ruv_factors_batch_exact_se")
    expect_identical(workflowRuvDaMethodOfArgs(omics(list(pos = 0L, neg = 0L))), "limma_ruv_batch")
    # the recorded methods
    for (code in c("ruv_batch_trend_robust", "dpcde_ruv_batch", "limma_ruv_batch")) expect_identical(ruvDesignDaMethods(code)[["se"]], "contrasts_fit", info = code)
    for (code in c("ruv_batch_exact_se_trend_robust", "dpcde_ruv_batch_exact_se", "limma_ruv_batch_exact_se")) {
        expect_identical(ruvDesignDaMethods(code)[["se"]], "exact_per_comparison", info = code)
    }
    expect_identical(ruvDesignDaMethods("ruv_batch_exact_se_trend_robust")[["test"]], ruvDesignDaMethods("ruv_batch_trend_robust")[["test"]])
    expect_identical(ruvDesignDaMethods("dpcde_ruv_batch_exact_se")[["test"]], ruvDesignDaMethods("dpcde_ruv_batch")[["test"]])
    expect_identical(ruvDesignDaMethods("limma_ruv_batch_exact_se")[["test"]], ruvDesignDaMethods("limma_ruv_batch")[["test"]])
    # the marker, its helpers and the declarations that list it
    marker <- workflowReplayRuleMarkers$ruv_batch_se
    expect_identical(c(marker$option, marker$current, marker$earlier), c("MultiScholaR.ruv_batch_se", "exact_per_comparison", "contrasts_fit"))
    expect_true(ruvBatchSeInForce())
    withr::with_options(list(MultiScholaR.ruv_batch_se = "contrasts_fit"), expect_false(ruvBatchSeInForce()))
    expect_identical(ruvBatchSeFixed(), list(ruv_batch_se = "exact_per_comparison"))
    for (operation in c("normalization-ruv", "protein_ruv_covariates", "lipid_ruv", "metab_ruv")) {
        expect_true("ruv_batch_se" %in% names(workflowActionSpec(operation)$declaration$fixed), info = operation)
    }
    expect_false("ruv_batch_se" %in% names(workflowActionSpec("trx_ruvs")$declaration$fixed))
})

test_that("G1 guards: a design without a batch declares no field, and the earlier rule writes none", {
    x <- kit320Matrix()
    none <- declareProtRuvNoFactors(kit320ClassicObject(x), list(ruv_design = "none"))
    expect_null(none@args$ruvCovariates[["ruv_batch_se", exact = TRUE]])
    expect_identical(names(none@args$ruvCovariates), c("ruv_mode", "ruv_design", "k", "ruv_k_rule", "ruv_k_estimate", "ruv_applied",
        "ruv_not_applied_reason", "tested_matrix"))
    earlier <- kit320ClassicDeclared(x, earlier = TRUE)
    expect_null(earlier@args$ruvCovariates[["ruv_batch_se", exact = TRUE]])
    expect_false("ruv_batch_se" %in% names(earlier@args$ruvCovariates))
    # the earlier-rule state's table is contrasts.fit's (the approximation) and the current rule's is not
    ids <- rownames(x)
    oracle <- kit320Oracle(x, kit320Design(), "~ 0 + group + batch", kit320Contrast)
    fit <- kit320ProtDa(earlier)$contrasts_results$fit.eb
    expect_equal(unname(fit$stdev.unscaled[, 1L]), unname(oracle$approximate$stdev.unscaled[rownames(fit$stdev.unscaled), 1L]), tolerance = 1e-10)
    # G1 (a): complete features, the two rules agree within 1e-10 on the estimate, the standard deviation and p
    current <- kit320ProtDa(kit320ClassicDeclared(x))
    complete <- ids[rowSums(is.na(x)) == 0L]
    table <- function(result) result$contrasts_results_table[match(complete, result$contrasts_results_table$Protein.Group), ]
    expect_equal(table(current)$logFC, table(kit320ProtDa(earlier))$logFC, tolerance = 1e-10)
    expect_equal(table(current)$raw_pvalue, table(kit320ProtDa(earlier))$raw_pvalue, tolerance = 1e-8)
})

test_that("G2 the label and the limpa report sentence", {
    expect_match(omicGuiRuvRecordTexts()[["se_contrasts_fit"]], "holds only the group means", fixed = TRUE)
    expect_false(grepl("exact when no factor is in the model", omicGuiRuvRecordTexts()[["se_contrasts_fit"]], fixed = TRUE))
    root <- testthat::test_path("..", "..")
    sources <- list.files(file.path(root, c("R", "inst")), pattern = "[.](R|rmd)$", recursive = TRUE, full.names = TRUE)
    expect_false(any(vapply(sources, function(path) any(grepl("exact when no factor is in the model", readLines(path, warn = FALSE), fixed = TRUE)),
        logical(1))))
    # the limpa report's DA paragraph, with the template's own functions (as test-kit236-report-sentences.R loads them)
    path <- system.file("reports", "proteomics", "DIANN_limpa_report.rmd", package = "MultiScholaR")
    if (!nzchar(path)) path <- file.path(root, "inst", "reports", "proteomics", "DIANN_limpa_report.rmd")
    lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
    starts <- grep("^```\\{r", lines)
    env <- new.env(parent = asNamespace("MultiScholaR"))
    for (s in starts) {
        e <- s + which(grepl("^```[[:space:]]*$", lines[-seq_len(s)]))[[1L]]
        if (e <= s + 1L) next
        for (expression in parse(text = lines[(s + 1L):(e - 1L)], keep.source = FALSE)) {
            if (is.call(expression) && identical(expression[[1L]], as.name("<-")) && is.call(expression[[3L]]) &&
                identical(expression[[3L]][[1L]], as.name("function"))) eval(expression, env)
        }
    }
    env$`%||%` <- function(a, b) if (!is.null(a)) a else b
    env$d66_log <- function(...) invisible(NULL)
    env$tibble <- tibble::tibble
    env$params <- list(omic_type = "proteomics", experiment_label = "kit320", workflow_name = "kit320")
    sentence <- function(...) trimws(gsub("[[:space:]]+", " ", paste(env$FormatDEDetails(c(list(da_model = "dpcDE"), list(...))), collapse = " ")))
    old <- "Contrasts were applied with 'contrasts.fit' and p-values were calculated using the 'eBayes' function."
    exact <- "Each comparison was fitted as a coefficient of the model, feature by feature (limma contrastAsCoef)"
    expect_true(grepl(exact, sentence(ruvcov_se_method = "exact_per_comparison"), fixed = TRUE))
    expect_false(grepl(old, sentence(ruvcov_se_method = "exact_per_comparison"), fixed = TRUE))
    expect_true(grepl(old, sentence(ruvcov_se_method = "contrasts_fit"), fixed = TRUE))
    expect_true(grepl(old, sentence(), fixed = TRUE))
    # VAL-657 (1): design none with a covariate in the model says the standard error is approximate; the group-only and legacy texts do not
    approximate <- "the standard error of a comparison is approximate for a feature with missing values or observation weights"
    expect_true(grepl(approximate, sentence(ruvcov_se_method = "contrasts_fit", da_formula_used = "~ 0 + group + age"), fixed = TRUE))
    expect_false(grepl(approximate, sentence(ruvcov_se_method = "contrasts_fit", da_formula_used = "~ 0 + group"), fixed = TRUE))
    expect_false(grepl(approximate, sentence(da_formula_used = "~ 0 + group + age"), fixed = TRUE))
    # I-06: the report source reads the RUV step's outcome from the record
    record_path <- file.path(withr::local_tempdir(), "analysis_record.json")
    jsonlite::write_json(list(steps = list(list(operation = "protein_ruv_covariates", parameters = list(),
        outcomes = list(ruv_se_method = "exact_per_comparison")))), record_path, auto_unbox = TRUE)
    expect_identical(workflowRecordReportParameters(record_path, list(), list())$ruvcov_se_method, "exact_per_comparison")
})

# The record's formula is the one the test fitted, and the settings file says nothing of a differential model before one ran.
for (omic in c("lipidomics", "metabolomics")) {
    test_that(paste(omic, "records the fitted formula: batch alone, batch with a factor, no batch"), {
        skip_if_not_installed("ruv")
        env <- environment()
        binding <- omicsDeclarationBindings()[[omic]]
        term <- "The batch entered in the design is a term of the differential model."
        record_of <- function(fixture) {
            json <- file.path(withr::local_tempdir(.local_envir = env), "analysis_record.json")
            writeWorkflowAnalysisRecord(fixture$owner, json)
            jsonlite::read_json(json, simplifyVector = FALSE)
        }
        cases <- list(
            alone = list(parameters = kit320BatchParameters, formula = "~ 0 + group + batch", batch = TRUE),
            factor = list(parameters = utils::modifyList(kit320BatchParameters, list(ruv_design = "groups_all_features_batch",
                ruv_k = 1L, ruv_k_rule = "user")), formula = "~ 0 + group + batch", batch = TRUE),
            none = list(parameters = list(ruv_design = "none", ruv_grouping_variable = "group", ruv_k = NULL, ruv_k_rule = NULL,
                ruv_k_seed = NULL), formula = "~ 0 + group", batch = FALSE))
        for (name in names(cases)) {
            case <- cases[[name]]
            info <- paste(omic, name)
            fixture <- kit320OwnerFixture(omic, env)
            ruv <- kit320Quiet(runWorkflowOmicsReferenceRuv(binding, fixture$owner, case$parameters, list()))
            before <- paste(workflowRuvDesignStudyLines(record_of(fixture)), collapse = "\n")
            expect_no_match(before, term, fixed = TRUE, info = info)
            expect_no_match(before, "in the differential model fitted", fixed = TRUE, info = info)
            expect_no_match(before, "is (also )?in the differential model", info = info)
            expect_no_match(before, "* Standard errors of the comparisons:", fixed = TRUE, info = info)
            expect_no_match(before, "* Test:", fixed = TRUE, info = info)
            if (case$batch) expect_match(before, "will (also )?be in the differential model", info = info)
            kit320Quiet(runWorkflowOmicsReferenceDaAnalysis(binding, fixture$owner, ruv$reference, kit320DaSettings, fixture$contrasts))
            record <- record_of(fixture)
            model <- record$analyses$differential_abundance$model
            expect_identical(model$formula_used, case$formula, info = info)
            after <- paste(workflowRuvDesignStudyLines(record), collapse = "\n")
            expect_identical(grepl(term, after, fixed = TRUE), case$batch, info = info)
            # the report prints the recorded formula once, and an older record (without the batch in it) reads the same
            declared <- reportDeclaredRuv(record$steps, model)
            expect_identical(reportBatchFormula(model$formula_used, declared), case$formula, info = info)
            expect_identical(reportBatchFormula("~ 0 + group", declared), case$formula, info = info)
        }
    })
}
