# KIT-407 (VAL-925): the transcriptomics differential test is a choice of the DA step: the edgeR quasi-likelihood F-test
# (default), limma-voom or the Wilcoxon rank-sum test. The other omics offer no choice (VAL-937).
# On the base (the commit before KIT-407) each block fails at its first expectation (a guard on what the change adds), not
# at a missing function.

#' Expectation that every named function exists in the package; the block returns when one does not (a base failure at an assertion).
kit407Has <- function(...) {
    names <- c(...)
    present <- vapply(names, exists, NA, envir = asNamespace("MultiScholaR"), inherits = FALSE)
    testthat::expect_true(all(present), info = paste("missing:", paste(names[!present], collapse = ", ")))
    all(present)
}

#' Expectation that the fit half takes a test; FALSE on the base.
kit407FitTakesTest <- function() {
    takes <- "da_test" %in% names(formals(trxDaFit))
    testthat::expect_true(takes, info = "trxDaFit takes da_test")
    takes
}

kit407Fixture <- function(seed = 4071L, n_per_group = 6L, genes = 200L) {
    set.seed(seed)
    n <- 2L * n_per_group
    counts <- matrix(stats::rnbinom(genes * n, mu = 120, size = 15), genes, n,
        dimnames = list(sprintf("G%04d", seq_len(genes)), sprintf("run_%03d", seq_len(n))))
    counts[1:10, seq_len(n_per_group) + n_per_group] <- counts[1:10, seq_len(n_per_group) + n_per_group] * 4L
    pdata <- data.frame(Run = colnames(counts), group = factor(rep(c("A", "B"), each = n_per_group)),
        row.names = colnames(counts), stringsAsFactors = FALSE)
    list(counts = counts, pdata = pdata)
}

test_that("the test helpers: the edgeR quasi-likelihood test is the default, an absent test replays as it", {
    if (!kit407Has("daTestMethods", "daTestMethod", "daReplayTest", "daTestChoices", "daTestHelp")) return()
    expect_identical(daTestMethods()[[1L]], "edgeR_QL")
    expect_true(all(c("limma_voom", "wilcoxon") %in% daTestMethods()))
    expect_identical(daTestMethod(NULL), "edgeR_QL")
    expect_identical(daReplayTest(NULL), "edgeR_QL")
    expect_identical(daReplayTest(character()), "edgeR_QL")
    expect_identical(daReplayTest(NA_character_), "edgeR_QL")
    expect_identical(daReplayTest(""), "edgeR_QL")
    expect_identical(daReplayTest("limma_voom"), "limma_voom")
    expect_error(daTestMethod("t-test"), class = "da_test_invalid")
    expect_identical(unname(daTestChoices())[[1L]], "edgeR_QL")
    expect_true(all(daTestMethods() %in% names(daTestHelp())))
})

test_that("the screen offers the test for transcriptomics only, with the default pre-selected", {
    trx <- omicGuiConfig("transcriptomics")$da
    expect_true(isTRUE(trx$test_choice))
    if (!kit407Has("omicDaTestChoiceNodes", "daTestMethods")) return()
    expect_length(omicDaTestChoiceNodes(trx), 1L + length(daTestMethods()))
    layout <- paste(deparse(omicDaLayout(trx)), collapse = "")
    expect_match(layout, "da_test", fixed = TRUE)
    expect_match(layout, "edgeR_QL", fixed = TRUE)
    for (omic in c("lipidomics", "metabolomics")) {
        da <- omicGuiConfig(omic)$da
        expect_false(isTRUE(da$test_choice), info = omic)
        expect_identical(omicDaTestChoiceNodes(da), list(), info = omic)
        expect_false(grepl("da_test", paste(deparse(omicDaLayout(da)), collapse = ""), fixed = TRUE), info = omic)
    }
})

test_that("limma-voom runs voom, lmFit and eBayes and returns the default's table shape, sorted by p-value", {
    skip_if_not_installed("edgeR")
    skip_if_not_installed("limma")
    if (!kit407FitTakesTest()) return()
    fixture <- kit407Fixture()
    entry <- "BvsA = groupB - groupA"
    fit <- trxDaFit(fixture$counts, fixture$pdata, "~ 0 + group", da_test = "limma_voom")
    expect_s4_class(fit, "MArrayLM")
    expect_identical(fit$da_test, "limma_voom")
    table <- trxDaApply(fit, entry)$results[[entry]]$top_table
    expect_identical(names(table), c("logFC", "logCPM", "t", "PValue", "FDR"))
    expect_false(is.unsorted(table$PValue))
    expect_identical(sort(rownames(table)), rownames(fixture$counts))
    # the numbers are limma's own, on the same TMM factors and design
    dge <- edgeR::calcNormFactors(edgeR::DGEList(fixture$counts, group = fixture$pdata$group), method = "TMM")
    design <- stats::model.matrix(~ 0 + group, data = fixture$pdata)
    # KIT-445 (VAL-1102): trend and robust on.
    expected <- limma::topTable(limma::eBayes(limma::contrasts.fit(limma::lmFit(limma::voom(dge, design), design),
        c(-1, 1)), trend = TRUE, robust = TRUE), coef = 1L, number = Inf, sort.by = "P")
    expect_equal(table$PValue, expected$P.Value)
    expect_equal(table$logFC, expected$logFC)
    expect_equal(table$logCPM, expected$AveExpr)
    expect_equal(table$FDR, expected$adj.P.Val)
    # the default's table is as it was (sorted by p-value), a different test on the same counts
    default_fit <- trxDaFit(fixture$counts, fixture$pdata, "~ 0 + group")
    default <- trxDaApply(default_fit, entry)$results[[entry]]$top_table
    expect_identical(names(default), c("logFC", "logCPM", "F", "PValue", "FDR"))
    expect_false(is.unsorted(default$PValue))
    expect_false(isTRUE(all.equal(table[rownames(default), "PValue"], default$PValue)))
    # selecting the default by name is the default
    expect_identical(trxDaApply(trxDaFit(fixture$counts, fixture$pdata, "~ 0 + group", da_test = "edgeR_QL"), entry)$results[[entry]]$top_table,
        default)
})

test_that("limma-voom takes the same designs: an unwanted factor and a batch term", {
    skip_if_not_installed("edgeR")
    skip_if_not_installed("limma")
    if (!kit407FitTakesTest()) return()
    fixture <- kit407Fixture(seed = 4072L)
    pdata <- fixture$pdata
    pdata$batch <- rep(c("b1", "b2", "b3"), 4L)
    pdata$W_1 <- stats::rnorm(nrow(pdata))
    fit <- trxDaFit(fixture$counts, pdata, "~ 0 + group + W_1 + batch", da_test = "limma_voom")
    table <- trxDaApply(fit, "BvsA = groupB - groupA")$results[[1L]]$top_table
    expect_identical(nrow(table), nrow(fixture$counts))
    expect_false(anyNA(table$PValue))
})

test_that("with no residual degree of freedom the default and limma-voom return the fold changes and test nothing", {
    skip_if_not_installed("edgeR")
    skip_if_not_installed("limma")
    if (!kit407FitTakesTest()) return()
    set.seed(4073L)
    counts <- matrix(stats::rpois(120L, 50), nrow = 30L, dimnames = list(sprintf("g%02d", 1:30), sprintf("S%d", 1:4)))
    pdata <- data.frame(group = c("A", "A", "B", "B"), W_1 = c(-1, 1, -1, 1), W_2 = c(1, 1, -1, -2), row.names = colnames(counts))
    results <- lapply(c("edgeR_QL", "limma_voom"), function(test) {
        fit <- suppressWarnings(trxDaFit(counts, pdata, "~ 0 + group + W_1 + W_2", da_test = test))
        expect_true(isTRUE(fit$no_test), info = test)
        trxDaApply(fit, "BvsA = groupB - groupA")$results[[1L]]$top_table
    })
    expect_true(all(vapply(results, function(table) all(is.na(table$PValue)) && all(is.na(table$FDR)) && !anyNA(table$logFC), NA)))
    expect_identical(names(results[[1L]]), c("logFC", "logCPM", "F", "PValue", "FDR"))
    expect_identical(names(results[[2L]]), c("logFC", "logCPM", "t", "PValue", "FDR"))
    expect_equal(results[[1L]]$logFC, results[[2L]]$logFC)
})

test_that("the model record names the test that was run, with its settings", {
    expect_true("da_test" %in% names(formals(trxDaFit)), info = "the fit half takes the test")
    expect_identical(trxDaModel(list(formula = "~ 0 + group"))$model, "edgeR_QL")
    expect_identical(trxDaModel(list(formula = "~ 0 + group", da_test = "edgeR_QL"))$model, "edgeR_QL")
    voom <- trxDaModel(list(formula = "~ 0 + group + W_1", da_test = "limma_voom"))
    expect_identical(voom$model, "limma_voom")
    expect_identical(voom$w_columns, "W_1")
    expect_match(voom$test, "trend = TRUE, robust = TRUE", fixed = TRUE) # KIT-445 (VAL-1102)
    expect_false(grepl("edgeR", paste(unlist(voom), collapse = " ")))
    rank <- trxDaModel(list(formula = "~ 0 + group", da_test = "wilcoxon"))
    expect_identical(rank$model, "wilcoxon")
    expect_false(grepl("edgeR", paste(unlist(rank), collapse = " ")))
})

test_that("the cache identity names a test other than the default and leaves the default's identity as it was", {
    expect_true("test" %in% names(formals(newWorkflowOmicsDaFitIdentity)), info = "the identity takes the test")
    counts <- matrix(1:12, 3L, 4L, dimnames = list(c("a", "b", "c"), paste0("s", 1:4)))
    design <- data.frame(Run = colnames(counts), group = c("A", "A", "B", "B"))
    identity <- function(...) newWorkflowOmicsDaFitIdentity(counts, design, "~ 0 + group", "all", "kit407", ...)
    expect_identical(identity(), identity(test = NULL))
    expect_false(identical(identity(), identity(test = "limma_voom")))
    expect_false(identical(identity(test = "wilcoxon"), identity(test = "limma_voom")))
    expect_identical(identity(test = "limma_voom"), identity(test = "limma_voom"))
    # the default's identity is the one of before the choice: the layer digest holds the layer alone
    old <- newSavedWorkflowScientificIdentity(
        digest::digest(list(values = counts, feature_order = rownames(counts), sample_order = colnames(counts)), algo = "sha256"),
        digest::digest(list(formula = "~ 0 + group", design = design), algo = "sha256"),
        digest::digest(list(layer = "omics_da_base_fit"), algo = "sha256"),
        digest::digest(list(assay = "all"), algo = "sha256"), "kit407")
    expect_identical(identity(), old)
})

test_that("the parameter is the transcriptomics binding's only (VAL-937): the others' parameters are as they were", {
    if (!kit407Has("omicsDaTestParameter")) return()
    settings <- list(da_test = "limma_voom", da_significance_method = "bh")
    expect_identical(omicsDaTestParameter(transcriptomicsDeclarationBinding, settings), list(da_test = "limma_voom"))
    expect_identical(omicsDaTestParameter(transcriptomicsDeclarationBinding, list()), list(da_test = "edgeR_QL"))
    expect_identical(omicsDaTestParameter(lipidomicsDeclarationBinding, settings), list())
    expect_identical(omicsDaTestParameter(metabolomicsDeclarationBinding, settings), list())
    contrasts <- data.frame(contrasts = "BvsA = groupB - groupA", friendly_names = "BvsA", stringsAsFactors = FALSE)
    base <- list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0)
    expect_true("da_test" %in% names(omicsDaContrastSteps(transcriptomicsDeclarationBinding, c(base, settings), contrasts)[[1L]]$parameters))
    for (binding in list(lipidomicsDeclarationBinding, metabolomicsDeclarationBinding)) {
        expect_false("da_test" %in% names(omicsDaContrastSteps(binding, c(base, settings), contrasts)[[1L]]$parameters))
    }
    declared <- vapply(c("lipid_da_contrast", "metab_da_contrast", "trx_da_contrast"), function(operation)
        "da_test" %in% workflowOperationEntry(operation)$declaration$parameters, NA)
    expect_identical(unname(declared), c(FALSE, FALSE, TRUE))
})

# ---- the rank test --------------------------------------------------------------------------------------------------------
test_that("the rank test: wilcox.test's p-values on the TMM-normalised CPM (also at 10 per group), the fold change is the difference of mean log2 CPM", {
    skip_if_not_installed("edgeR")
    if (!kit407FitTakesTest()) return()
    fixture <- kit407Fixture(seed = 4075L, n_per_group = 10L)
    entry <- "BvsA = groupB - groupA"
    fit <- trxDaFit(fixture$counts, fixture$pdata, "~ 0 + group", da_test = "wilcoxon")
    expect_s3_class(fit, "multischolar_rank_fit")
    expect_false(inherits(fit, "MArrayLM") || inherits(fit, "DGEGLM"))
    applied <- trxDaApply(fit, entry)
    table <- applied$results[[entry]]$top_table
    expect_identical(names(table), c("logFC", "logCPM", "W", "PValue", "FDR"))
    expect_false(is.unsorted(table$PValue))
    dge <- edgeR::calcNormFactors(edgeR::DGEList(fixture$counts, group = fixture$pdata$group), method = "TMM")
    cpm <- edgeR::cpm(dge)
    log_cpm <- edgeR::cpm(dge, log = TRUE, prior.count = 2)
    in_b <- fixture$pdata$group == "B"
    for (gene in c("G0001", "G0005", "G0050", "G0100", "G0200")) {
        reference <- stats::wilcox.test(cpm[gene, in_b], cpm[gene, !in_b], exact = FALSE, correct = TRUE)
        expect_equal(table[gene, "PValue"], reference$p.value, info = gene)
        expect_equal(table[gene, "W"], unname(reference$statistic), info = gene)
        expect_equal(table[gene, "logFC"], mean(log_cpm[gene, in_b]) - mean(log_cpm[gene, !in_b]), info = gene)
    }
    expect_equal(table$FDR, stats::p.adjust(table$PValue, "BH"))
    formatted <- trxDaFormat(applied$results[[1L]], entry, "all", "BvsA", data.frame(GeneID = rownames(fixture$counts),
        GeneName = rownames(fixture$counts)), NULL, NULL, NULL, NULL, 0.05, 0)
    expect_identical(formatted$significant, ifelse(!is.na(formatted$FDR) & formatted$FDR < 0.05,
        ifelse(formatted$logFC > 0, "Up", "Down"), "NS"))
})

test_that("a pairwise contrast inside a three-group design ranks only its two groups on the whole object's TMM factors", {
    skip_if_not_installed("edgeR")
    if (!kit407FitTakesTest()) return()
    set.seed(4076L)
    n <- 24L
    counts <- matrix(stats::rnbinom(100L * n, mu = 90, size = 10), 100L, n,
        dimnames = list(sprintf("G%03d", 1:100), sprintf("run_%02d", seq_len(n))))
    pdata <- data.frame(Run = colnames(counts), group = factor(rep(c("A", "B", "C"), each = 8L)), row.names = colnames(counts))
    entry <- "AvsB = groupA - groupB"
    table <- trxDaApply(trxDaFit(counts, pdata, "~ 0 + group", da_test = "wilcoxon"), entry)$results[[entry]]$top_table
    dge <- edgeR::calcNormFactors(edgeR::DGEList(counts, group = pdata$group), method = "TMM")
    cpm <- edgeR::cpm(dge)
    reference <- stats::wilcox.test(cpm["G007", pdata$group == "A"], cpm["G007", pdata$group == "B"], exact = FALSE, correct = TRUE)
    expect_equal(table["G007", "PValue"], reference$p.value)
})

test_that("the rank test is refused per contrast, naming the contrast and the failed condition", {
    if (!kit407Has("trxDaRankTestRefusals", "trxDaTestRefusal")) return()
    entries <- trxContrastsTable(c("AvsB = groupA - groupB", "AvsBC = groupA - (groupB + groupC)/2"))
    eight <- c(A = 8L, B = 8L, C = 8L)
    lines <- trxDaRankTestRefusals(eight, entries, "~ 0 + group")
    expect_length(lines, 1L)
    expect_match(lines, "AvsBC", fixed = TRUE)
    expect_match(lines, "exactly two groups", fixed = TRUE)
    expect_length(trxDaRankTestRefusals(eight, entries[1L, ], "~ 0 + group"), 0L)
    seven <- trxDaRankTestRefusals(c(A = 7L, B = 8L, C = 8L), entries[1L, ], "~ 0 + group")
    expect_match(seven, "fewer than 8 samples", fixed = TRUE)
    expect_match(trxDaRankTestRefusals(eight, entries[1L, ], "~ 0 + group + W_1"), "adjustment terms", fixed = TRUE)
    expect_match(trxDaRankTestRefusals(eight, entries[1L, ], "~ 0 + group + batch"), "adjustment terms", fixed = TRUE)
    # the run is refused before it starts, with a classed condition naming the failing contrasts, and only with the rank test
    testthat::local_mocked_bindings(readWorkflowOmicsMetadata = function(...) list(
        design_matrix = data.frame(group = rep(c("A", "B", "C"), each = 8L)), slots = list(group_id = "group")),
        .package = "MultiScholaR")
    contrasts <- data.frame(contrasts = entries$contrasts, friendly_names = entries$friendly_names)
    settings <- list(da_test = "wilcoxon", formula_string = "~ 0 + group")
    expect_error(trxDaTestRefusal(NULL, NULL, settings, contrasts), class = "da_rank_test_refused", regexp = "AvsBC")
    expect_null(trxDaTestRefusal(NULL, NULL, list(da_test = "limma_voom", formula_string = "~ 0 + group"), contrasts))
    expect_null(trxDaTestRefusal(NULL, NULL, list(formula_string = "~ 0 + group"), contrasts))
})

test_that("the rank test's fit is not saved, and any other fit that is not an MArrayLM or a DGEGLM is refused as before", {
    if (!kit407Has("trxDaFit")) return()
    saved <- 0L
    testthat::local_mocked_bindings(
        resolveSavedWorkflowEntity = function(...) list(status = "miss"),
        saveWorkflowConsumerEntity = function(store, entity, ...) {
            saved <<- saved + 1L
            force(entity)
            NULL
        }, .package = "MultiScholaR")
    counts <- matrix(stats::rpois(40L, 30), 10L, 4L, dimnames = list(sprintf("g%02d", 1:10), paste0("s", 1:4)))
    design <- data.frame(Run = colnames(counts), group = c("A", "A", "B", "B"))
    store <- list(manager = list(.context = list(software = "kit407", store = NULL)))
    run <- function(fit) omicsDaAssayFit(list(prefix = "trx", da_fit = function(...) fit), store, counts, design, "~ 0 + group", "Run", "all")
    ranked <- run(structure(list(design = stats::model.matrix(~ 0 + group, data = design)), class = "multischolar_rank_fit"))
    expect_null(ranked$reference)
    expect_s3_class(ranked$fit, "multischolar_rank_fit")
    expect_identical(saved, 0L)
    # another plain list keeps today's path: the envelope refuses it
    plain <- list(coefficients = matrix(0, 10L, 2L, dimnames = list(rownames(counts), c("groupA", "groupB"))),
        design = stats::model.matrix(~ 0 + group, data = design))
    expect_error(run(plain), class = "saved_entity_invalid")
    expect_identical(saved, 1L)
})

# ---- the DA step on a saved state -------------------------------------------------------------------------------------------
#' A transcriptomics owner through the filter, the QC commit and the RUVs step (design `none`), on a corpus of `per_group` samples
#' per group (the KIT-040 recipe; the reference of `trx_edge_12` when `per_group` is NULL).
kit407Owner <- function(per_group = NULL, env = parent.frame()) {
    skipWithoutTrxDeclReference()
    skip_if_not_installed("limma")
    if (is.null(per_group)) {
        dir <- trxDeclReference("trx_edge_12", env = env)$dir
    } else {
        h <- new.env(parent = globalenv())
        sys.source(file.path(trxDeclRoot(), "tools/profiling/kit_omics_corpus.R"), h)
        dir <- withr::local_tempdir(.local_envir = env)
        h$writeKitTrxCorpus(dir, h$kitOmicsRecipe("trx_screen", per_group))
    }
    fixture <- trxDeclarationsOwner(withr::local_tempdir(.local_envir = env), dir)
    withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
    owner <- fixture$owner
    testthat::local_mocked_bindings(workflowExecutionBuildIdentity = function() strrep("f", 64),
        finishWorkflowExecutionJob = function(owner, status) {
            owner$job <- NULL
            list(status = status)
        }, .package = "MultiScholaR", .env = env)
    suppressWarnings(suppressMessages(runTrxReferenceExpressionFilter(owner, list())))
    commitWorkflowOmicsStoreStep(owner, "trx_qc_finalize", "trx_qc_complete", list(), "QC processing complete - ready for normalization")
    suppressWarnings(suppressMessages(runTrxReferenceRuvs(owner, NULL, list(), design_parameters = trxRuvDesignParameters("none"))))
    fixture
}

kit407Run <- function(fixture, lfc = 1, ...) {
    owner <- fixture$owner
    suppressWarnings(suppressMessages(runTrxReferenceDaAnalysis(owner, getWorkflowStateReference(owner),
        list(da_q_val_thresh = 0.05, treat_lfc_cutoff = lfc, ...), fixture$workflow$contrasts_tbl)))
}

kit407Top <- function(fixture, da) {
    trxDeclValue(fixture$owner, da$manifest$results[[1L]]$products$da_contrast)$assays[[1L]]$results$top_table
}

test_that("the DA step runs the chosen test, records it, names it in the model text, and the fits of the two tests are not shared", {
    if (!kit407FitTakesTest()) return()
    fixture <- kit407Owner()
    default <- kit407Run(fixture)
    voom <- kit407Run(fixture, da_test = "limma_voom")
    expect_identical(default$manifest$parameters$da_test, "edgeR_QL")
    expect_identical(default$manifest$model$model, "edgeR_QL")
    expect_identical(voom$manifest$parameters$da_test, "limma_voom")
    expect_identical(voom$manifest$model$model, "limma_voom")
    expect_true("t" %in% names(kit407Top(fixture, voom)))
    expect_true("F" %in% names(kit407Top(fixture, default)))
    top_voom <- kit407Top(fixture, voom)
    top_default <- kit407Top(fixture, default)
    expect_false(isTRUE(all.equal(top_voom$PValue, top_default$PValue[match(rownames(top_voom), rownames(top_default))])))
    fit_of <- function(da) da$manifest$results[[1L]]$assays[[1L]]$fit$entity_id
    expect_false(identical(fit_of(default), fit_of(voom)))
    # rerunning a test is a hit on its saved fit (another threshold changes the contrast step, not the fit)
    expect_identical(fit_of(kit407Run(fixture, lfc = 0.5)), fit_of(default))
    expect_identical(fit_of(kit407Run(fixture, lfc = 0.5, da_test = "limma_voom")), fit_of(voom))
    # the model text follows the test
    expect_match(trxDaModelText(fixture$workflow, da_test = "limma_voom"), "Test: limma-voom", fixed = TRUE)
    expect_match(trxDaModelText(fixture$workflow, da_test = "wilcoxon"), "Test: Wilcoxon rank-sum test", fixed = TRUE)
    expect_match(trxDaModelText(fixture$workflow), "Test: edgeR quasi-likelihood F-test", fixed = TRUE)
})

test_that("the rank test runs end to end on 8 runs per group, keeps its fit unsaved, and is refused before the run with 6 per group", {
    if (!kit407FitTakesTest()) return()
    fixture <- kit407Owner(per_group = 4L) # 4 biological samples per group, 2 technical runs each: 8 runs per group
    ranked <- kit407Run(fixture, da_test = "wilcoxon")
    expect_identical(ranked$manifest$parameters$da_test, "wilcoxon")
    expect_identical(ranked$manifest$model$model, "wilcoxon")
    expect_null(ranked$manifest$results[[1L]]$assays[[1L]]$fit)
    table <- kit407Top(fixture, ranked)
    expect_true("W" %in% names(table))
    expect_false(is.unsorted(table$PValue))
    small <- kit407Owner() # the trx_edge_12 reference: 3 biological samples per group, 6 runs per group
    before <- small$owner$.context$snapshot$da_results
    expect_error(kit407Run(small, da_test = "wilcoxon"), class = "da_rank_test_refused", regexp = "fewer than 8 samples")
    expect_identical(small$owner$.context$snapshot$da_results, before)
})

# ---- records and replay -------------------------------------------------------------------------------------------------------
#' The DA of a record replayed on a copy of the project cut to the design state (KIT-186 T6's way); the replayed manifest.
kit407Replay <- function(fixture, record, env = parent.frame()) {
    harness <- new.env(parent = globalenv())
    sys.source(file.path(trxDeclRoot(), "tools", "profiling", "workflow_kit.R"), harness)
    api <- function(name) get(name, asNamespace("MultiScholaR"))
    copy <- withr::local_tempdir(.local_envir = env)
    stopifnot(system2("cp", c("-a", file.path(fixture$source_dir, "."), copy)) == 0L)
    store_root <- dirname(dirname(list.files(fixture$source_dir, "^store[.]json$", recursive = TRUE, all.files = TRUE,
        full.names = TRUE)[[1L]]))
    prepared <- harness$kitPrepareReplayProject(file.path(copy, substring(store_root, nchar(fixture$source_dir) + 2L)),
        c("initial", "trx_raw_data_s4"), api)
    inputs <- c(trx_counts_1 = file.path(fixture$source_dir, "import_sources", "counts.tsv"),
        design_file = file.path(fixture$source_dir, "design_matrix.tab"))
    suppressWarnings(suppressMessages(harness$kitReplayJourney(record, prepared, store_root, inputs, fixture$paths,
        withr::local_tempdir(.local_envir = env), api)))
    identity <- readSavedStoreIdentity(file.path(prepared, ".workflow-entities", "store.json"))
    replayed <- newWorkflowStateOwner(newWorkflowEntityStore(prepared, identity$project_id, identity$workflow_id), reopen = TRUE)
    withr::defer(closeWorkflowStateOwner(replayed), envir = env)
    again <- resolveWorkflowStateValue(replayed$.context, replayed$.context$snapshot$da_results)
    list(manifest = again, top = trxDeclValue(replayed, again$results[[1L]]$products$da_contrast)$assays[[1L]]$results$top_table)
}

test_that("a transcriptomics record with no recorded test replays as the edgeR test, and a limma-voom record replays to the same table", {
    if (!kit407FitTakesTest()) return()
    fixture <- kit407Owner()
    default <- kit407Run(fixture)
    json <- file.path(withr::local_tempdir(), "analysis_record.json")
    writeWorkflowAnalysisRecord(fixture$owner, json)
    record <- jsonlite::read_json(json, simplifyVector = FALSE)
    recorded_names <- vapply(record$analyses$differential_abundance$parameters, function(parameter) parameter$name, "")
    expect_true("da_test" %in% recorded_names)
    # a record made before the choice: the parameter is not there
    old <- record
    old$analyses$differential_abundance$parameters <- Filter(function(parameter) !identical(parameter$name, "da_test"),
        old$analyses$differential_abundance$parameters)
    expect_false("da_test" %in% vapply(old$analyses$differential_abundance$parameters, function(parameter) parameter$name, ""))
    replayed <- kit407Replay(fixture, old)
    expect_identical(replayed$manifest$parameters$da_test, "edgeR_QL")
    expect_identical(replayed$manifest$model$model, "edgeR_QL")
    expect_identical(replayed$top, kit407Top(fixture, default))
    # a limma-voom record
    voom_fixture <- kit407Owner()
    voom <- kit407Run(voom_fixture, da_test = "limma_voom")
    voom_json <- file.path(withr::local_tempdir(), "analysis_record.json")
    writeWorkflowAnalysisRecord(voom_fixture$owner, voom_json)
    again <- kit407Replay(voom_fixture, jsonlite::read_json(voom_json, simplifyVector = FALSE))
    expect_identical(again$manifest$parameters$da_test, "limma_voom")
    expect_identical(again$top, kit407Top(voom_fixture, voom))
})

# ---- the notice (commit c) ------------------------------------------------------------------------------------------------
kit407Entries <- function(...) trxContrastsTable(c(...))

test_that("the notice appears for a smaller group of 20 and not of 19, per contrast, and only with the default test", {
    if (!kit407Has("trxDaTestNoticeLines")) return()
    entries <- kit407Entries("BvsA = groupB - groupA")
    expect_length(trxDaTestNoticeLines(c(A = 20L, B = 20L), entries, "edgeR_QL"), 1L)
    expect_length(trxDaTestNoticeLines(c(A = 19L, B = 40L), entries, "edgeR_QL"), 0L)
    expect_length(trxDaTestNoticeLines(c(A = 19L, B = 19L), entries, NULL), 0L)
    # a contrast of 30 against 19 shows none
    expect_length(trxDaTestNoticeLines(c(A = 30L, B = 19L), entries, "edgeR_QL"), 0L)
    # limma-voom selected: no notice
    expect_length(trxDaTestNoticeLines(c(A = 30L, B = 30L), entries, "limma_voom"), 0L)
    # KIT-426 (VAL-958): the notice no longer names the comparison; it ends with the test the app recommends for the design
    line <- trxDaTestNoticeLines(c(A = 25L, B = 21L), entries, "edgeR_QL")
    expect_length(line, 1L)
    expect_match(line, "For this design the app recommends the Wilcoxon rank-sum test.", fixed = TRUE)
})

test_that("in a design of three groups the notice names only the contrasts that qualify", {
    if (!kit407Has("trxDaTestNoticeLines")) return()
    entries <- kit407Entries("AvsB = groupA - groupB", "AvsC = groupA - groupC", "CvsB = groupC - groupB")
    lines <- trxDaTestNoticeLines(c(A = 25L, B = 22L, C = 12L), entries, "edgeR_QL")
    expect_length(lines, 1L)
    # KIT-426: the mixed notice names each side with the smaller group of the comparisons that qualify
    expect_match(lines, "\"AvsB\" (the smaller has 22)", fixed = TRUE)
    expect_match(lines, "Comparisons with fewer: \"AvsC\", \"CvsB\"", fixed = TRUE)
})

test_that("the notice is a slot of the screen beside the residual degrees of freedom, for transcriptomics only", {
    if (!kit407Has("omicDaTestChoiceNodes")) return()
    expect_match(paste(deparse(omicDaLayout(omicGuiConfig("transcriptomics")$da)), collapse = ""), "da_test_notice", fixed = TRUE)
    expect_false(grepl("da_test_notice", paste(deparse(omicDaLayout(omicGuiConfig("lipidomics")$da)), collapse = ""), fixed = TRUE))
})

test_that("the notice's tags follow the selector and the tab's contrasts", {
    if (!kit407Has("trxDaTestNoticeTags")) return()
    testthat::local_mocked_bindings(trxDaReadMetadata = function(workflowData) list(
        design_matrix = data.frame(group = rep(c("A", "B"), c(24L, 21L))), slots = list(group_id = "group")),
        trxDaReadFormula = function(workflowData) "~ 0 + group", .package = "MultiScholaR")
    workflowData <- list(contrasts_tbl = data.frame(contrasts = "BvsA = groupB - groupA", friendly_names = "BvsA"))
    expect_match(as.character(trxDaTestNoticeTags(workflowData, "edgeR_QL")), "the app recommends the Wilcoxon rank-sum test", fixed = TRUE)
    # KIT-426: a limma-voom selection never gets the edgeR notice; it gets the one-line recommendation
    expect_false(grepl("can report genes", as.character(trxDaTestNoticeTags(workflowData, "limma_voom")), fixed = TRUE))
    expect_null(trxDaTestNoticeTags(list(contrasts_tbl = NULL), "edgeR_QL"))
})

# ---- the report, the RUV summary and the interactive volcano name and follow the test that ran (second pass, R-01, R-02) ---------

#' A transcriptomics record whose last RUV step recorded the edgeR codes and whose DA ran `da_test` (NULL: no recorded test).
kit407RuvRecord <- function(da_test = NULL) {
    outcomes <- list(ruv_design = "groups_all_features", ruv_method = "RUVs", ruv_k = 2L, ruv_se_method = "edger_contrast",
        ruv_test_method = "edger_qlf")
    list(omic_type = "transcriptomics", steps = list(list(operation = "trx_ruvs", outcomes = outcomes)),
        analyses = list(differential_abundance = list(model = if (!is.null(da_test)) list(model = da_test) else list())))
}

kit407RuvRow <- function(summary, field) summary$rows$value[summary$rows$field == field]

test_that("the RUV summary names the test that ran in its Standard errors and Test rows and in the methods sentence", {
    voom <- workflowRuvDesignSummary(kit407RuvRecord("limma_voom"))
    expect_identical(kit407RuvRow(voom, "Test"), "limma-voom moderated t test")
    expect_match(kit407RuvRow(voom, "Standard errors of the comparisons"), "voom fit", fixed = TRUE)
    expect_match(voom$methods, "limma-voom moderated t test", fixed = TRUE)
    expect_false(grepl("edgeR", voom$methods, fixed = TRUE))
    rank <- workflowRuvDesignSummary(kit407RuvRecord("wilcoxon"))
    expect_identical(kit407RuvRow(rank, "Test"), "Wilcoxon rank-sum test")
    expect_match(kit407RuvRow(rank, "Standard errors of the comparisons"), "not applicable", fixed = TRUE)
    expect_false(grepl("edgeR", rank$methods, fixed = TRUE))
    # the default's, and a record that names no test, are as they were
    for (record in list(kit407RuvRecord("edgeR_QL"), kit407RuvRecord())) {
        default <- workflowRuvDesignSummary(record)
        expect_identical(kit407RuvRow(default, "Test"), "edgeR quasi-likelihood F test")
        expect_identical(kit407RuvRow(default, "Standard errors of the comparisons"), "edgeR, each comparison tested as a contrast of one fit")
    }
})

test_that("the report's Methods sentence names the test that ran, and the default's sentence is the report's earlier text", {
    if (!kit407Has("trxDaReportMethodSentence")) return()
    expect_identical(trxDaReportMethodSentence(list(model = "edgeR_QL")), paste0("Differential expression was tested with the edgeR ",
        "quasi-likelihood F-test: dispersions were estimated with estimateDisp (robust = TRUE), the model was fitted with glmQLFit ",
        "(robust = TRUE), and each contrast was tested with glmQLFTest on that one fit."))
    expect_identical(trxDaReportMethodSentence(list()), trxDaReportMethodSentence(list(model = "edgeR_QL")))
    expect_match(trxDaReportMethodSentence(list(model = "limma_voom")), "limma-voom", fixed = TRUE)
    expect_match(trxDaReportMethodSentence(list(model = "limma_voom")), "moderated t-test", fixed = TRUE)
    expect_false(grepl("edgeR", trxDaReportMethodSentence(list(model = "limma_voom")), fixed = TRUE))
    expect_match(trxDaReportMethodSentence(list(model = "wilcoxon")), "Wilcoxon rank-sum test", fixed = TRUE)
    expect_false(grepl("edgeR", trxDaReportMethodSentence(list(model = "wilcoxon")), fixed = TRUE))
    template <- paste(readLines(system.file("reports/transcriptomics/transcriptomics_report.rmd", package = "MultiScholaR")), collapse = "\n")
    expect_match(template, "trxDaReportMethodSentence(model)", fixed = TRUE)
})

kit407Results <- function(fixture) {
    owner <- fixture$owner
    withWorkflowStateScope(owner, function() {
        manifest <- resolveWorkflowStateValue(owner$.context, owner$.context$snapshot$da_results)
        r <- readWorkflowOmicsDaResults(transcriptomicsDeclarationBinding, owner, manifest)
        r$theObject <- readTrxWorkflowState(owner, manifest$source)
        r
    })
}

test_that("the interactive volcano draws limma-voom with limma's status, and the rank test is refused with a plain notice", {
    skip_if_not_installed("Glimma")
    if (!kit407FitTakesTest()) return()
    captured <- NULL
    testthat::local_mocked_bindings(glimmaVolcano = function(x, ...) {
        captured <<- c(list(x = x), list(...))
        "kit407-page"
    }, .package = "Glimma")
    fixture <- kit407Owner()
    kit407Run(fixture, da_test = "limma_voom")
    results <- kit407Results(fixture)
    assay <- names(results$contrasts_results)[[1L]]
    contrast <- names(results$contrasts_results[[assay]]$results)[[1L]]
    expect_identical(trxVolcanoWidget(results, contrast, assay, da_q_val_thresh = 0.01), "kit407-page")
    expect_s4_class(captured$x, "MArrayLM")
    expect_identical(unname(captured$status), unname(limma::decideTests(captured$x, adjust.method = "BH", p.value = 0.01)[, 1L]))
    expect_match(captured$main, "limma-voom", fixed = TRUE)
    expect_identical(rownames(captured$anno), rownames(captured$x$coefficients))
    # the rank test: a plain notice, nothing drawn
    ranked_fixture <- kit407Owner(per_group = 4L)
    kit407Run(ranked_fixture, da_test = "wilcoxon")
    ranked <- kit407Results(ranked_fixture)
    ranked_assay <- names(ranked$contrasts_results)[[1L]]
    ranked_contrast <- names(ranked$contrasts_results[[ranked_assay]]$results)[[1L]]
    captured <- NULL
    expect_error(trxVolcanoWidget(ranked, ranked_contrast, ranked_assay), "not available for the Wilcoxon rank-sum test", class = "trx_volcano_unavailable")
    expect_null(captured)
})

test_that("the limma-voom interactive volcano is Glimma's own page: colours from the run's FDR, the default's columns, the test in the title", {
    skip_if_not_installed("Glimma")
    if (!kit407FitTakesTest()) return()
    fixture <- kit407Owner()
    kit407Run(fixture, da_test = "limma_voom")
    results <- kit407Results(fixture)
    assay <- names(results$contrasts_results)[[1L]]
    contrast <- names(results$contrasts_results[[assay]]$results)[[1L]]
    top <- results$contrasts_results[[assay]]$results[[contrast]]$top_table
    # at least five calls whatever the fixture's signal (FDR ties do not matter: the fifth is below the threshold)
    threshold <- max(0.05, sort(top$FDR)[[5L]] * (1 + 1e-9))
    widget <- trxVolcanoWidget(results, contrast, assay, da_q_val_thresh = threshold) # no mock
    expect_s3_class(widget, "htmlwidget")
    data <- widget$x$data
    expect_setequal(data$table$gene, rownames(top))
    row <- top[match(data$table$gene, rownames(top)), , drop = FALSE]
    expected <- ifelse(row$FDR < threshold, ifelse(row$logFC > 0, "upReg", "downReg"), "nonDE")
    expect_identical(as.character(data$table$status), expected)
    expect_true(any(expected != "nonDE"))
    expect_identical(data$cols, c("gene", "Gene name", "Adjusted p-value (BH)", "log2 fold change", "-log10 p-value"))
    expect_equal(data$table[["Adjusted p-value (BH)"]], signif(row$FDR, 4))
    expect_identical(data$title, paste(daComparisonTitle(trxParseContrastEntry(contrast)$name), "(limma-voom)"))
})
