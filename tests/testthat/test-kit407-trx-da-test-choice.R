# KIT-407 (VAL-925): the transcriptomics differential test is a choice of the DA step: the edgeR quasi-likelihood F-test
# (default) or limma-voom. The other omics offer no choice (VAL-937).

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
    expect_identical(daTestMethods()[[1L]], "edgeR_QL")
    expect_true("limma_voom" %in% daTestMethods())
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
    expected <- limma::topTable(limma::eBayes(limma::contrasts.fit(limma::lmFit(limma::voom(dge, design), design),
        c(-1, 1))), coef = 1L, number = Inf, sort.by = "P")
    expect_equal(table$PValue, expected$P.Value)
    expect_equal(table$logFC, expected$logFC)
    expect_equal(table$logCPM, expected$AveExpr)
    expect_equal(table$FDR, expected$adj.P.Val)
    expect_true(all(table$FDR >= table$PValue))
    # the default's table is as it was, a different test on the same counts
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
    fixture <- kit407Fixture(seed = 4072L)
    pdata <- fixture$pdata
    pdata$batch <- rep(c("b1", "b2", "b3"), 4L)
    pdata$W_1 <- stats::rnorm(nrow(pdata))
    fit <- trxDaFit(fixture$counts, pdata, "~ 0 + group + W_1 + batch", da_test = "limma_voom")
    table <- trxDaApply(fit, "BvsA = groupB - groupA")$results[[1L]]$top_table
    expect_identical(nrow(table), nrow(fixture$counts))
    expect_false(anyNA(table$PValue))
})

test_that("with no residual degree of freedom both tests return the fold changes and test nothing", {
    skip_if_not_installed("edgeR")
    skip_if_not_installed("limma")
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

test_that("the model record and the model text name the test that was run", {
    expect_identical(trxDaModel(list(formula = "~ 0 + group"))$model, "edgeR_QL")
    expect_identical(trxDaModel(list(formula = "~ 0 + group", da_test = "edgeR_QL"))$model, "edgeR_QL")
    voom <- trxDaModel(list(formula = "~ 0 + group + W_1", da_test = "limma_voom"))
    expect_identical(voom$model, "limma_voom")
    expect_identical(voom$w_columns, "W_1")
    expect_false(grepl("edgeR", paste(unlist(voom), collapse = " ")))
})

test_that("the cache identity names a test other than the default and leaves the default's identity as it was", {
    counts <- matrix(1:12, 3L, 4L, dimnames = list(c("a", "b", "c"), paste0("s", 1:4)))
    design <- data.frame(Run = colnames(counts), group = c("A", "A", "B", "B"))
    software <- list(r = "4.6.1")
    identity <- function(...) newWorkflowOmicsDaFitIdentity(counts, design, "~ 0 + group", "all", software, ...)
    expect_identical(identity(), identity(test = NULL))
    expect_false(identical(identity(), identity(test = "limma_voom")))
    expect_identical(identity(test = "limma_voom"), identity(test = "limma_voom"))
    # the default's identity is the one of before the choice: the layer digest holds the layer alone
    old <- newSavedWorkflowScientificIdentity(
        digest::digest(list(values = counts, feature_order = rownames(counts), sample_order = colnames(counts)), algo = "sha256"),
        digest::digest(list(formula = "~ 0 + group", design = design), algo = "sha256"),
        digest::digest(list(layer = "omics_da_base_fit"), algo = "sha256"),
        digest::digest(list(assay = "all"), algo = "sha256"), software)
    expect_identical(identity(), old)
})

test_that("the parameter is the transcriptomics binding's only (VAL-937): the others' parameters are as they were", {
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

test_that("a record made before the choice names no test and replays as the edgeR quasi-likelihood test", {
    old <- jsonlite::read_json(testthat::test_path("fixtures", "kit314-record-091.json"), simplifyVector = FALSE)
    names_recorded <- vapply(old$analyses$differential_abundance$parameters, function(parameter) parameter$name, "")
    expect_false("da_test" %in% names_recorded)
    settings <- list()
    for (parameter in old$analyses$differential_abundance$parameters) settings[parameter$name] <- list(parameter$value)
    expect_identical(daReplayTest(settings$da_test), "edgeR_QL")
})

test_that("the DA step runs the chosen test, records it, and the fits of the two tests are not shared", {
    skipWithoutTrxDeclReference()
    skip_if_not_installed("limma")
    reference <- trxDeclReference("trx_edge_12")
    fixture <- trxDeclarationsOwner(withr::local_tempdir(), reference$dir)
    withr::defer(closeDIAStateAdapter(fixture$owner))
    owner <- fixture$owner
    testthat::local_mocked_bindings(workflowExecutionBuildIdentity = function() strrep("f", 64),
        finishWorkflowExecutionJob = function(owner, status) {
            owner$job <- NULL
            list(status = status)
        }, .package = "MultiScholaR")
    suppressWarnings(suppressMessages(runTrxReferenceExpressionFilter(owner, list())))
    commitWorkflowOmicsStoreStep(owner, "trx_qc_finalize", "trx_qc_complete", list(), "QC processing complete - ready for normalization")
    suppressWarnings(suppressMessages(runTrxReferenceRuvs(owner, NULL, list(), design_parameters = trxRuvDesignParameters("none"))))
    source <- getWorkflowStateReference(owner)
    run <- function(...) suppressWarnings(suppressMessages(runTrxReferenceDaAnalysis(owner, source,
        list(da_q_val_thresh = 0.05, treat_lfc_cutoff = 1, ...), fixture$workflow$contrasts_tbl)))
    top <- function(da) trxDeclValue(owner, da$manifest$results[[1L]]$products$da_contrast)$assays[[1L]]$results$top_table
    default <- run()
    voom <- run(da_test = "limma_voom")
    expect_identical(default$manifest$parameters$da_test, "edgeR_QL")
    expect_identical(default$manifest$model$model, "edgeR_QL")
    expect_identical(voom$manifest$parameters$da_test, "limma_voom")
    expect_identical(voom$manifest$model$model, "limma_voom")
    expect_true("t" %in% names(top(voom)))
    expect_true("F" %in% names(top(default)))
    expect_false(isTRUE(all.equal(top(voom)$PValue, top(default)$PValue[match(rownames(top(voom)), rownames(top(default)))])))
    fit_of <- function(da) da$manifest$results[[1L]]$assays[[1L]]$fit$entity_id
    expect_false(identical(fit_of(default), fit_of(voom)))
})

# ---- the notice (commit c) ------------------------------------------------------------------------------------------------
kit407Entries <- function(...) trxContrastsTable(c(...))

test_that("the notice appears for a smaller group of 20 and not of 19, per contrast, and only with the default test", {
    entries <- kit407Entries("BvsA = groupB - groupA")
    expect_length(trxDaTestNoticeLines(c(A = 20L, B = 20L), entries, "edgeR_QL"), 1L)
    expect_length(trxDaTestNoticeLines(c(A = 19L, B = 40L), entries, "edgeR_QL"), 0L)
    expect_length(trxDaTestNoticeLines(c(A = 19L, B = 19L), entries, NULL), 0L)
    # a contrast of 30 against 19 shows none
    expect_length(trxDaTestNoticeLines(c(A = 30L, B = 19L), entries, "edgeR_QL"), 0L)
    # limma-voom selected: no notice
    expect_length(trxDaTestNoticeLines(c(A = 30L, B = 30L), entries, "limma_voom"), 0L)
    line <- trxDaTestNoticeLines(c(A = 25L, B = 21L), entries, "edgeR_QL")
    expect_match(line, "\"BvsA\"", fixed = TRUE)
    expect_match(line, "the smaller has 21", fixed = TRUE)
})

test_that("in a design of three groups the notice names only the contrasts that qualify", {
    entries <- kit407Entries("AvsB = groupA - groupB", "AvsC = groupA - groupC", "CvsB = groupC - groupB")
    lines <- trxDaTestNoticeLines(c(A = 25L, B = 22L, C = 12L), entries, "edgeR_QL")
    expect_length(lines, 1L)
    expect_match(lines, "\"AvsB\"", fixed = TRUE)
})

test_that("the notice is a slot of the screen beside the residual degrees of freedom, for transcriptomics only", {
    expect_match(paste(deparse(omicDaLayout(omicGuiConfig("transcriptomics")$da)), collapse = ""), "da_test_notice", fixed = TRUE)
    expect_false(grepl("da_test_notice", paste(deparse(omicDaLayout(omicGuiConfig("lipidomics")$da)), collapse = ""), fixed = TRUE))
})

test_that("the notice's tags follow the selector and the tab's contrasts", {
    testthat::local_mocked_bindings(trxDaReadMetadata = function(workflowData) list(
        design_matrix = data.frame(group = rep(c("A", "B"), c(24L, 21L))), slots = list(group_id = "group")), .package = "MultiScholaR")
    workflowData <- list(contrasts_tbl = data.frame(contrasts = "BvsA = groupB - groupA", friendly_names = "BvsA"))
    expect_match(as.character(trxDaTestNoticeTags(workflowData, "edgeR_QL")), "the smaller has 21", fixed = TRUE)
    expect_null(trxDaTestNoticeTags(workflowData, "limma_voom"))
    expect_null(trxDaTestNoticeTags(list(contrasts_tbl = NULL), "edgeR_QL"))
})
