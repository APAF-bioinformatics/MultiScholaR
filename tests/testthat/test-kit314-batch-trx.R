# KIT-314 Part B, transcriptomics: the two batch designs on the declared `trx_ruv_grid` variant that carries `ruv_batch_column`.
# The batch is the design's `batch` column, carried in the edgeR model as a fixed term after the factors, never as a W_ column;
# the limit on k counts rank([groups, batch]). Counts hold no missing value (`validateTrxCounts` refuses NA), so the
# per-feature "batch not estimable for this feature" rule of the other routes has no case here.

kit314TrxFixture <- function(seed = 20261206L, genes = 150L, per_group = 6L) {
    set.seed(seed)
    n <- 2L * per_group
    counts <- matrix(stats::rnbinom(genes * n, mu = 200, size = 20), genes, n,
        dimnames = list(sprintf("G%04d", seq_len(genes)), sprintf("run_%03d", seq_len(n))))
    design <- data.frame(Run = colnames(counts), group = factor(rep(c("control", "treated"), each = per_group),
        levels = c("control", "treated")), batch = rep(c("b1", "b2"), length.out = n), stringsAsFactors = FALSE)
    list(counts = counts, design = design)
}

test_that("T6 trx: the design choice carries the batch column, k is zero for the batch alone, and an undeclared or aliased batch is refused", {
    x <- kit314TrxFixture()
    alone <- trxChooseRuvDesign(x, list(ruv_design = "batch_in_model"), batch_column = "batch")
    expect_identical(alone$chosen$k, 0L)
    expect_identical(alone$ruv_design$batch_column, "batch")
    expect_false(alone$ruv_design$applied)
    expect_identical(alone$ruv_design$reason, "the design batch_in_model: the batch is in the model, no factors")
    expect_identical(alone$settings$ruv_batch_column, "batch")
    combined <- trxChooseRuvDesign(x, list(ruv_design = "groups_all_features_batch", ruv_k = 1L, ruv_k_rule = "user"), batch_column = "batch")
    expect_identical(combined$chosen$k, 1L)
    expect_identical(combined$ruv_design$method, "RUVs")
    expect_identical(combined$chosen$n_controls, nrow(x$counts))
    expect_identical(trxRuvDesignOutcomes(combined)$ruv_batch_column, "batch")
    undeclared <- x
    undeclared$design$batch <- NULL
    expect_error(trxChooseRuvDesign(undeclared, list(ruv_design = "batch_in_model"), batch_column = "batch"), class = "prot_ruv_batch_not_estimable")
    aliased <- x
    aliased$design$batch <- as.character(aliased$design$group)
    expect_error(trxChooseRuvDesign(aliased, list(ruv_design = "batch_in_model"), batch_column = "batch"), class = "prot_ruv_batch_not_estimable")
    # an earlier design is untouched
    plain <- trxChooseRuvDesign(x, list(ruv_design = "groups_all_features", ruv_k = 1L, ruv_k_rule = "user"))
    # the names of the product are the names 0.9.1 and staging wrote: a NULL-valued batch name would still be a name (N-10)
    earlier_names <- c("id", "method", "control_rule", "unmatched", "list_sha256", "k", "k_rule", "applied", "reason", "test_form")
    expect_identical(names(plain$ruv_design), earlier_names)
    expect_identical(names(plain$ruv_design), setdiff(names(plain$ruv_design), c("batch_column", "batch_levels")))
    first_pass <- suppressWarnings(suppressMessages(trxChooseRuvDesign(x, list(ruv_design = "first_pass_nulls", ruv_k = 1L, ruv_k_rule = "user"))))
    expect_identical(names(first_pass$ruv_design), earlier_names)
    expect_false("ruv_batch_column" %in% names(first_pass$settings))
    expect_identical(names(alone$ruv_design), c(earlier_names, "batch_column", "batch_levels"))
    expect_true(is.na(trxRuvDesignOutcomes(plain)$ruv_batch_column))
    expect_identical(names(trxCanonicalRuvDesignParameters(list(ruv_design = "batch_in_model"))), trxRuvDesignParameterNames)
    expect_identical(trxCanonicalRuvDesignParameters(list(ruv_design = "batch_in_model", ruv_batch_column = "batch"))$ruv_batch_column, "batch")
})

test_that("T6 trx: the factors are limited by n - rank([groups, batch]) - 1 with the same refusal class", {
    skip_if_not_installed("RUVSeq")
    skip_if_not_installed("EDASeq")
    x <- kit314TrxFixture()
    log_cpm <- log2(sweep(x$counts, 2L, colSums(x$counts), "/") * 1e6 + 1)
    genes <- rownames(x$counts)
    done <- suppressWarnings(suppressMessages(trxRuvFactors(x$counts, log_cpm, x$design, genes, 1L, "RUVs", batch_column = "batch")))
    expect_identical(names(done$W), "W_1")
    expect_true("batch" %in% names(done$pdata))
    expect_error(trxRuvFactors(x$counts, log_cpm, x$design, genes, 9L, "RUVs", batch_column = "batch"), class = "ruv_k_above_limit")
    # without the batch the same k is within the limit (n - groups - 1 = 9): not refused for that reason
    expect_false(inherits(tryCatch(suppressWarnings(suppressMessages(trxRuvFactors(x$counts, log_cpm, x$design, genes, 9L, "RUVs"))),
        error = function(e) e), "ruv_k_above_limit"))
})

test_that("T6 trx: the differential abundance formula carries the batch after the factors only when the state declares it", {
    design <- data.frame(Run = c("a", "b"), group = c("x", "y"), batch = c("b1", "b2"), W_1 = c(0.1, -0.1), stringsAsFactors = FALSE)
    expect_identical(trxDaFormula(design), "~ 0 + group + W_1")
    expect_identical(trxDaFormula(design, "batch"), "~ 0 + group + W_1 + batch")
    expect_identical(trxDaFormula(design[, c("Run", "group", "batch")]), "~ 0 + group")
    expect_identical(trxDaFormula(design[, c("Run", "group", "batch")], "batch"), "~ 0 + group + batch")
    expect_error(trxDaFormula(design[, c("Run", "group")], "batch"), class = "trx_da_rank_deficient")
})

test_that("T6 trx: the edgeR fit takes the batch term", {
    skip_if_not_installed("edgeR")
    x <- kit314TrxFixture()
    pdata <- data.frame(x$design, row.names = x$design$Run)
    fit <- suppressWarnings(suppressMessages(trxDaFit(x$counts, pdata, "~ 0 + group + batch")))
    expect_true("batchb2" %in% colnames(fit$design))
    expect_identical(ncol(fit$design), 3L)
})

test_that("T6 trx: the request selects the variant that declares ruv_batch_column for the two batch designs only", {
    entry <- workflowOperationEntry("trx_ruv_grid")
    chosen <- function(design, ...) workflowRequestOperation(NULL, entry, NULL, c(list(logcpm = "x", ruv_design = design), list(...)))$declaration$parameters
    expect_true("ruv_batch_column" %in% chosen("batch_in_model", ruv_batch_column = "batch"))
    expect_true("ruv_batch_column" %in% chosen("groups_all_features_batch", ruv_batch_column = "batch"))
    expect_false("ruv_batch_column" %in% chosen("groups_all_features"))
    expect_false("ruv_batch_column" %in% chosen("none"))
    expect_false("ruv_batch_column" %in% trxRuvGridOperation(transcriptomicsDeclarationBinding, "declared")$parameters)
    expect_false("ruv_batch_column" %in% trxRuvGridOperation(transcriptomicsDeclarationBinding)$parameters)
    expect_true(all(c("batch_in_model", "groups_all_features_batch") %in% TRX_RUV_DESIGNS))
})

test_that("T6 trx: DA method codes, and counts hold no missing value, so no feature is lost to the batch", {
    expect_identical(ruvDesignDaMethods("edger_qlf_batch")[["test"]], "edger_qlf")
    expect_identical(ruvDesignDaMethods("edger_qlf_factors_batch_in_model")[["se"]], "edger_contrast")
    x <- kit314TrxFixture()
    withNA <- x$counts
    withNA[1L, 1L] <- NA
    expect_error(validateTrxCounts(withNA), class = "trx_counts_na")
    model <- stats::model.matrix(~ 0 + group + batch, x$design)
    contrasts <- limma::makeContrasts(contrasts = "grouptreated-groupcontrol", levels = colnames(model))
    expect_identical(ruvBatchInestimableFeatures(x$counts, model, contrasts, "batchb2"), character())
})
