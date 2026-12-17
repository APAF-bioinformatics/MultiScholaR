# KIT-443 PRE-2 (C1, C4): the pairing table inside integrationResults. The model is the stored reference returned by a stand-in
# trainer on the tier-1 corpus (as test-integration-results.R); the batch is declared in memory on the imported object.
#   - a batch column with no non-empty value (the GUI's default) is not a declared batch: no pairing table;
#   - with a batch declared and a layout of 10 media of 2 samples, one per batch (2 batches: 2^9 = 512 arrangements) the table is
#     computed; with the model's remove_before_training = group_means_and_batch it is not_tested with the DRAFT reason.

k443rData <- function() normalizePath(testthat::test_path("..", "testdata", "integration"), mustWork = FALSE)
k443rOmics <- c("lipidomics", "metabolomics", "proteomics", "transcriptomics")
k443rStored <- function(name) utils::read.delim(file.path(k443rData(), "mofa_reference", paste0(name, ".tsv")),
    check.names = FALSE, stringsAsFactors = FALSE)

k443rTrainer <- function() {
    function(views, options) {
        factors <- k443rStored("factors")
        f <- as.matrix(factors[-1L])
        rownames(f) <- factors$biological_sample
        f <- f[colnames(views[[1L]]), , drop = FALSE]
        w <- k443rStored("weights")
        weights <- lapply(stats::setNames(names(views), names(views)), function(view) {
            rows <- w[w$view == view, , drop = FALSE]
            m <- as.matrix(rows[-(1:2)])
            rownames(m) <- paste(view, rows$feature_id, sep = ":")
            m[rownames(views[[view]]), , drop = FALSE]
        })
        v <- k443rStored("variance_explained")
        r2 <- matrix(v$r2_percent, nrow = length(unique(v$factor)), dimnames = list(unique(v$factor), unique(v$view)))
        r2 <- r2[, names(views), drop = FALSE]
        list(factors = f, weights = weights, r2_per_factor = r2, r2_total = colSums(r2), elbo = c(-2, -1), iterations = 186L,
            options = options, versions = list(MOFA2 = "stored reference"), messages = character(),
            model_file = list(bytes = as.raw(1:3), sha256 = strrep("d", 64L), size = 3))
    }
}

k443rModel <- function(.local_envir = parent.frame()) {
    testthat::skip_if_not(dir.exists(file.path(k443rData(), "corpus")), "the tier-1 corpus is not present")
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    root <- withr::local_tempdir(.local_envir = .local_envir)
    integration_dir <- file.path(root, "integration")
    source_dir <- file.path(root, "scripts", "integration")
    dir.create(source_dir, recursive = TRUE)
    for (omic in k443rOmics) {
        dir <- file.path(integration_dir, omic)
        dir.create(dir, recursive = TRUE)
        stopifnot(all(file.copy(list.files(file.path(k443rData(), "corpus", omic), full.names = TRUE), dir)))
    }
    manager <- newIntegrationStateOwner(file.path(source_dir, "store"))
    withr::defer(closeWorkflowStateOwner(manager), envir = .local_envir)
    scan <- integrationScanProject(integration_dir)
    integrationCommitImport(manager, integrationImportRequest(scan, scan$views$view))
    run <- runIntegrationModel(manager, trainer = k443rTrainer())
    export <- manager$.context$snapshot$exports$integration_mofa_model
    list(manager = manager, run = run, object = integrationImportedObject(manager), parameters = export$parameters)
}

# The batch (and, when `media`, the medium) of each biological sample declared in memory: the samples in order, pair i = medium
# i of two samples, batches A and B.
k443rDeclare <- function(object, value, batch = TRUE, media = TRUE) {
    kept <- sort(as.character(value$factors$biological_sample), method = "radix")
    stopifnot(length(kept) %% 2L == 0L)
    batch_of <- stats::setNames(rep(c("A", "B"), length(kept) / 2L), kept)
    medium_of <- stats::setNames(sprintf("M%02d", rep(seq_len(length(kept) / 2L), each = 2L)), kept)
    design <- object@design_matrix
    for (i in seq_along(object@inputs)) {
        entry <- object@inputs[[i]]
        samples <- as.data.frame(entry$samples)
        rows <- design[design$omic == entry$omic, , drop = FALSE]
        bio <- rows$biological_sample[match(as.character(samples[[entry$manifest$sample_id_column]]), rows$run)]
        samples$batch <- if (isTRUE(batch)) unname(batch_of[bio]) else NA_character_
        object@inputs[[i]]$samples <- samples
    }
    if (isTRUE(media)) {
        value$samples$group <- unname(medium_of[as.character(value$samples$biological_sample)])
    }
    list(object = object, value = value)
}

test_that("KIT-443 PRE-2 (C1): a batch column with no non-empty value gives no pairing table in the results", {
    fixture <- k443rModel()
    declared <- k443rDeclare(fixture$object, fixture$run$value, batch = FALSE, media = FALSE)
    results <- integrationResults(declared$value, declared$object, manager = fixture$manager, model_parameters = fixture$parameters)
    expect_null(results$pairing_association)
    expect_false(is.null(results$association))
})

test_that("KIT-443 PRE-2 (C4): the declared batch is tested inside integrationResults, and not tested when it was removed before training", {
    fixture <- k443rModel()
    declared <- k443rDeclare(fixture$object, fixture$run$value)
    results <- integrationResults(declared$value, declared$object, manager = fixture$manager, model_parameters = fixture$parameters)
    pairing <- results$pairing_association
    expect_identical(pairing$factor, results$factors)
    expect_identical(pairing$status, rep("tested", length(results$factors)))
    expect_identical(pairing$permutations, rep(512, length(results$factors)))
    expect_identical(pairing$batches, rep(2L, length(results$factors)))
    expect_true(all(c("samples_lacking", "share_lacking_percent") %in% names(pairing)))
    expect_true(all(is.na(pairing$reason)))
    expect_equal(pairing$p_adjusted, stats::p.adjust(pairing$p_value, method = "BH"))
    # The medium table is the one the same model gives without any batch declared (the batch alone changes nothing in it).
    plain <- integrationResults(fixture$run$value, fixture$object, manager = fixture$manager, model_parameters = fixture$parameters)
    batch_only <- k443rDeclare(fixture$object, fixture$run$value, batch = TRUE, media = FALSE)
    with_batch <- integrationResults(batch_only$value, batch_only$object, manager = fixture$manager, model_parameters = fixture$parameters)
    expect_identical(with_batch$association, plain$association)
    expect_identical(with_batch$pairing_association$status, rep("cannot_test", length(results$factors)))
    # Removed before training: no p-value, the DRAFT reason, nothing named.
    removed_parameters <- utils::modifyList(fixture$parameters, list(remove_before_training = "group_means_and_batch"))
    removed <- integrationResults(declared$value, declared$object, manager = fixture$manager, model_parameters = removed_parameters)$pairing_association
    expect_identical(removed$status, rep("not_tested", length(results$factors)))
    expect_true(all(is.na(removed$p_value)))
    expect_false(any(removed$named))
    expect_identical(removed$reason, rep(integrationGuiTexts()[["pairing_removed_before_training"]], length(results$factors)))
})
