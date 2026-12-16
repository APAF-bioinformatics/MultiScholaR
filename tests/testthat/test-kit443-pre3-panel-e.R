# KIT-443 PRE-3: the laptop script for Figure 6 panel E (docs/qa/workflow-execution/kit/kit-443/pre3-panel-e.R). The refusals and the
# read-only run on the KIT-436 fixture through a saved and reopened store (a stand-in trainer: MOFA2 is not trained here).

k443Pre3Script <- function() {
    path <- testthat::test_path("..", "..", "docs", "qa", "workflow-execution", "kit", "kit-443", "pre3-panel-e.R")
    testthat::skip_if_not(file.exists(path), "the script is not beside the tests")
    env <- new.env(parent = globalenv())
    sys.source(path, envir = env)
    env
}

# A stand-in for the trainer (test-integration-gui.R's form) with a Factor1 weight that falls with the feature's position.
k443Pre3Trainer <- function(views, options) {
    samples <- colnames(views[[1L]])
    k <- options$num_factors
    labels <- paste0("Factor", seq_len(k))
    list(factors = matrix(seq_len(length(samples) * k) / 10, length(samples), k, dimnames = list(samples, labels)),
        weights = lapply(views, function(v) matrix(rep(rev(seq_len(nrow(v))) / 10, k), nrow(v), k, dimnames = list(rownames(v), labels))),
        r2_per_factor = matrix(1, k, length(views), dimnames = list(labels, names(views))),
        r2_total = stats::setNames(seq_along(views) + 0.25, names(views)), elbo = c(-20, -10, NaN), iterations = 2L,
        options = options, versions = list(MOFA2 = "stand-in"), messages = character(),
        model_file = list(bytes = as.raw(1:3), sha256 = strrep("a", 64L), size = 3))
}

# The app's saved store: the fixture imported and the stand-in model accepted, then closed. Returns the store folder and the
# in-session co-regulation result.
k443Pre3Store <- function(root) {
    build <- function() {
        imported <- k436CoregulationImport(root, env = environment())
        run <- runIntegrationModel(imported$manager, list(), trainer = k443Pre3Trainer)
        export <- imported$manager$.context$snapshot$exports[[INTEGRATION_MODEL_OPERATION]]
        product <- withWorkflowStateScope(imported$manager, function()
            hydrateSavedWorkflowEntity(imported$manager$.context$store, export$reference)$value)
        layers <- integrationCoregulationLayers(imported$manager)
        model <- integrationCoregulationModel(imported$manager, product, current = TRUE)
        list(result = integrationCoregulation(layers, model = model, factor = "Factor1", top_n = 50L),
            weights = digest::digest(lapply(model$weights, function(w) w[order(w$feature_id), , drop = FALSE]), algo = "sha256"))
    }
    built <- build()
    c(list(store = file.path(root, "project")), built)
}

k443Pre3Refusal <- function(env, args) tryCatch(env$kit443Pre3Run(args), kit443_pre3_refusal = identity)

test_that("KIT-443 PRE-3: the refusals fire before anything is written", {
    env <- k443Pre3Script()
    root <- withr::local_tempdir()
    out <- file.path(root, "out")
    e <- k443Pre3Refusal(env, c("--store", file.path(root, "nope"), "--out", out))
    expect_s3_class(e, "kit443_pre3_refusal")
    expect_match(conditionMessage(e), "no saved integration store")
    expect_false(dir.exists(out))
    fake <- file.path(root, "fake")
    dir.create(file.path(fake, ".workflow-entities"), recursive = TRUE)
    writeLines("{}", file.path(fake, ".workflow-entities", "store.json"))
    before <- env$kit443Pre3Hashes(fake)
    e <- k443Pre3Refusal(env, c("--store", fake, "--out", file.path(fake, "results")))
    expect_match(conditionMessage(e), "inside the store")
    e <- k443Pre3Refusal(env, c("--store", file.path(fake, ".workflow-entities"), "--out", fake))
    expect_s3_class(e, "kit443_pre3_refusal")
    for (bad in list(c("--factor", "Factor2"), c("--top-n", "20"), c("--preset", "single"))) {
        e <- k443Pre3Refusal(env, c("--store", fake, "--out", out, bad))
        expect_match(conditionMessage(e), "differ from the declared ones")
    }
    expect_identical(env$kit443Pre3Hashes(fake), before)
    expect_false(dir.exists(out))
    dir.create(out)
    writeLines("x", file.path(out, "a.txt"))
    e <- k443Pre3Refusal(env, c("--store", fake, "--out", out))
    expect_match(conditionMessage(e), "not empty")
})

test_that("KIT-443 PRE-3: a store without a trained model is refused, and the store is untouched", {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    env <- k443Pre3Script()
    root <- withr::local_tempdir()
    build <- function() {
        imported <- k436CoregulationImport(root, env = environment())
        invisible(NULL)
    }
    build()
    store <- file.path(root, "project")
    before <- env$kit443Pre3Hashes(store)
    e <- k443Pre3Refusal(env, c("--store", store, "--out", file.path(root, "out"), "--source", testthat::test_path("..", "..")))
    expect_match(conditionMessage(e), "no trained integration model")
    expect_identical(env$kit443Pre3Hashes(store), before)
    expect_false(dir.exists(file.path(root, "out", "results")))
})

test_that("KIT-443 PRE-3: the saved and reopened store gives the pdf at 177 x 150 mm and its files stay byte-identical", {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    testthat::skip_if_not(isTRUE(capabilities("cairo")) && requireNamespace("Cairo", quietly = TRUE), "the pdf needs Cairo")
    env <- k443Pre3Script()
    root <- withr::local_tempdir()
    saved <- k443Pre3Store(root)
    before <- env$kit443Pre3Hashes(file.path(saved$store, ".workflow-entities"))
    out <- file.path(root, "out")
    run <- env$kit443Pre3Run(c("--store", saved$store, "--out", out, "--source", testthat::test_path("..", "..")))
    expect_true(file.exists(run$pdf))
    page <- env$kit443Pre3PageMm(run$pdf)
    expect_equal(unname(page), c(177, 150), tolerance = 0.005)
    expect_identical(env$kit443Pre3Hashes(file.path(saved$store, ".workflow-entities")), before)
    expect_identical(run$before, before)
    expect_identical(run$after, before)
    expect_identical(unname(run$record[["store_unchanged"]]), "TRUE")
    # no second training: the weights read from the reopened copy are the saved model's
    expect_identical(unname(run$record[["weights_sha256"]]), saved$weights)
    # the three tables and the legend are written; the cell counts equal the in-session call
    plots <- file.path(out, "results", "coregulation", "plots")
    tables <- file.path(out, "results", "coregulation", "tables")
    expect_true(all(file.exists(file.path(tables, c("coregulation_pairs_double_gene_pdf.tsv", "coregulation_summary_double_gene_pdf.tsv",
        "coregulation_settings_double_gene_pdf.tsv")))))
    expect_true(file.exists(file.path(plots, "coregulation_legend_double_gene_pdf.txt")))
    expect_true(file.exists(file.path(plots, "coregulation_supplement_double_gene_pdf.pdf")))
    summary <- utils::read.delim(file.path(tables, "coregulation_summary_double_gene_pdf.tsv"), stringsAsFactors = FALSE)
    cells <- summary[summary$set == "all" & summary$group == "cells", ]
    expect_identical(as.integer(cells$value), as.integer(saved$result$counts$cells[cells$item]))
    manifest <- utils::read.delim(file.path(out, "pre3-manifest.tsv"), stringsAsFactors = FALSE)
    expect_setequal(unique(manifest$role), c("store_before", "store_after", "output"))
})
