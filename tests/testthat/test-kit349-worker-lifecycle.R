# KIT-349 (A4, VAL-864): lifecycle check of the measured worker run. A small study (8 samples, 2 views, fast convergence)
# through the managed worker (plain launcher, production policy): the step starts, ends, and the model is read back, with
# the leave-out refits counted. Runs only in the MOFA2 lane (its evidence folder is set, MOFA2 and the bundle's Python are
# there); skipped everywhere else.

test_that("KIT-349 (A4): the instrumentation sees the integration step start and finish through the managed worker", {
    evidence <- Sys.getenv("MULTISCHOLAR_INTEGRATION_EVIDENCE_OUT")
    skip_if(!nzchar(evidence), "the MOFA2 lane's evidence folder is not set")
    skip_if_not(isTRUE(integrationMofaCapability()$available), "MOFA2 and mofapy2 are not available")
    env <- new.env()
    env$kit349_args <- c("lifecycle", file.path(evidence, "kit349-worker-lifecycle"))
    row <- source(testthat::test_path("..", "testdata", "integration", "kit349_worker_run.R"), local = env)$value
    message(paste(utils::capture.output(print(row)), collapse = "\n"))
    expect_identical(row$status, "complete")
    expect_true(row$model_read)
    expect_identical(row$support_refits, row$samples)
    expect_identical(row$support_failed, 0L)
    expect_true(is.finite(row$wall_seconds) && row$wall_seconds > 0)
    # KIT-363: known answer for the mapping. The group score (planted, indexed by `biological`) matches a trained factor at
    # |r| >= 0.95; the same factors with their sample identifiers shuffled must not match it.
    expect_true(file.exists(file.path(env$out, "factor-mapping.tsv")))
    expect_true(file.exists(file.path(env$out, "input-hashes.tsv")))
    trained <- as.matrix(env$value$factors[setdiff(names(env$value$factors), "biological_sample")])
    rownames(trained) <- env$value$factors$biological_sample
    aligned <- env$matchFactorsToScores(env$planted, trained, 0.95)
    message("KIT-363 lifecycle |r| of the group score: ", paste(round(aligned$r["group", ], 4), collapse = ", "))
    expect_true(aligned$table$matched[aligned$table$score == "group"])
    shuffled <- trained
    rownames(shuffled) <- rownames(trained)[c(2L, 5L, 1L, 7L, 3L, 8L, 4L, 6L)]
    misaligned <- env$matchFactorsToScores(env$planted, shuffled, 0.95)
    expect_false(misaligned$table$matched[misaligned$table$score == "group"])
})
