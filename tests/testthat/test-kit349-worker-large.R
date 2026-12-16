# KIT-349 (F1, VAL-864): the measured worker run at a large study. 200 samples, the same 6 views and 1,100 features per view
# (cap 1,000), slow convergence and five seeds, support check on: the units are folded, so ten refits, each on 180 samples.
# Through the managed worker (plain launcher, production policy, 1,800 s deadline), timed. Declared margin and decision
# rule: tickets/kit/KIT-349.md. Runs only in the MOFA2 lane; skipped everywhere else. A timeout or a failure is a result.

test_that("KIT-349 (F1): the integration step at 200 samples and 6 views through the managed worker, timed", {
    evidence <- Sys.getenv("MULTISCHOLAR_INTEGRATION_EVIDENCE_OUT")
    skip_if(!nzchar(evidence), "the MOFA2 lane's evidence folder is not set")
    skip_if_not(isTRUE(integrationMofaCapability()$available), "MOFA2 and mofapy2 are not available")
    env <- new.env()
    env$kit349_args <- c("large", file.path(evidence, "kit349-worker-large"))
    row <- source(testthat::test_path("..", "testdata", "integration", "kit349_worker_run.R"), local = env)$value
    message(paste(utils::capture.output(print(row)), collapse = "\n"))
    message(sprintf("KIT-349 measured worker run (large): %.1f s wall, %.1f s in the worker, %.1f%% of the %d s deadline; %d refits, %d failed",
        row$wall_seconds, row$worker_seconds, 100 * row$share_of_deadline, row$deadline_seconds, row$support_refits, row$support_failed))
    expect_identical(row$status, "complete")
    expect_identical(row$support_refits, 10L)
    expect_identical(row$support_failed, 0L)
    expect_true(file.exists(file.path(env$out, "factor-mapping.tsv")))  # KIT-363
})
