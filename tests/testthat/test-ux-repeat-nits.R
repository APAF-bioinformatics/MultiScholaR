# The smaller findings of the fault-injection audit of 27 December 2026.

test_that("a figure or diagnostics step that fails says its figures, not its result, were not saved", {
  lost <- "the step stopped. Its result was not saved. Press the button again."
  for (operation in c("lipid_qc_figures", "metab_qc_figures", "trx_qc_figures", "normalization-qc-figures",
    "trx_composite_figure", "metab_final_pca", "lipid_ruv_diagnostics", "normalization-ruv-diagnostics")) {
    expect_identical(workflowManagedFiguresFailureText(operation, lost),
      "the step stopped. Its figures were not saved. Press the button again.", info = operation)
  }
  for (operation in c("lipid_normalization", "normalization-ruv", "trx_da_publication")) {
    expect_identical(workflowManagedFiguresFailureText(operation, lost), lost, info = operation)
  }
})

# A worker press whose saved result is committed and whose completion then fails.
uxnFail <- function(make, mode, button, broken, done) {
  fixture <- make(parent.frame())
  probe <- new.env()
  log <- new.env(parent = emptyenv())
  protNormW3Notices(log, fixture$root, env = parent.frame())
  protNormW3Managed(fixture, probe, env = parent.frame())
  click <- protNormW3Clicker()
  seen <- new.env(parent = emptyenv())
  # The mock below ends with this call, not with the server's frame, so that it cannot reach another test.
  frame <- environment()
  protNormCoreQuiet(utils::capture.output(shiny::testServer(mod_prot_norm_server, args = list(
    workflow_data = fixture$workflow, experiment_paths = fixture$paths, omic_type = "proteomics", experiment_label = "core"), {
    answered <- function() {
      session$flushReact()
      for (i in seq_len(40L)) session$elapse(100)
    }
    do.call(session$setInputs, protNormW3Inputs(mode))
    for (name in c("run_normalization", if (identical(button, "apply_ruv_covariates")) "apply_correlation_filter")) {
      click(name)(session)
      answered()
    }
    fixture$workflow$tab_status <- if (is.null(done)) shiny::isolate(fixture$workflow$tab_status) else done
    seen$before <- fixture$manager$current_state
    seen$count <- length(log$notes)
    do.call(testthat::local_mocked_bindings, c(stats::setNames(list(function(...) stop("uxn boom")), broken),
      list(.package = "MultiScholaR", .env = frame)))
    click(button)(session)
    answered()
  })))
  list(before = seen$before, head = fixture$manager$current_state, status = shiny::isolate(fixture$workflow$tab_status),
    notes = paste(utils::tail(log$notes, -seen$count), collapse = " | "))
}

uxnDone <- list(quality_control = "complete", normalization = "complete", differential_expression = "complete",
  enrichment_analysis = "complete", session_summary = "complete")

test_that("a correlation filter that moved the table and then failed sets the finished later steps back", {
  skip_if_not(workflowOwnerCapable())
  result <- uxnFail(protNormCoreOwner, "skip", "apply_correlation_filter", "completeProtNormCorrelationWorkflow", uxnDone)
  info <- result$notes
  expect_identical(result$head, "correlation_filtered", info = info)
  expect_identical(result$status$normalization, "pending", info = info)
  expect_identical(result$status$differential_expression, "pending", info = info)
  expect_false(identical(result$status$enrichment_analysis, "complete"), info = info)
  expect_match(result$notes, "The correlation filter did not finish", info = info)
})

for (done in list(NULL, uxnDone)) local({
  done <- done
  test_that(paste("RUV-III covariates saved and then a failure keep the Normalisation mark,",
    if (is.null(done)) "on a first run" else "after finished later steps"), {
    skip_if_not(workflowOwnerCapable())
    result <- uxnFail(protNormW1LimpaOwner, "covariates", "apply_ruv_covariates", "finishProtNormRuvCovariates", done)
    info <- result$notes
    expect_identical(result$head, "ruv_covariates", info = info)
    expect_identical(result$status$normalization, "complete", info = info)
    expect_identical(result$status$differential_expression, "pending", info = info)
    if (!is.null(done)) expect_false(identical(result$status$enrichment_analysis, "complete"), info = info)
    expect_no_match(result$notes, "run Normalisation", info = info)
  })
})
