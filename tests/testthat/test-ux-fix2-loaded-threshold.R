library(testthat)

# A session load puts the correlation threshold back on the slider only when the filter was applied. A skipped filter is
# saved with 0 (proteomics) or with the slider's value at the run (lipidomics, metabolomics), never applied.

uxtOmics <- function(prefix, history, inputs) {
  workflow <- new.env(parent = emptyenv())
  workflow$state_manager <- list(getHistory = function() as.list(paste0(prefix, "_", history)))
  workflow$session_norm_tab <- list(ruv_inputs = inputs, references = list())
  norm <- new.env(parent = emptyenv())
  shiny::isolate(restoreOmicsNormTabState(workflow, norm, list(binding = list(binding = list(prefix = prefix)))))
  norm
}

test_that("lipid and metabolite load: the threshold comes back only after an applied filter", {
  for (prefix in c("lipid", "metab")) {
    held <- list(ruv_mode = "skip", min_pearson_correlation_threshold = 0.3)
    skipped <- uxtOmics(prefix, c("normalized", "ruv_corrected", "norm_complete"), held)
    expect_identical(skipped$ruv_restore$values$min_pearson_correlation_threshold, 0.5, info = prefix)
    expect_identical(skipped$ruv_restore$values$ruv_mode, "skip", info = prefix)
    # what a second export writes is what was saved
    expect_identical(skipped$ruv_run_inputs, held, info = prefix)
    zero <- list(min_pearson_correlation_threshold = 0)
    applied <- uxtOmics(prefix, c("normalized", "ruv_corrected", "correlation_filtered"), zero)
    expect_identical(applied$ruv_restore$values$min_pearson_correlation_threshold, 0, info = prefix)
    # a session that kept no options (an earlier version's) still puts nothing back
    expect_null(uxtOmics(prefix, c("normalized", "norm_complete"), NULL)$ruv_restore, info = prefix)
  }
})

uxtProt <- function(metadata, config) {
  testthat::local_mocked_bindings(withDIAStateScope = function(manager, code) code(),
    resolveDIAStateValue = function(context, reference) metadata,
    getDIAStateReference = function(manager, state = NULL) state,
    diaStateHistory = function(manager) c("protein_replicate_filtered", "normalized", "correlation_filtered"),
    readDIAStateMetadata = function(manager, reference = NULL) list(config = config),
    protNormRuvFailed = function(workflowData) FALSE,
    noticeProtNormScaleNoLongerOffered = function(...) invisible(FALSE))
  workflow <- new.env(parent = emptyenv())
  workflow$state_manager <- list(.context = list(native_metadata_reference = "saved"))
  norm <- new.env(parent = emptyenv())
  norm$plot_refresh_trigger <- 0L
  restoreProtNormTabState(NULL, workflow, norm)
  norm
}

test_that("proteomics load: a skipped filter and a threshold of 0 are told apart, in earlier sessions too", {
  skipped <- list(min_pearson_correlation_threshold = 0, skipped = TRUE)
  # as 6fec0c6c saved it: the threshold 0 and no options of the tab
  earlier <- uxtProt(list(correlation_threshold = 0), skipped)
  expect_identical(earlier$ruv_restore$values$min_pearson_correlation_threshold, 0.5)
  expect_identical(earlier$correlation_threshold, 0)
  held <- list(ruv_mode = "skip", min_pearson_correlation_threshold = 0.3)
  now <- uxtProt(list(correlation_threshold = 0, ruv_run_inputs = held), skipped)
  expect_identical(now$ruv_restore$values$min_pearson_correlation_threshold, 0.5)
  expect_identical(now$ruv_run_inputs, held)
  applied <- uxtProt(list(correlation_threshold = 0), list(min_pearson_correlation_threshold = 0))
  expect_identical(applied$ruv_restore$values$min_pearson_correlation_threshold, 0)
})
