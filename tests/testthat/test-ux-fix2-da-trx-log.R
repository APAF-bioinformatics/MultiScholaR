# Audit M3: the RNA log does not name RUV when nothing was removed.
test_that("the figures' log lines name RUV only when factors were removed", {
  lines <- function(k) {
    log <- character()
    testthat::local_mocked_bindings(runWorkflowOmicsPublicationInProcess = function(...) invisible(NULL))
    runTrxNormPublicationsInProcess(NULL, NULL, function(line) log <<- c(log, line), list(chosen = list(k = k)))
    log
  }
  expect_false(any(grepl("ruvs", lines(0L), ignore.case = TRUE)))
  expect_true("PCA and RLE (after TMM; no unwanted variation removed) generated" %in% lines(0L))
  expect_true("PCA and RLE (ruvs) generated" %in% lines(2L))
})
