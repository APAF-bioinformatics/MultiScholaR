# The result card says when the design's comparisons are no longer those the results were made from.

.uxl_da <- function() list(texts = c(title = "Differential abundance analysis"))

test_that("proteomics compares the saved result's comparisons with the design's", {
  saved <- function(present, results) MultiScholaR:::omicDaComparisonsChangedText(list(da_results_list = results),
    list(contrasts_tbl = present), .uxl_da())
  tbl <- function(x) data.frame(contrasts = x)
  # the saved result holds the run's table as the run normalised it
  results <- list(schema = "dia.da_results.v1",
    contrasts = MultiScholaR:::normaliseProtDaContrastsTable(tbl("groupKO-groupWT")))
  expect_null(saved(tbl("groupKO-groupWT"), results))
  expect_match(saved(tbl("groupWT-groupKO"), results), "were changed on the Design step", fixed = TRUE)
  expect_match(saved(tbl(c("groupKO-groupWT", "groupKO-groupXX")), results), "uses the new ones", fixed = TRUE)
  expect_match(saved(NULL, results), "were changed", fixed = TRUE)
  expect_null(saved(NULL, c(results, comparisons_generated = TRUE)))
})
