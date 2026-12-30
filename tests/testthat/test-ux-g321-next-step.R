# G3-21: no text says "Proceed"; the next step is named.
test_that("the correlation tab and the line under Run name the next step", {
  html <- as.character(omicNormCorrelationFilterTab(shiny::NS("norm")))
  expect_false(grepl("Proceed|proceed", html))
  bar <- as.character(omicNormActionBar(shiny::NS("norm"), omicGuiConfig("lipidomics")$norm))
  expect_match(bar, "Skip the correlation filter (keep all samples)", fixed = TRUE)
  expect_identical(omicNormNextStepText("lipidomics", FALSE, "cyclicloess", "20 lipids in 6 samples"), paste(
    "Step 1 of 2 done: 20 lipids in 6 samples normalised with Cyclic Loess. Look at the PCA, then apply or skip the correlation",
    "filter."))
  expect_match(omicNormNextStepText("transcriptomics", FALSE), "Differential expression", fixed = TRUE)
})
