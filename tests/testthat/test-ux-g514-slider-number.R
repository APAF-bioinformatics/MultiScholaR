# G5-14: every threshold slider of quality control and normalisation has a number box with a name.
test_that("a slider comes with a number box that can be typed into", {
  html <- as.character(omicSliderWithNumber(shiny::sliderInput("qc-cut", "Cutoff (%)", min = 1, max = 50, value = 5, step = 1)))
  expect_match(html, "data-slider=\"qc-cut\"", fixed = TRUE)
  expect_match(html, "aria-label=\"Cutoff (%)\"", fixed = TRUE)
  expect_match(html, "value=\"5\"", fixed = TRUE)
  tab <- as.character(omicNormFilterSettings(shiny::NS("norm"), omicGuiConfig("lipidomics")$norm))
  expect_match(tab, "data-slider=\"norm-min_pearson_correlation_threshold\"", fixed = TRUE)
  intensity <- as.character(mod_omic_qc_intensity_ui("qc", omicGuiConfig("lipidomics")))
  expect_identical(length(gregexpr("slider-number", intensity, fixed = TRUE)[[1L]]), 4L)
})
