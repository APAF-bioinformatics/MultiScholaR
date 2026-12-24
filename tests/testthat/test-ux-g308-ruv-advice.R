# G3-08, G4-13 (S-10): the RUV advice agrees with the default, on every route.
test_that("every row has a word of advice, one row is the default, and no text says 'first option'", {
  withr::local_options(MultiScholaR.ruv_design_panel = NULL)
  for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) {
    tables <- omicGuiConfig(omic)$norm$ruv_design$tables
    for (name in names(tables)) {
      marked <- omicNormRuvMarkTable(tables[[name]], technical = FALSE)
      advice <- vapply(marked$options, \(option) option$advice %||% "", "")
      notes <- vapply(marked$options, \(option) option$note %||% "", "")
      info <- paste(omic, name)
      expect_true(all(nzchar(advice)), info = info)
      expect_identical(sum(advice == "Default"), 1L, info = info)
      expect_identical(sum(grepl("This is the default for your design.", notes, fixed = TRUE)), 1L, info = info)
      expect_false(any(grepl("first option|where the app starts", notes, ignore.case = TRUE)), info = info)
    }
  }
})

test_that("the RUV section is closed to one line and says what applies the choice", {
  withr::local_options(MultiScholaR.ruv_design_panel = NULL)
  norm <- omicGuiConfig("metabolomics")$norm
  html <- as.character(omicNormRuvDesignSection(shiny::NS("norm"), norm))
  expect_match(html, "Optional: remove unwanted variation (RUV). Now:", fixed = TRUE)
  expect_false(grepl("<details[^>]*\\sopen", html))
  expect_match(html, "Choosing alone changes nothing.", fixed = TRUE)
  expect_match(html, ">Advice<", fixed = TRUE)
})
