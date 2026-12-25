# G3-09, G3-12, G3-18: no page looks busy or asks for work when nothing is to do.
test_that("an assay row without an assay says nothing and is not looked for", {
  data <- shiny::reactiveValues(assay_names = NULL)
  shiny::testServer(function(input, output, session) {
    render <- omicNormAssayLabelRenderer(data)
    output$one <- render(1L)
    output$two <- render(2L)
  }, {
    expect_identical(output$one, "The plots appear here after the normalisation.")
    expect_identical(output$two, "")
    data$assay_names <- "LCMS_Pos"
    session$flushReact()
    expect_identical(output$one, "Assay: LCMS_Pos")
    expect_identical(output$two, "")
  })
  html <- as.character(omicNormStageRows(shiny::NS("norm"), "pca", c("a", "b", "c"), 1:2))
  expect_match(html, "assay2_label_pca", fixed = TRUE)
  expect_match(html, "data-display-if", fixed = TRUE)
})

test_that("the filtering summary gives real numbers and no brackets", {
  text <- protNormRuvFilteringText(400L, 385L, "cyclicloess", "auto", 3L, 10)
  expect_match(text, "Proteins removed in this step: 15", fixed = TRUE)
  expect_false(grepl("[", text, fixed = TRUE))
  expect_identical(protNormNoRemovalText(385L),
    "No proteins were removed in this step. Proteins going on to the differential analysis: 385.")
  expect_match(protNormRuvNotUsedText(), "No RUV was used in this run", fixed = TRUE)
})
