# T-4 (approved 2026-12-29): the heading over the RUV stage's figures says what the run did.

test_that("the third stage's heading names no correction that did not run", {
    heading <- function(design, applied = TRUE, route = NA_character_, complete = TRUE) omicNormRuvStageHeading("RUV-Corrected",
        omicNormRuvDesignResult(design, NA, NA, NA, list(all = list(applied = applied)), route = route), complete)
    expect_identical(heading("groups_all_features"), "RUV-Corrected")
    expect_identical(heading("groups_all_features", applied = FALSE), "No RUV applied")
    expect_identical(heading("none"), "No RUV applied")
    expect_identical(heading("groups_all_features", route = "dia_limpa"),
        "With RUV factors in the model\nValues shown: adjusted for quality control only")
    expect_identical(omicNormRuvStageHeading("With RUV factors in the model",
        omicNormRuvDesignResult("groups_all_features", NA, NA, NA, list(all = list(applied = TRUE))), TRUE),
        "With RUV factors in the model\nValues shown: corrected for display only")
    expect_identical(heading("groups_all_features", complete = FALSE), "RUV step")
    expect_identical(omicNormRuvStageHeading("RUV-Corrected", NULL, TRUE), "RUV step")
})

test_that("each figure tab's third heading is filled by the server", {
    html <- as.character(omicNormStageRows(shiny::NS("x"), "pca", c("a", "b", "c"), 1:2, assayLabels = FALSE))
    expect_match(paste(html, collapse = ""), "x-ruv_stage_heading_pca_2", fixed = TRUE)
})
