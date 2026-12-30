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

# The page's own outputs: the registrar with the fields each route sets.
headings <- function(fields, assay_slots = 1L) {
    norm <- list(assay_slots = assay_slots, stage_labels = list("Before", "After", "RUV-Corrected"))
    server <- function(id) shiny::moduleServer(id, function(input, output, session) {
        normData <- do.call(shiny::reactiveValues, fields)
        registerOmicNormStageGrid(output, normData, list(), norm, "protein_qc_dir")
    })
    shown <- character()
    shiny::testServer(server, shown <<- vapply(seq_len(assay_slots),
        function(n) output[[sprintf("ruv_stage_heading_pca_%d", n)]], character(1)))
    shown
}

test_that("DIA with limpa's page says what its covariates step did, with and without RUV", {
    result <- function(applied) omicNormRuvDesignResult("groups_all_features", NA, NA, NA,
        list(all = list(applied = applied)), route = "dia_limpa")
    # the route marks its covariates, and never `ruv_complete`
    expect_identical(headings(list(assay_names = "proteins", ruv_complete = FALSE, ruv_covariates_complete = TRUE,
        ruv_design_result = result(TRUE))), "With RUV factors in the model\nValues shown: adjusted for quality control only")
    expect_identical(headings(list(assay_names = "proteins", ruv_complete = FALSE, ruv_covariates_complete = TRUE,
        ruv_design_result = result(FALSE))), "No RUV applied")
    expect_identical(headings(list(assay_names = "proteins", ruv_complete = FALSE)), "RUV step")
})

test_that("each assay's heading says what was done to that assay", {
    result <- omicNormRuvDesignResult("groups_all_features", NA, NA, NA,
        list(positive = list(applied = TRUE, k = 1L), negative = list(applied = FALSE, k = 0L)))
    expect_identical(headings(list(assay_names = c("positive", "negative"), ruv_complete = TRUE,
        ruv_design_result = result), assay_slots = 2L), c("RUV-Corrected", "No RUV applied"))
})

test_that("a reopened session's heading comes from its record", {
    expect_identical(headings(list(assay_names = "proteins", ruv_complete = TRUE, ruv_record_result =
        list(design = "none", assays = list(all = list(applied = FALSE))))), "No RUV applied")
})
