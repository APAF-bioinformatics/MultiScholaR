# A per cent sign in an assay's name, saved with the corrected values: the record is saved and both methods texts are
# written; a short text that cannot be written never stops the save. Setup: helper-integration-record.R.

test_that("the record is saved when an assay's name holds a per cent sign, and when the short text fails", {
    project <- intRecProject()
    assay <- "LCMS 50% ACN"
    for (omic in intRecOmics) intRecRewrite(file.path(project$paths$integration_dir, omic), correction = list(
        state = "ruv_corrected", method = "RUVIII_C_Varying", replicate_structure = "group", grouping_variable = "group",
        k = 2L, views = list(list(assay = assay, applied = TRUE, k = 2L))))
    journey <- intRecJourney(project, model_inputs = list(param_input_matrix = "ruv_corrected"))
    expect_identical(shiny::isolate(journey$bus$tab_status$integration_record), "complete")
    saved <- integrationWriteRecordBundle(journey$manager, file.path(project$root, "percent"), renderFn = intRecRender)
    expect_match(saved$methods, assay, fixed = TRUE)
    texts <- integrationRecordTexts()
    expect_false(is.na(saved$methods_short))
    expect_match(saved$methods_short, sub("%s.*$", "", texts[["short_values_corrected"]]), fixed = TRUE)
    testthat::local_mocked_bindings(.package = "MultiScholaR", integrationMethodsShort = function(...) stop("no short text"))
    without <- integrationWriteRecordBundle(journey$manager, file.path(project$root, "without"), renderFn = intRecRender)
    expect_identical(without$methods_short, NA_character_)
    expect_true(all(file.exists(without$files)))
})
