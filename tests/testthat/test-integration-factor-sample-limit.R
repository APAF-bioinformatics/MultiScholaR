# VAL-1214: MOFA2's warning that the number of factors is high for the number of samples is shown on the Model tab
# before training, from MOFA2's own condition (MOFA2 1.22.0, prepare_mofa.R: warn when samples < 4 * factors; the most
# it advises is floor(samples / 4)), and kept in the record's advisories.

test_that("the condition is MOFA2's: warn below four samples per factor, name floor(samples / 4)", {
    twelve <- integrationFactorSampleLimit(12L, 5L)
    expect_identical(twelve, list(samples = 12L, factors = 5L, limit = 3L))
    # MOFA2 does not warn at exactly four samples per factor, and warns one sample below it.
    expect_null(integrationFactorSampleLimit(20L, 5L))
    expect_identical(integrationFactorSampleLimit(19L, 5L)$limit, 4L)
    expect_null(integrationFactorSampleLimit(12L, 3L))
    expect_identical(integrationFactorSampleLimit(12L, 4L)$limit, 3L)
    expect_null(integrationFactorSampleLimit(NA, 5L))
    expect_null(integrationFactorSampleLimit(12L, NULL))
})

test_that("the notice states the factors, the samples and MOFA2's limit, and leaves training possible", {
    texts <- integrationGuiTexts()
    sentence <- sprintf(texts[["factors_many_for_samples"]], 5L, 12L, 3L)
    expect_match(sentence, "5 factors", fixed = TRUE)
    expect_match(sentence, "12 biological samples", fixed = TRUE)
    expect_match(sentence, "about 3", fixed = TRUE)
    expect_match(sentence, "still train", fixed = TRUE)
})

intFactorNoticeHtml <- function(samples, factors) {
    spec <- integrationMofaParameterSpec()
    method <- setdiff(names(spec), INTEGRATION_GUI_MATCHING_PARAMETERS)
    bus <- shiny::reactiveValues(integration_alignment = list(samples = data.frame(biological_sample = sprintf("S%02d", seq_len(samples)))),
        integration_model = NULL, tab_status = list())
    html <- NULL
    shiny::testServer(mod_integration_model_server, args = list(workflow_data = bus, paths = list(), probe = function() list(available = TRUE)), {
        defaults <- lapply(stats::setNames(method, method), function(name) spec[[name]]$default)
        defaults$num_factors <- factors
        do.call(session$setInputs, stats::setNames(defaults, paste0("param_", method)))
        html <<- as.character(output$factors_notice$html %||% "")
    })
    html
}

test_that("the Model tab shows the notice with 12 samples and 5 factors, and none where MOFA2 would not warn", {
    shown <- intFactorNoticeHtml(12L, 5L)
    expect_match(shown, "alert-warning", fixed = TRUE)
    expect_match(shown, "5 factors", fixed = TRUE)
    expect_match(shown, "12 biological samples", fixed = TRUE)
    expect_match(shown, "about 3", fixed = TRUE)
    expect_false(grepl("alert", intFactorNoticeHtml(12L, 3L), fixed = TRUE))
    expect_false(grepl("alert", intFactorNoticeHtml(20L, 5L), fixed = TRUE))
})
