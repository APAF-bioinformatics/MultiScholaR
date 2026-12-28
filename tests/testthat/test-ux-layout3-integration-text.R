# T-3 and S-18: one sentence of simulation results stays in view, the rest is under "Details and simulation results".
library(testthat)

test_that("the split keeps the first sentence about the simulations and loses no words", {
    texts <- integrationGuiTexts()
    keys <- grep("^enrich_test_.*_note_", names(texts), value = TRUE)
    expect_gt(length(keys), 0L)
    squeeze <- function(x) sort(strsplit(x, "\\s+")[[1L]])
    for (key in keys) {
        split <- integrationSimulationSplit(texts[[key]])
        expect_identical(squeeze(paste(c(split$shown, split$rest), collapse = " ")), squeeze(texts[[key]]), info = key)
        expect_match(split$shown, "simulat", info = key)
    }
})

test_that("the Model tab shows the short help and folds the simulation text", {
    html <- as.character(htmltools::renderTags(mod_integration_model_ui("integration_model"))$html)
    texts <- integrationLayoutTexts()
    escaped <- function(text) as.character(htmltools::htmlEscape(text))
    for (name in c("input_matrix", "scaling")) {
        full <- escaped(integrationGuiTexts()[[paste0("help_", name)]])
        at <- regexpr(full, html, fixed = TRUE)
        expect_gt(at, 0)
        before <- substring(html, 1L, at)
        expect_match(substring(before, max(gregexpr("<details", before, fixed = TRUE)[[1L]])),
            escaped(texts[["model_support_details"]]), fixed = TRUE)
        expect_match(html, escaped(texts[[paste0("model_help_", name)]]), fixed = TRUE)
    }
    expect_match(html, escaped("Slow is the most exact, fast for a first look."), fixed = TRUE)
})
