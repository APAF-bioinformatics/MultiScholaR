# G4-13 follow-on: the closed RUV section reads "Now: <label>. Change" with no space before the full stop.

test_that("nothing stands between the selected approach and its full stop", {
    for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
        html <- as.character(omicNormRuvDesignSection(shiny::NS("norm"), omicGuiConfig(omic)$norm))
        summary <- regmatches(html, regexpr("(?s)<summary>.*?</summary>", html, perl = TRUE))
        expect_match(summary, "(?s)Now:\\s*<strong><span[^>]*></span></strong>\\. ", perl = TRUE, info = omic)
    }
})
