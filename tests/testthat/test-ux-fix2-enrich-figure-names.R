# UX review G5-12: the interactive figures have a name a screen reader can say.
library(testthat)

test_that("the enrichment and co-regulation figures are named and say where their values are", {
    for (html in list(as.character(mod_omic_enrich_ui("e", omicGuiConfig("proteomics")$enrichment)),
        as.character(mod_integration_coregulation_ui("c")))) {
        html <- paste(html, collapse = "")
        expect_match(html, "aria-label=\"Figure: [^\"]*The values are in the table below the figure\\.\"")
    }
})
