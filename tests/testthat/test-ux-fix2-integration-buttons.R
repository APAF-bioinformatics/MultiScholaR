# UX review G4-18: a long step's button is off from the press until the app is idle again.
library(testthat)

test_that("the Save buttons of Results and Record turn themselves off on a press", {
    results <- as.character(mod_integration_results_ui("r"))
    record <- as.character(mod_integration_record_ui("c"))
    for (html in list(list(results, "r-save"), list(record, "c-save"))) {
        button <- regmatches(html[[1L]][1L], regexpr(sprintf("<button[^>]*id=\"%s\"[^>]*>", html[[2L]]), paste(html[[1L]], collapse = "")))
        expect_match(button, "b.disabled = true", fixed = TRUE)
        expect_match(button, "shiny:idle", fixed = TRUE)
    }
})
