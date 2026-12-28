# Results that are not saved on disk are never shown as done; and the load message's next step is the step list's.
library(testthat)

test_that("a differential run whose results are not saved is not done on its page, card or next line", {
    why <- "The results of this differential analysis are NOT saved on disk. Saving failed."
    omics <- c(lipidomics = "LIPIDOMICS", metabolomics = "METABOLOMICS", transcriptomics = "TRANSCRIPTOMICS",
        proteomics = "DIA")
    for (omic in names(omics)) {
        da <- omicGuiConfig(omic)$da
        results <- list(significant_counts = list(assay = list(up = 1L, down = 2L)))
        bus <- shiny::reactiveValues(state_update_trigger = 0, tab_status = list(), contrasts_tbl = NULL)
        # a good run, then one whose results could not be saved
        tab <- withDaRunState(shiny::reactiveValues(da_results_list = results, analysis_complete = TRUE))
        shiny::isolate({
            expect_identical(omicDaPageState(tab, bus, NULL), "done", info = omic)
            setDaRunState(tab, "unsaved", why)
            expect_identical(omicDaPageState(tab, bus, NULL), "unsaved", info = omic)
            card <- omicDaCardText("unsaved", tab, bus, da, list())
            expect_identical(card$headline, "Results not saved", info = omic)
            expect_match(card$settings, why, fixed = TRUE, info = omic)
            expect_match(card$settings, if (omic == "proteomics") "from the earlier run" else "on this page only",
                fixed = TRUE, info = omic)
            expect_no_match(paste(card$headline, card$settings), "finished", info = omic)
            key <- if (omic == "proteomics") "differential_expression" else "differential_analysis"
            facts <- list(tab_status = NULL, ruv = FALSE, ruv_failed = FALSE, ruv_open = FALSE, filter_open = FALSE,
                normalised = FALSE, no_samples = FALSE, comparisons = 1L, outdated = character())
            line <- omicNextStep(omic, omics[[omic]], c(facts, list(page = key, state = "refused", variant = "unsaved",
                button = omicDaRunLabel(da))))
            expect_identical(line$text, sprintf(paste("Next: the results are not saved. Read why below, correct it, then",
                "press %s again."), omicDaRunLabel(da)), info = omic)
            expect_no_match(line$text, "Summary and report", fixed = TRUE, info = omic)
        })
    }
})
