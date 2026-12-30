# T-3 and S-18: one sentence of simulation results stays in view, the rest is under "Details and simulation results".
library(testthat)

test_that("each enrichment note shows one sentence of simulation results, with its least favourable false-call rate", {
    texts <- integrationGuiTexts()
    words <- function(x) sort(strsplit(x, "\\s+")[[1L]])
    # test, kind of data: the figure that has to stay in view
    least <- list(camera = c(genes_proteins = "12.8 %", metabolites = "6.7 %"),
        camera_floor = c(genes_proteins = "12.8 %", metabolites = "6.7 %"),
        permutation = c(genes_proteins = "12.7 %", metabolites = "8.6 %"),
        gsea = c(genes_proteins = "43.0 %", metabolites = "13.5 %"))
    for (test in names(least)) {
        for (kind in names(least[[test]])) {
            omic <- if (kind == "metabolites") "metabolomics" else "proteomics"
            note <- integrationEnrichmentTestNotes(test, 12L, "uncorrected", omic, texts)[[1L]]
            split <- integrationEnrichmentNoteSplit(note, test, omic)
            expect_match(split$shown, least[[test]][[kind]], fixed = TRUE, info = paste(test, kind))
            if (kind == "metabolites" && test %in% c("camera_floor", "permutation")) {
                expect_match(split$shown, "No lipid data were simulated.", fixed = TRUE)
            }
            # nothing of the note is lost: each of its words is in view or under Details
            expect_true(all(words(note) %in% words(paste(split$shown, split$rest))), info = paste(test, kind))
            # one sentence in view reports figures
            sentences <- strsplit(split$shown, "(?<=[.])\\s+(?=[A-Z0-9])", perl = TRUE)[[1L]]
            expect_identical(sum(grepl("[0-9] %", sentences)), 1L, info = paste(test, kind))
        }
    }
})

test_that("the RUV adjustment's help shows its caution and folds the rest", {
    help <- integrationGuiTexts()[["enrich_adjust_ruv_help"]]
    sentences <- strsplit(help, "(?<=[.])\\s+(?=[A-Z0-9])", perl = TRUE)[[1L]]
    caution <- sentences[startsWith(sentences, "Because the unwanted factors are estimated")]
    expect_length(caution, 1L)
    expect_match(caution, "8.1 to 29.6 % of cases", fixed = TRUE)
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

test_that("the frame's next line is made with the facts the integration passes it", {
    shell <- integrationGuiConfig()$shell
    keys <- vapply(shell$tabs, `[[`, character(1), "status_key")
    status <- stats::setNames(as.list(rep("disabled", length(keys))), keys)
    status[[1L]] <- "pending"
    for (stale in c(FALSE, TRUE)) {
        frame <- shiny::isolate(integrationFrameValues("test", list(results_dir = "results"),
            list(tab_status = status, integration_model_stale = stale), shell$tabs[[1L]]$value, shell))
        expect_false(grepl("could not be made", paste(frame$next_step$text, collapse = " "), fixed = TRUE))
    }
})
