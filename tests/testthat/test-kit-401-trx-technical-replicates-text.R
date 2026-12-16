# KIT-401 (DRAFT wording): what the app does with technical replicates in transcriptomics, said on screen. Text only.

kit401Html <- function(tag) as.character(htmltools::renderTags(tag)$html)

test_that("KIT-401 the transcriptomics Technical Replicates tab explains the two kinds of replicate", {
    html <- kit401Html(mod_omic_design_builder_ui("builder", omicGuiConfig("transcriptomics")))
    expect_match(html, "RNA-seq has two kinds of technical replicate", fixed = TRUE)
    expect_match(html, "same library sequenced on more than one lane or run", fixed = TRUE)
    expect_match(html, "the test would count them as independent samples", fixed = TRUE)
    # Plain wording: no file path or code reference reaches the screen.
    expect_false(grepl("R/utils|\\.R:[0-9]", html))
    expect_identical(lengths(regmatches(html, gregexpr("RNA-seq has two kinds", html, fixed = TRUE))), 1L)
})

test_that("KIT-401 the other omics' Technical Replicates tab has no such paragraph", {
    for (omic in c("lipidomics", "metabolomics")) {
        html <- kit401Html(mod_omic_design_builder_ui("builder", omicGuiConfig(omic)))
        expect_false(grepl("RNA-seq has two kinds", html, fixed = TRUE), info = omic)
        expect_null(omicGuiConfig(omic)$design$tech_rep_note, info = omic)
    }
    expect_false(grepl("RNA-seq has two kinds", kit401Html(omicsDesignBuilderTabs(shiny::NS("x"))), fixed = TRUE))
})

test_that("KIT-401 the disabled RUV row of transcriptomics gives the new reason, once, and stays disabled", {
    design <- omicGuiConfig("transcriptomics")$norm$ruv_design
    table <- design$tables[[1L]]
    option <- Filter(\(x) identical(x$id, "technical_replicates"), table$options)[[1L]]
    expect_identical(option$status, "unavailable")
    expect_false(grepl("^not available", option$unavailable, ignore.case = TRUE))
    expect_match(option$unavailable, "^in this version the technical replicates", perl = TRUE)
    expect_false(grepl("edgeR User's Guide", option$unavailable, fixed = TRUE))
    html <- kit401Html(omicNormRuvOptionTag(option, omicNormRuvShownTiers(design)))
    expect_identical(lengths(regmatches(html, gregexpr("Not available:", html, fixed = TRUE))), 1L)
    expect_match(html, "Not available: in this version the technical replicates", fixed = TRUE)
})
