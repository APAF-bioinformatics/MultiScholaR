# KIT-389: the control-features box on every omic's design tab carries one plain DRAFT line saying what it is, with
# the omic's own feature word. How each test fails on the base: `control_list_what` is absent from omicGuiRuvTexts()
# there (NULL), and the design tab has no such line.

kit389Words <- c(proteomics = "proteins", lipidomics = "lipids", metabolomics = "metabolites", transcriptomics = "genes")

test_that("(KIT-389) every omic's design tab shows the one-line explanation with the right feature word, before the help", {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    for (omic in names(kit389Words)) {
        html <- as.character(htmltools::renderTags(mod_omic_design_ui("d", omicGuiConfig(omic)))$html)
        line <- sprintf(paste("Leave this empty unless you have %s known not to change between your groups (for example",
            "spike-in standards); while a list is entered, RUV on the Normalization tab uses only these."), kit389Words[[omic]])
        expect_match(html, line, fixed = TRUE, info = omic)
        expect_lt(regexpr(line, html, fixed = TRUE)[[1]], regexpr("Genes you list here|you list here are kept", html)[[1]],
            label = paste(omic, "line before the help"))
        expect_match(html, "Control features for RUV (optional)", fixed = TRUE, info = omic)
    }
})

test_that("(KIT-389) the line is a key of omicGuiRuvTexts() and is one sentence-line per omic", {
    for (omic in names(kit389Words)) {
        text <- omicGuiRuvTexts(kit389Words[[omic]])[["control_list_what"]]
        expect_type(text, "character")
        expect_match(text, kit389Words[[omic]], fixed = TRUE, info = omic)
    }
})
