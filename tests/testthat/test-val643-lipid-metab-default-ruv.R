# VAL-643 (3): lipidomics and metabolomics pre-select groups_all_features in the RUV design list, as proteomics and
# transcriptomics do (VAL-559); every other option stays offered. Fails on the base (pre-selection `none`).
library(testthat)

test_that("VAL-643 T1: lipid and metab pre-select groups_all_features and still offer every other option", {
    withr::local_options(list(MultiScholaR.ruv_design_panel = NULL))
    for (omic in c("lipidomics", "metabolomics")) {
        table <- omicNormRuvRunTable(omic)
        ids <- vapply(table$options, `[[`, "", "id")
        expect_identical(table$selected, "groups_all_features", info = omic)
        expect_identical(omicNormRuvMarkTable(table, technical = FALSE)$selected, "groups_all_features", info = omic)
        expect_identical(omicNormRuvMarkTable(table, technical = TRUE)$selected, "technical_replicates", info = omic)
        expect_true(all(c("technical_replicates", "supplied_controls", "first_pass_nulls", "legacy", "none") %in% ids), info = omic)
        ui <- if (identical(omic, "lipidomics")) mod_lipid_norm_ui("norm") else mod_metab_norm_ui("norm")
        expect_identical(omicsUiInputDefaults(ui)[["norm-ruv_design"]], "groups_all_features", info = omic)
        # VAL-643 follow-up: the Recommended label is shown for groups_all_features, as in proteomics and transcriptomics
        expect_null(omicGuiConfig(omic)$norm$ruv_design$hidden_tier_labels, info = omic)
        html <- as.character(htmltools::renderTags(ui)$html)
        expect_true(grepl("ruv-design-tier-recommended", html, fixed = TRUE), info = omic)
    }
})
