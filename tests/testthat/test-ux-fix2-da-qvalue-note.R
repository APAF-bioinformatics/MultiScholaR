# G1-26: a q-value column that holds Benjamini-Hochberg values is said so beside the table and in the saved file.

g126Long <- function() data.frame(metabolite_id = c("a", "b", "c"), assay = c("LCMS_Pos", "LCMS_Neg", "LCMS_Pos"),
    comparison = "groupB-groupA", friendly_name = "B_vs_A", logFC = 1, fdr_qvalue = 0.1, fdr_value_bh = 0.1)

test_that("G1-26: the download notes the rows whose q-values are Benjamini-Hochberg values", {
    results <- list(da_metabolites_long = g126Long(), qvalue_warnings = list(LCMS_Pos = list("groupB-groupA" = TRUE)))
    out <- omicDaDownloadData(results, "da_metabolites_long")
    expect_identical(names(out)[match("fdr_qvalue", names(out)) + 1L], "q_value_note")
    expect_identical(out$q_value_note != "", c(TRUE, FALSE, TRUE))
    expect_match(out$q_value_note[[1L]], "Benjamini-Hochberg")
    # without a fallback the file is as before
    expect_identical(omicDaDownloadData(list(da_metabolites_long = g126Long()), "da_metabolites_long"), g126Long())
})

test_that("G1-26: the sentence beside the table names the assay and the comparison", {
    expect_identical(daQvalueRepeatText("B_vs_A", "LCMS_Pos"),
        "Storey's q-value could not be calculated for B_vs_A in LCMS_Pos, so the q-value column repeats the Benjamini-Hochberg values.")
    expect_null(daQvalueRepeatText(character(), character()))
})
