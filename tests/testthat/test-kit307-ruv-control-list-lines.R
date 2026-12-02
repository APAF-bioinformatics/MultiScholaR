# KIT-307 (VAL-523): the typed RUV control list is one identifier per line. Failing-first on the base: every row
# below reads the list through omicNormRuvDesignChoice(), which the base already has, so a base failure is by value.

controlListInput <- function(text) {
    list(ruv_design = "supplied_controls", ruv_k_rule = "num_sv_be", ruv_k_user = NA, ruv_k_seed = 7, ruv_control_list = text)
}

controlListIds <- function(text, omic = "metabolomics") {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    omicNormRuvDesignChoice(controlListInput(text), omicNormRuvRunTable(omic))$ruv_control_ids
}

test_that("(KIT-307 T1) an identifier that holds a space survives", {
    expect_identical(controlListIds("Taurocholic acid"), "Taurocholic acid")
    expect_identical(controlListIds("Taurocholic acid\nGlycocholic acid"), c("Taurocholic acid", "Glycocholic acid"))
})

test_that("(KIT-307 T2) a mixed list keeps every line, commas and semicolons stay in the identifier", {
    expect_identical(controlListIds("Taurocholic acid\nPC 34:1\nL-alanine, free\nMet;Ox\nglucose"),
        c("Taurocholic acid", "PC 34:1", "L-alanine, free", "Met;Ox", "glucose"))
})

test_that("(KIT-307 T3) empty and white-space lines are dropped, each line is trimmed, all line breaks split", {
    expect_identical(controlListIds("  A b  \n\n \t \n C\r\nD\rE \n"), c("A b", "C", "D", "E"))
    expect_identical(controlListIds("A\nB\nA"), c("A", "B"))
    expect_error(withr::with_options(list(MultiScholaR.ruv_design_panel = TRUE),
        omicNormRuvDesignChoice(controlListInput(" \n\t\n "), omicNormRuvRunTable("metabolomics"))),
        class = "omic_norm_ruv_design_invalid")
})

test_that("(KIT-307 T4) the old comma, semicolon or space separated list is now one identifier per line", {
    expect_identical(controlListIds("P1, P2, P3"), "P1, P2, P3")
    expect_identical(controlListIds("P1;P2"), "P1;P2")
    expect_identical(controlListIds("P1 P2"), "P1 P2")
    expect_identical(controlListIds("P1\nP2"), c("P1", "P2"))
})

test_that("(KIT-307 T5) the box's label says one identifier per line and that spaces are kept (draft wording, VAL-41)", {
    label <- omicGuiRuvTexts("metabolites")[["control_list"]]
    expect_identical(label, "Your control metabolites: one identifier per line, exactly as it appears in your data (spaces are kept).")
    expect_false(grepl("commas", label, fixed = TRUE))
})
