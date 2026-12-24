# G1-30 (VAL-1253): the filter pages say what happens to pooled, QC, blank and empty samples.
library(testthat)

test_that("the lipid, metabolite and protein intensity filters say how special samples are treated", {
    for (noun in c("lipid", "metabolite")) {
        text <- omicGuiFeatureQcTexts(noun, "x")[["intensity_share_help"]]
        expect_match(text, "Pooled and QC samples are still used in the threshold and in normalisation, and are not in the differential analysis",
            fixed = TRUE, info = noun)
        expect_match(text, "Blank and empty samples are removed when the design is saved", fixed = TRUE, info = noun)
    }
    protein <- paste(as.character(mod_prot_qc_protein_intensity_ui("q")), collapse = " ")
    expect_match(protein, "Samples marked as pooled or QC on the Design page are not counted here", fixed = TRUE)
})
