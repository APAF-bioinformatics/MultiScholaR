# G1-30 (VAL-1253), the part that changes no result: the filter pages say that pooled, QC, blank and empty samples stay
# in the analysis.
library(testthat)

test_that("the lipid, metabolite and protein intensity filters say that special samples stay in the analysis", {
    for (noun in c("lipid", "metabolite")) {
        text <- omicGuiFeatureQcTexts(noun, "x")[["intensity_share_help"]]
        expect_match(text, "Pooled, QC and blank samples are still used in normalisation and in the differential analysis",
            fixed = TRUE, info = noun)
        expect_match(text, "remove blank injections on the Design page (Remove Samples)", fixed = TRUE, info = noun)
    }
    protein <- paste(as.character(mod_prot_qc_protein_intensity_ui("q")), collapse = " ")
    expect_match(protein, "Pooled, reference, QC and empty samples count as ordinary groups here and in the differential analysis",
        fixed = TRUE)
})
