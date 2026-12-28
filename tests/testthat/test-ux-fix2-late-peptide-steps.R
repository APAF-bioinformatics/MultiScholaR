library(testthat)

# A peptide step pressed after the protein rollup cannot run. Four of them answered in internal words ("table read scope
# requires a Parquet descriptor", "no slot of name ...", "a peptide state is required").

test_that("every peptide step pressed after the protein rollup says why and how to go back", {
    steps <- c(protein_peptide_filtered = "Protein Evidence", precursor_rollup = "Precursor Rollup",
        intensity_filtered = "Intensity Filter", replicate_filtered = "Replicate Filter",
        sample_filtered = "Sample Quality", imputed = "Imputation",
        peptide_accession_cleaned = "Peptide Accession Cleanup", log2_matrix = "Log2 Matrix")
    for (rollup in c("protein_s4_created", "protein_dpc_quant")) for (state in names(steps)) {
        refusal <- tryCatch(assertPeptideStepBeforeRollup(state, c("raw_data_s4", rollup)), error = identity)
        expect_s3_class(refusal, "prot_qc_step_applied")
        expect_match(conditionMessage(refusal), paste(steps[[state]], "works on the peptide table"), fixed = TRUE,
            info = paste(rollup, state))
    }
})
