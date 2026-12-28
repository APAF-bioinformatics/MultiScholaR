# The extra time of the Normalisation page's correlation preview on a large synthetic table (8,000 proteins, 96 samples in
# four groups), printed. Runs only when MULTISCHOLAR_PREVIEW_TIME is set.
library(testthat)

test_that("the preview's computing time on a large table", {
    skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_PREVIEW_TIME")), "MULTISCHOLAR_PREVIEW_TIME is not set")
    set.seed(1)
    base <- stats::rnorm(8000)
    values <- vapply(1:96, function(i) base + stats::rnorm(8000, sd = 0.3), numeric(8000))
    colnames(values) <- paste0("S", 1:96)
    object <- methods::new("ProteinQuantitativeData",
        protein_quant_table = data.frame(Protein.Ids = paste0("P", 1:8000), values), protein_id_column = "Protein.Ids",
        design_matrix = data.frame(Run = paste0("S", 1:96), group = rep(c("A", "B", "C", "D"), each = 24),
            replicates = rep(1:24, 4)),
        sample_id = "Run", group_id = "group", technical_replicate_id = "replicates",
        protein_id_table = data.frame(Protein.Ids = paste0("P", 1:8000)), args = list())
    testthat::local_mocked_bindings(readDIAExecutionComponents = function(...) object)
    time <- system.time(preview <- omicsFilterPreview(NULL, "proteomics", NULL, "group"))[["elapsed"]]
    message("PREVIEWTIME 8000 x 96: ", round(time, 2), " s")
    expect_length(preview$assays[[1L]], 96L)
})
