# Merge of the qcnorm and reports lanes: a step that was not applied is named once in each report.

test_that("a template lists only the steps its method sentences do not speak of", {
    path <- withr::local_tempfile(fileext = ".json")
    jsonlite::write_json(list(omic_type = "proteomics", workflow = "DIA_LIMPA",
        steps = list(list(state = "raw_data_s4"), list(state = "precursor_rollup"), list(state = "protein_dpc_quant"))),
        path, auto_unbox = TRUE)
    only <- c("log2_matrix", "protein_dpc_quant", "protein_normalised")
    expect_identical(qcStepsReportSentence(path, only = only),
        "Quality control. Not applied in this analysis: Log2 Matrix, Between-Sample Normalisation.\n")
    for (file in list.files(system.file("reports", package = "MultiScholaR"), "_report[.]rmd$", recursive = TRUE,
        full.names = TRUE)) {
        template <- readLines(file)
        expect_false(any(grepl("qcStepsReportSentence", template)) && !grepl("limpa", basename(file)), info = file)
    }
})
