# T-4 (approved 2026-12-29): nothing says "RUV-Corrected" where the RUV step applied no factor.

test_that("the combined figure's third column does not say RUV-Corrected where no factor was applied", {
    expect_identical(resolveProtNormCompositeFigureInputs("none", NULL)$columnLabels[[3L]], "No RUV applied")
    expect_identical(resolveProtNormCompositeFigureInputs("manual", NULL)$columnLabels[[3L]], "RUV-Corrected")
    labels_for <- function(mode) writeWorkflowOmicsNormComposite(tempdir(), "assay_one", mode, "metabolomics",
        generateCompositeFn = function(...) NULL, savePlotFn = function(...) NULL)$columnLabels
    expect_identical(labels_for("none")[[3L]], "No RUV applied")
    expect_identical(labels_for("automatic")[[3L]], "RUV-Corrected")
})

test_that("a run whose assays all got no factor is captioned as none", {
    expect_identical(omicsRuvShownMode("automatic", list(a = FALSE, b = FALSE)), "none")
    expect_identical(omicsRuvShownMode("automatic", FALSE), "none")
    expect_identical(omicsRuvShownMode("automatic", list(a = TRUE, b = FALSE)), "automatic")
    expect_identical(omicsRuvShownMode("automatic", NULL), "automatic")
    expect_identical(omicsRuvShownMode("skip", FALSE), "skip")
})

test_that("the RNA display table is listed under the name the run wrote, and the earlier name is still found", {
    qc <- withr::local_tempdir()
    spec <- function() {
        files <- transcriptomicsResultsSummaryFiles(list(publication_graphs_dir = withr::local_tempdir(), gene_qc_dir = qc,
            da_output_dir = withr::local_tempdir()))
        Filter(function(file) grepl("normalised_log_values", file$source, fixed = TRUE), files)[[1L]]
    }
    expect_identical(basename(spec()$source), "ruv_normalised_log_values.tsv")
    expect_identical(spec()$display_name, "RUVs-corrected logCPM (display only)")
    writeLines("x", file.path(qc, "normalised_log_values.tsv"))
    expect_identical(basename(spec()$source), "normalised_log_values.tsv")
    expect_identical(spec()$display_name, "TMM logCPM, no RUV applied (display only)")
    expect_identical(trxDisplayLogCpmFiles(FALSE), c("normalised_log_values.tsv", "ruv_normalised_log_values.tsv"))
})
