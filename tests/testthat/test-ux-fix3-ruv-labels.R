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
    expect_identical(omicsRuvShownMode("automatic", list(a = TRUE, b = FALSE)), c("automatic", "b"))
    expect_identical(omicsRuvShownMode("automatic", list(a = TRUE, b = TRUE)), "automatic")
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

test_that("an earlier project's table is not labelled RUV-corrected where its record says no RUV ran", {
    source_dir <- withr::local_tempdir()
    expect_false(trxRecordSaysNoRuv(source_dir))
    writeLines('{"steps":[{"operation":"trx_ruvs","outcomes":{"k":0}}]}', file.path(source_dir, "analysis_record.json"))
    expect_true(trxRecordSaysNoRuv(source_dir))
    files <- transcriptomicsResultsSummaryFiles(list(publication_graphs_dir = withr::local_tempdir(), source_dir = source_dir,
        gene_qc_dir = withr::local_tempdir(), da_output_dir = withr::local_tempdir()))
    labels <- vapply(files, function(file) file$display_name, "")
    expect_true("TMM logCPM, no RUV applied (display only)" %in% labels)
    expect_false(any(grepl("RUVs-corrected", labels, fixed = TRUE)))
})

test_that("a placeholder title does not call the figure RUV-corrected", {
    expect_identical(protNormFigureTitle("ruv_corrected_pca.png"), "RUV step PCA")
})

test_that("the corrected RNA figures say the values are corrected for display only", {
    plot <- trxCorrectedNote(ggplot2::ggplot())
    expect_identical(plot$labels$subtitle, "Values shown: corrected for display only")
})

test_that("with a factor in one assay only, the combined figure says which assay had none", {
    folder <- withr::local_tempdir()
    drawn <- writeWorkflowOmicsNormComposite(folder, c("pos", "neg"), c("automatic", "neg"), "lipidomics",
        generateCompositeFn = function(...) NULL)
    expect_identical(drawn$columnLabels[[3L]], "RUV-Corrected (pos)\nNo RUV applied (neg)")
})
