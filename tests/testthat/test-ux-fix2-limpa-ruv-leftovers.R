library(testthat)

# DIA with limpa: after a run with RUV covariates, a normalisation run without RUV left that run's RUV files in
# protein_qc, where they read as the new run's.

test_that("a new normalisation removes the RUV covariates step's files, and only the app's own", {
    root <- withr::local_tempdir()
    paths <- list(protein_qc_dir = file.path(root, "protein_qc"), time_dir = file.path(root, "time"))
    for (path in paths) dir.create(path)
    stale <- c("ruv_covariates_design.tsv", "ruv_adjusted_protein_matrix.tsv", "ruv_covariates_optimization.tsv",
        "ruv_covariates_cancor.png")
    kept <- c("ruv_notes.tsv", "pre_norm_pca.png")
    file.create(file.path(paths$protein_qc_dir, c(stale, kept)))
    removeProtNormOwnFiles(paths, "correlation")
    expect_true(all(file.exists(file.path(paths$protein_qc_dir, stale))))
    removeProtNormOwnFiles(paths, "normalization")
    expect_identical(sort(list.files(paths$protein_qc_dir)), sort(kept))
})
