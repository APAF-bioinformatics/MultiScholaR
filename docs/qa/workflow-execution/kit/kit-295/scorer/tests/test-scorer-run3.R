# KIT-295 third run: known-answer tests of restart rules R1 (PCA sample scores) and R5 (centred SEQC qPCR bias and RMSE). Needs K295_ROOT.
root <- Sys.getenv("K295_ROOT")
if (!nzchar(root)) root <- "."
source(file.path(root, "docs/qa/workflow-execution/kit/kit-295/scorer/scorer-lib.R"))

test_that("R5: the centred bias and RMSE are computed in the median-centred frame; the uncentred measures are unchanged", {
    qt <- data.frame(key = c("g1", "g2", "g3"), class = "changed", expected = c(1, 2, 3), truth_status = "scored", reason = NA, stringsAsFactors = FALSE)
    qd <- data.frame(key = c("g1", "g2", "g3"), log2fc = c(2, 4, 9), p = 0.01, called = FALSE, stringsAsFactors = FALSE)
    q <- scQpcrError(qd, qt)
    expect_equal(q$n, 3L)
    # truth 1,2,3 (median 2) -> -1,0,1; estimate 2,4,9 (median 4) -> -2,0,5; error (estimate - truth) = -1, 0, 4
    expect_true("bias_centred" %in% names(q))
    expect_true("rmse_centred" %in% names(q))
    expect_equal(q$bias_centred, 1, tolerance = 1e-12)
    expect_equal(q$rmse_centred, sqrt(17 / 3), tolerance = 1e-12)
    # the uncentred measures: error 1, 2, 6
    expect_equal(q$bias_uncentred, 3, tolerance = 1e-12)
    expect_equal(q$rmse_uncentred, sqrt(41 / 3), tolerance = 1e-12)
    expect_equal(q$offset, 2, tolerance = 1e-12)
})

test_that("R1: scPcaExportRows gives one row per sample with the first two PC scores, the variance shares and the counts", {
    expect_true(is.function(get0("scPcaExportRows")))
    skip_if(!is.function(get0("scPcaExportRows")))
    set.seed(1)
    X <- rbind(f1 = c(0, 2, 10, 12), f2 = c(1, 3, 9, 14), f3 = c(5, 4, 6, 5), f4 = c(0, 1, 0, 2))
    colnames(X) <- paste0("s", 1:4)
    r <- scPcaExportRows(X, c("A", "A", "B", "B"), c("A", "B"))
    expect_identical(names(r), c("sample", "group", "PC1", "PC2", "var_share_PC1", "var_share_PC2", "n_samples_retained", "n_common_features"))
    expect_identical(r$sample, paste0("s", 1:4))
    expect_identical(r$group, c("A", "A", "B", "B"))
    expect_true(all(r$n_samples_retained == 4L))
    expect_true(all(r$n_common_features == 4L))
    expect_true(all(r$var_share_PC1 > 0 & r$var_share_PC1 <= 1))
    expect_true(r$var_share_PC1[[1L]] >= r$var_share_PC2[[1L]])
    # the declared sign rule (KIT-295 9.3 item 9): each component is flipped so the first primary group has a non-negative centroid coordinate
    expect_true(mean(r$PC1[r$group == "A"]) >= 0)
    expect_true(mean(r$PC2[r$group == "A"]) >= 0)
})
