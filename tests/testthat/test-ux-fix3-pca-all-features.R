# S-11 (approved 2026-12-29): fewer than 200 features are all used by the PCA, else the top 10 % as before.

pcaCaptionFor <- function(features) {
    set.seed(1)
    data <- matrix(stats::rlnorm(features * 6L, 3), features, 6L,
        dimnames = list(paste0("f", seq_len(features)), paste0("s", 1:6)))
    design <- data.frame(Sample_ID = colnames(data), group = rep(c("a", "b"), 3L))
    gsub("\n", " ", plotPcaHelper(data, design, title = "t")$labels$caption)
}

test_that("a small table is drawn from all its features and the figure says how many", {
    skip_if_not_installed("mixOmics")
    expect_match(pcaCaptionFor(10L), "Drawn from all 10 features.", fixed = TRUE)
    expect_match(pcaCaptionFor(199L), "Drawn from all 199 features.", fixed = TRUE)
})

test_that("from 200 features the most variable tenth is used, as before", {
    skip_if_not_installed("mixOmics")
    expect_match(pcaCaptionFor(200L), "Drawn from the 20 most variable of 200 features", fixed = TRUE)
})
