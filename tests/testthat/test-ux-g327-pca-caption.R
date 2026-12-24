# G3-27: the PCA says how many features it is drawn from and labels its axes as a share of the variance.
test_that("the caption gives the numbers used and cautions when they are too few", {
  expect_identical(pcaFeatureCaption(1L, 10L, 0.9), paste0("Drawn from the 1 most variable of 10 features (top 10% by\n",
    "coefficient of variation).\nToo few features for a PCA; read it with care."))
  expect_identical(pcaFeatureCaption(12L, 12L, 0), "Drawn from all 12 features.")
})

test_that("the figure carries that caption", {
  values <- matrix(c(1:40) + rep(c(0, 5, 1, 9, 2), 8), nrow = 10, dimnames = list(paste0("f", 1:10), paste0("s", 1:4)))
  figure <- plotPcaHelper(values, data.frame(Sample_ID = paste0("s", 1:4), group = c("a", "a", "b", "b")), title = "PCA")
  expect_match(figure$labels$x, "of the variance)", fixed = TRUE)
  expect_match(figure$labels$caption, "features", fixed = TRUE)
})
