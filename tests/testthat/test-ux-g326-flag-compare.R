# G3-26: a cutoff no correlation can reach is said. G3-30: both halves of a comparison have the same axes.
test_that("a cutoff below -1 says that nothing can be flagged", {
  flags <- list(fence = c(LCMS_Pos = -1.232, GCMS = -1.5), flagged = character())
  expect_identical(omicQcSamplesFlagText(flags), paste("No sample can be flagged here: the samples differ too much from each",
    "other for this check (LCMS_Pos, GCMS). Look at the table and the heatmap yourself."))
  expect_match(omicQcSamplesFlagText(list(fence = c(a = 0.5, b = -2), flagged = character())), "No sample is flagged.*(b)")
})

test_that("before and after share the axis limits", {
  plot <- function(top) ggplot2::ggplot(data.frame(x = c(0, top), y = c(0, top)), ggplot2::aes(x, y)) + ggplot2::geom_point()
  pair <- list(before = plot(1), after = plot(5))
  expect_identical(trxQcSameLimits(pair, "before")$coordinates$limits, list(x = c(0, 5), y = c(0, 5)))
})
