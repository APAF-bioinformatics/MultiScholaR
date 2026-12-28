library(testthat)

# Inputs the page cannot send, only a script: they must not stop the session.
design <- function() data.frame(Run = c("s1", "s2"), factor1 = "", factor2 = "", factor3 = "", group = "A",
  replicates = c(1, 2))

test_that("an assignment with no factor chosen does not stop", {
  for (assign in list(applyOmicsDesignMetadataAssignment, applyProtDesignMetadataAssignment)) {
    result <- assign(design(), "s1", NULL, replicateStart = 1L)
    expect_true(is.na(result$factor1[[1L]]))
    expect_identical(result$factor1[[2L]], "")
  }
})

test_that("an unknown way of numbering technical replicates is refused and changes nothing", {
  for (mode in list("median", NULL)) {
    result <- applyOmicsDesignTechRepAssignment(design(), c("s1", "s2"), mode)
    expect_false(result$ok)
    expect_identical(result$designMatrix, design())
  }
})
