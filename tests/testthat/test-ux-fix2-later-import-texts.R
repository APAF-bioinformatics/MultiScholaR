library(testthat)

# Refusals say what is wrong in the user's words.
design <- function(replicates) data.frame(Run = c("A1", "A2"), group = "A", replicates = replicates)

test_that("a word typed where the replicate number goes is named, an empty place is not", {
  said <- omicsDesignSaveRefusal(design(c("Na", "1")), unmarkedWithoutColumn = FALSE)
  expect_null(said)
  said <- omicsDesignSaveRefusal(design(c("Na", "Na")), unmarkedWithoutColumn = FALSE)
  expect_match(said, "The value \"Na\" is read as \"no number\": enter a number, or another label.", fixed = TRUE)
  said <- omicsDesignSaveRefusal(design(c("", NA)), unmarkedWithoutColumn = FALSE)
  expect_no_match(said, "no number\"", fixed = TRUE)
})

test_that("a repeated TMT heading is called repeated", {
  columns <- c("Abundance: 126...1", "Abundance: 126...2")
  said <- tryCatch(checkPdTmtAbundanceColumns(columns, "proteins.txt"), error = conditionMessage)
  expect_match(said, "proteins.txt has the same 'Abundance' heading more than once: 'Abundance: 126'.", fixed = TRUE)
  expect_no_match(said, "...2", fixed = TRUE)
})
