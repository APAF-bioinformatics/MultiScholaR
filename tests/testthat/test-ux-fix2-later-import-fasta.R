library(testthat)

test_that("a chosen file that cannot be read as FASTA is said on the page, and the import goes on", {
  file <- tempfile(fileext = ".fasta")
  writeLines(c("hello", "world"), file)
  said <- character()
  session <- shiny::MockShinySession$new()
  result <- shiny::withReactiveDomain(session, processProtImportFastaData(new.env(), file, "x",
    logInfo = function(...) NULL, logWarn = function(...) NULL,
    showNotification = function(ui, ...) said <<- c(said, ui)))
  expect_false(result$success)
  expect_length(said, 1L)
  expect_match(said, "FASTA file could not be read", fixed = TRUE)
})
